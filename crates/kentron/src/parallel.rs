//! Independent steps of an operation run on a thread pool (with the `parallel` feature),
//! their results in the order of their inputs, so that what follows is the same either way.
//!
//! [`each`] does so for parts of a model built independently of one another (the tools a
//! part is cut by, made one by one).

use crate::error::Result;
use crate::topo::{Model, Ref};

/// The shapes `build` makes for each of `0..count`, in `model`: each built in a model of its
/// own, at once on the thread pool (with the `parallel` feature), and copied into `model` in
/// order. The shapes are the same however many threads there are; the first error (by
/// index) is returned. `build` sees only its own new model: what it builds from must be
/// made in it (and the copies carry no recorded history).
pub fn each(model: &mut Model, count: usize, build: impl Fn(&mut Model, usize) -> Result<Ref> + Sync) -> Result<Vec<Ref>> {
    let indices: Vec<usize> = (0..count).collect();
    let built = map(&indices, |&i| {
        let mut own = Model::new();
        let shape = build(&mut own, i);
        (own, shape)
    });
    let mut shapes = Vec::with_capacity(count);
    for (own, shape) in built {
        let shape = shape?;
        let copied = model.deep_copy_from(&own, shape.id)?;
        let mut copy = Ref::oriented(copied.root, shape.reversed);
        copy.placement = shape.placement;
        shapes.push(copy);
    }
    Ok(shapes)
}

/// How long items are worked through here before the rest go to the pool: most steps (of
/// operations on a few faces) take less than the pool costs, in waking its threads and in
/// the clock speed the other cores' work takes from this one.
#[cfg(feature = "parallel")]
const ALONE: std::time::Duration = std::time::Duration::from_millis(2);

/// About how long each task given to the pool takes (items grouped to that).
#[cfg(feature = "parallel")]
const TASK: std::time::Duration = std::time::Duration::from_micros(50);

/// The pool: half the processors' threads (about a thread per core, and sparing the
/// slower cores of mixed processors, which keep a whole step waiting), or as many as
/// `RAYON_NUM_THREADS` says.
#[cfg(feature = "parallel")]
fn pool() -> &'static rayon::ThreadPool {
    static POOL: std::sync::OnceLock<rayon::ThreadPool> = std::sync::OnceLock::new();
    POOL.get_or_init(|| {
        let threads = std::env::var("RAYON_NUM_THREADS")
            .ok()
            .and_then(|s| s.parse().ok())
            .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| (n.get() / 2).max(1)));
        rayon::ThreadPoolBuilder::new().num_threads(threads).thread_name(|i| format!("kentron-{i}")).build().expect("a thread pool")
    })
}

/// `f` of each item, in order.
#[cfg(feature = "parallel")]
pub(crate) fn map<T: Sync, R: Send>(items: &[T], f: impl Fn(&T) -> R + Sync + Send) -> Vec<R> {
    use rayon::prelude::*;
    let start = std::time::Instant::now();
    let mut out = Vec::with_capacity(items.len());
    for (i, item) in items.iter().enumerate() {
        out.push(f(item));
        let spent = start.elapsed();
        if spent > ALONE && i + 1 < items.len() {
            // The rest in groups taking about TASK each, judging by the items so far: on
            // the pool this runs in (a caller's own, as a test's), else on ours.
            let each = spent / (i as u32 + 1);
            let group = (TASK.as_nanos() / each.as_nanos().max(1)).max(1) as usize;
            // (On the pool's threads with the caller's tolerances.)
            let loose = crate::tolerance::loosened();
            let rest = || items[i + 1..].par_iter().with_min_len(group).map(|x| crate::tolerance::with_loosened(loose, || f(x))).collect::<Vec<R>>();
            out.extend(if rayon::current_thread_index().is_some() { rest() } else { pool().install(rest) });
            break;
        }
    }
    out
}

/// `f` of each item, in order.
#[cfg(not(feature = "parallel"))]
pub(crate) fn map<T: Sync, R: Send>(items: &[T], f: impl Fn(&T) -> R + Sync + Send) -> Vec<R> {
    items.iter().map(f).collect()
}

/// `a()` and `b()`, at once on the pool where it has threads to spare (each with the
/// caller's tolerances).
#[cfg(feature = "parallel")]
pub(crate) fn join<A: Send, B: Send>(a: impl FnOnce() -> A + Send, b: impl FnOnce() -> B + Send) -> (A, B) {
    let loose = crate::tolerance::loosened();
    let both = || rayon::join(|| crate::tolerance::with_loosened(loose, a), || crate::tolerance::with_loosened(loose, b));
    if rayon::current_thread_index().is_some() { both() } else { pool().install(both) }
}

/// `a()` and `b()`.
#[cfg(not(feature = "parallel"))]
pub(crate) fn join<A: Send, B: Send>(a: impl FnOnce() -> A + Send, b: impl FnOnce() -> B + Send) -> (A, B) {
    (a(), b())
}
