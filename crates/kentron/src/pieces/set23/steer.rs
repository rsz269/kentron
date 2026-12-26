//! The guide law: the matching of a whole spine with a guide, and the frames from it.

use super::measure::{breaks, heading, resolution, Meter, Stretch};
use super::rail::{Mesh, Node, Rail};
use super::vector::{along, dot, norm, scaled, sub, unit};
use super::{GuideError, Matching, Path, P3};

/// A part `[from, until]` of a stretch along which one meeting is followed.
struct Run {
    from: f64,
    until: f64,
    nodes: Vec<Node>,
}

/// One stretch of a piece, with the meetings followed along it (Plane matching).
struct Leg {
    on: Stretch,
    runs: Vec<Run>,
}

struct Piece {
    legs: Vec<Leg>,
    meter: Meter,
    /// Length of the pieces before this one.
    before: f64,
}

enum Match {
    Length { guide: Meter, spine: f64 },
    Planes { mesh: Mesh, missed: bool },
}

pub(crate) struct Law {
    pieces: Vec<Piece>,
    matching: Match,
    size: f64,
    reach: f64,
}

/// The largest coordinate of a point.
fn extent(p: P3) -> f64 {
    p[0].abs().max(p[1].abs()).max(p[2].abs())
}

impl Leg {
    fn span(&self) -> f64 {
        self.on.hi - self.on.lo
    }

    /// Parameter distances under which a loss of the meeting is laid to rounding: what the
    /// slack in heights amounts to along the spine.
    fn near(&self, size: f64) -> f64 {
        let span = self.span();
        (1e-9 * size / self.on.pace).max(1e-9 * span).min(1e-6 * span)
    }

    fn cusp(&self) -> f64 {
        1e-9 * self.span()
    }

    fn whole(&self) -> bool {
        // Without a tangent there are no planes to miss the guide.
        if !self.on.has_length() {
            return true;
        }
        let mut covered = self.on.lo;
        for r in &self.runs {
            if r.from > covered {
                return false;
            }
            covered = r.until;
        }
        !self.runs.is_empty() && covered >= self.on.hi
    }
}

impl Law {
    pub(crate) fn new(paths: &[&dyn Path], guide: &dyn Path, matching: Matching) -> Law {
        let mut pieces = Vec::with_capacity(paths.len());
        let mut before = 0.0;
        for path in paths {
            let meter = Meter::new(*path);
            let ends = breaks(*path);
            let stretches = ends.len() - 1;
            let mut legs = Vec::with_capacity(stretches);
            for (i, w) in ends.windows(2).enumerate() {
                let length = meter.length_to(*path, w[1]) - meter.length_to(*path, w[0]);
                let on = Stretch {
                    lo: w[0],
                    hi: w[1],
                    lo_corner: i > 0,
                    hi_corner: i + 1 < stretches,
                    pace: length / (w[1] - w[0]),
                };
                legs.push(Leg { on, runs: Vec::new() });
            }
            let total = meter.total();
            pieces.push(Piece { legs, meter, before });
            before += total;
        }

        let mut mesh = Mesh::new(guide);
        let origin = match paths.first() {
            Some(p) => p.d2(p.range().0).0,
            None => guide.d2(guide.range().0).0,
        };
        let (mut size, mut reach) = (0.0f64, 0.0f64);
        let mut take = |p: P3| {
            size = size.max(norm(sub(p, origin)));
            reach = reach.max(extent(p));
        };
        for u in &mesh.knots {
            take(guide.d2(*u).0);
        }
        for path in paths {
            let (a, b) = path.range();
            for i in 0..=16 {
                take(path.d2((a + (b - a) * i as f64 / 16.0).min(b)).0);
            }
        }

        let matching = match matching {
            Matching::Curvilinear => Match::Length { guide: Meter::new(guide), spine: before },
            Matching::Plane => {
                mesh.size = size;
                trace(paths, &mut pieces, &Rail::new(guide, &mesh), size);
                let missed = pieces.iter().any(|p| p.legs.iter().any(|l| !l.whole()));
                Match::Planes { mesh, missed }
            }
        };
        Law { pieces, matching, size, reach }
    }

    pub(crate) fn missed(&self) -> bool {
        matches!(self.matching, Match::Planes { missed: true, .. })
    }

    pub(crate) fn frame(&self, paths: &[&dyn Path], guide: &dyn Path, k: usize, s: f64) -> Result<(P3, P3), GuideError> {
        let (path, piece) = match (paths.get(k), self.pieces.get(k)) {
            (Some(path), Some(piece)) => (*path, piece),
            _ => return Err(GuideError::Degenerate),
        };
        let (lo, hi) = path.range();
        let mut t = if s >= 1.0 {
            hi
        } else if s > 0.0 {
            (lo + s * (hi - lo)).min(hi)
        } else {
            lo
        };
        // A corner reached but for rounding is that corner.
        let mut leg = &piece.legs[0];
        for l in &piece.legs[1..] {
            let c = l.on.lo;
            if t >= c - 2.0 * resolution(lo, hi) {
                leg = l;
                t = t.max(c);
            }
        }
        let tangent = heading(path, &leg.on, t).ok_or(GuideError::Degenerate)?;
        let p = path.d2(t).0;
        let g = match &self.matching {
            Match::Length { guide: meter, spine } => {
                let share = (piece.before + piece.meter.length_to(path, t)) / spine;
                guide.d2(meter.parameter_at(guide, share * meter.total())).0
            }
            Match::Planes { mesh, .. } => {
                let rail = Rail::new(guide, mesh);
                let u = located(path, leg, &rail, t, (p, tangent), self.size).ok_or(GuideError::Missed)?;
                rail.point(u)
            }
        };
        let normal = self.normal(p, tangent, g).ok_or(GuideError::Degenerate)?;
        Ok((tangent, normal))
    }

    /// The unit vector square to `tangent` from `p` towards `g`.
    fn normal(&self, p: P3, tangent: P3, g: P3) -> Option<P3> {
        let to = sub(g, p);
        let aside = along(to, -dot(to, tangent), tangent);
        let least = 1e-10 * norm(to) + 1e-11 * self.size + 1e-14 * self.reach;
        let clear_of_rounding = norm(aside) > least;
        if !clear_of_rounding {
            return None;
        }
        // Once more after scaling: the first subtraction may have cancelled much.
        let n = unit(aside)?;
        unit(along(n, -dot(n, tangent), tangent))
    }
}

/// Follows the guide's meeting with the planes along all pieces, filling in the runs.
fn trace(paths: &[&dyn Path], pieces: &mut [Piece], rail: &Rail, size: f64) {
    // The meeting at the end of the stretch before, with the spine point there.
    let mut carried: Option<(P3, Node)> = None;
    for (path, piece) in paths.iter().zip(pieces.iter_mut()) {
        let path: &dyn Path = *path;
        for leg in piece.legs.iter_mut() {
            let on = leg.on;
            let start = match heading(path, &on, on.lo) {
                Some(d) => d,
                // A stretch of no length: what is followed waits.
                None => {
                    leg.on.pace = 0.0;
                    continue;
                }
            };
            let planes = |t: f64| (path.d2(t).0, heading(path, &on, t).unwrap_or(start));
            carried = trace_leg(leg, rail, &planes, carried, size);
        }
    }
}

fn trace_leg(
    leg: &mut Leg,
    rail: &Rail,
    planes: &dyn Fn(f64) -> (P3, P3),
    carried: Option<(P3, Node)>,
    size: f64,
) -> Option<(P3, Node)> {
    let (lo, hi, span) = (leg.on.lo, leg.on.hi, leg.span());
    let (near, cusp) = (leg.near(size), leg.cusp());
    let seed = |t: f64| {
        let (p, d) = planes(t);
        rail.nearest(p, d, p).map(|m| Node { t, u: m.u, heading: d, rising: m.rising })
    };
    let mut node = match carried {
        Some((p, n)) => turned(rail, p, n, planes(lo), lo),
        None => seed(lo),
    };
    // Whether, since the last meeting was lost, a plane has met no part of the guide: only
    // then is a new meeting taken up within the stretch.
    let mut clear = node.is_none();
    let mut at = lo;
    loop {
        if let Some(n) = node.take() {
            let (nodes, arrived) = rail.follow(planes, n, hi, span / 32.0, cusp);
            let end = nodes[nodes.len() - 1];
            let until = if arrived || hi - end.t <= near { hi } else { end.t };
            let mut from = n.t;
            match leg.runs.last_mut() {
                Some(r) => {
                    if from - r.until <= near {
                        r.until = from;
                    }
                }
                None => {
                    if from - lo <= near {
                        from = lo;
                    }
                }
            }
            leg.runs.push(Run { from, until, nodes });
            if until >= hi {
                return Some((planes(hi).0, end));
            }
            // A start that only touched the guide may be lost at once and found again.
            clear = leg.runs.len() == 1 && end.t - n.t <= near;
            at = end.t;
        }
        if at >= hi {
            return None;
        }
        let next = if at + span / 64.0 >= hi { hi } else { at + span / 64.0 };
        let (p, d) = planes(next);
        if !rail.meets(p, d) {
            clear = true;
        } else if clear {
            // The guide is met again between `at` and `next`: find where first.
            let (mut without, mut with) = (at, next);
            for _ in 0..60 {
                let m = 0.5 * (without + with);
                if m <= without || m >= with {
                    break;
                }
                let (p, d) = planes(m);
                if rail.meets(p, d) {
                    with = m;
                } else {
                    without = m;
                }
            }
            node = seed(with);
        }
        at = next;
    }
}

/// The meeting `n`, followed so far to the spine point `p`, taken over to the plane that the
/// next stretch starts with: the plane is turned from the one to the other about the
/// spine point and the meeting followed as it turns; if it is lost, the new plane's meeting
/// nearest the guide point left is taken.
fn turned(rail: &Rail, p: P3, n: Node, to: (P3, P3), t: f64) -> Option<Node> {
    let (q, d) = to;
    let found = if dot(n.heading, d) < -1.0 + 1e-9 {
        // The same plane seen from its other side.
        rail.hop(to, &Node { t, ..n }, t, 0.0)
    } else {
        let planes = |x: f64| {
            if x >= 1.0 {
                return (q, d);
            }
            let blend = along(scaled(1.0 - x, n.heading), x, d);
            (along(scaled(1.0 - x, p), x, q), unit(blend).unwrap_or(n.heading))
        };
        let (nodes, arrived) = rail.follow(&planes, Node { t: 0.0, ..n }, 1.0, 1.0 / 32.0, 0.0);
        if arrived {
            nodes.last().copied()
        } else {
            None
        }
    };
    match found {
        Some(m) => Some(Node { t, ..m }),
        None => rail
            .nearest(q, d, rail.point(n.u))
            .map(|m| Node { t, u: m.u, heading: d, rising: m.rising }),
    }
}

/// The guide parameter followed at `t` of a stretch, where the plane is `plane`.
fn located(path: &dyn Path, leg: &Leg, rail: &Rail, t: f64, plane: (P3, P3), size: f64) -> Option<f64> {
    let run = leg.runs.iter().rev().find(|r| r.from <= t && t <= r.until)?;
    let after = run.nodes.partition_point(|n| n.t <= t);
    let n = run.nodes[after.max(1) - 1];
    if n.t == t {
        return Some(n.u);
    }
    let cusp = leg.cusp();
    if let Some(m) = rail.hop(plane, &n, t, cusp) {
        return Some(m.u);
    }
    let next = match run.nodes.get(after) {
        Some(next) if after > 0 => *next,
        // In the margin of rounding at a run's ends the end's meeting stands.
        _ => return Some(n.u),
    };
    if let Some(m) = rail.hop(plane, &next, t, cusp) {
        return Some(m.u);
    }
    let planes = |x: f64| (path.d2(x).0, heading(path, &leg.on, x).unwrap_or(n.heading));
    let (nodes, arrived) = rail.follow(&planes, n, t, (t - n.t) / 4.0, cusp);
    if arrived || next.t - n.t <= leg.near(size) {
        nodes.last().map(|m| m.u)
    } else {
        None
    }
}
