use super::P3;

/// Parameters this close, relative to the largest parameter in play, are the same but for rounding.
const ROUNDING: f64 = 1e-12;

/// A piecewise polynomial curve, possibly with corners at its knots.
pub trait PiecewiseCurve {
    /// The distinct knots, increasing. Piece i runs from knot i to knot i + 1.
    fn knots(&self) -> &[f64];
    /// The period, for a curve that repeats (then the knots span one period).
    fn period(&self) -> Option<f64>;
    /// Value and derivatives 0..=order at u of piece i's polynomial, extended beyond it.
    /// u counts as the knots do: for a curve that repeats, bring it into their period first.
    fn piece(&self, i: usize, u: f64, order: usize) -> Vec<P3>;
}

/// Value and derivatives up to `order` at `u` of the curve restricted to [first, last].
///
/// They come from larger parameters at `first`, from smaller ones at `last`, and at a corner strictly inside from larger ones.
/// A piece that shares no more than rounding with the range is not used, and a `u` outside is answered by the piece at that end.
pub fn one_sided_jet(spline: &dyn PiecewiseCurve, first: f64, last: f64, u: f64, order: usize) -> Vec<P3> {
    let knots = spline.knots();
    let largest = [first, last]
        .iter()
        .chain(knots.first())
        .chain(knots.last())
        .map(|x| x.abs())
        .filter(|x| x.is_finite())
        .fold(0.0, f64::max);
    let margin = ROUNDING * largest;

    // Pieces are numbered through all periods; the first period has 0 to pieces − 1.
    let earliest = piece_at(spline, first + margin);
    let latest = piece_at(spline, last - margin);
    let number = piece_at(spline, u + margin).min(latest).max(earliest);

    let pieces = piece_count(spline);
    let turns = number.div_euclid(pieces) as f64;
    let shift = spline.period().map_or(0.0, |period| turns * period);
    spline.piece(number.rem_euclid(pieces) as usize, u - shift, order)
}

fn piece_count(spline: &dyn PiecewiseCurve) -> i64 {
    spline.knots().len().saturating_sub(1).max(1) as i64
}

/// The number of the piece that holds `x`; the later one at a knot, and the end piece beyond a curve that does not repeat.
fn piece_at(spline: &dyn PiecewiseCurve, x: f64) -> i64 {
    let knots = spline.knots();
    let start = knots.first().copied().unwrap_or(0.0);
    let period = spline.period().unwrap_or(f64::INFINITY);
    let turns = if period.is_finite() { ((x - start) / period).floor() } else { 0.0 };
    let in_first_period = if turns == 0.0 { x } else { x - turns * period };
    let pieces = piece_count(spline);
    let reached = knots.partition_point(|&knot| knot <= in_first_period) as i64;
    let piece = (reached - 1).clamp(0, pieces - 1);
    (turns as i64).saturating_mul(pieces).saturating_add(piece)
}
