//! Helices: wires winding round an axis, on cylinders or cones, in parts of their own
//! pitch, height and diameters.

use std::f64::consts::FRAC_PI_2;

use crate::error::Result;
use crate::geometry::{Continuity, ParametricCurve};
use crate::math::{Frame, Point, Vector};
use crate::topo::{Model, Ref};

/// A helix about the z axis: at angle `t` (radians) it is `r(t)` from the axis, where
/// `r(t) = start_radius + rise·tan(taper)·t`, at height `rise·t` with `rise = pitch / 2π`
/// (turning counterclockwise seen from above, clockwise if `left_handed`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HelixCurve {
    pub first: f64,
    pub last: f64,
    pub pitch: f64,
    pub start_radius: f64,
    /// The angle of the cone it lies on to the axis (0 on a cylinder).
    pub taper: f64,
    pub left_handed: bool,
}

impl HelixCurve {
    fn rise(&self) -> f64 {
        crate::pieces::set14::helix_rise(self.pitch)
    }

    /// How fast the radius grows with the angle.
    fn widening(&self) -> f64 {
        crate::pieces::set14::helix_widening(self.pitch, self.taper)
    }

    /// The `n`-th derivative (`n` ≥ 0) at `t`.
    fn derivative(&self, t: f64, n: u32) -> Vector {
        // r·(cos, sin)(t): by Leibniz, r⁽ⁿ⁾ terms vanish beyond the first.
        let (k, r) = (self.widening(), self.start_radius + self.widening() * t);
        let shifted = |m: u32| t + m as f64 * FRAC_PI_2;
        let (cos_n, sin_n) = (shifted(n).cos(), shifted(n).sin());
        let (mut x, mut y) = (r * cos_n, r * sin_n);
        if n >= 1 {
            let (cos_m, sin_m) = (shifted(n - 1).cos(), shifted(n - 1).sin());
            x += n as f64 * k * cos_m;
            y += n as f64 * k * sin_m;
        }
        if self.left_handed {
            y = -y;
        }
        let z = match n {
            0 => self.rise() * t,
            1 => self.rise(),
            _ => 0.0,
        };
        Vector::new(x, y, z)
    }
}

impl ParametricCurve for HelixCurve {
    type Point = Point;
    type Vector = Vector;

    fn first_parameter(&self) -> f64 {
        self.first
    }

    fn last_parameter(&self) -> f64 {
        self.last
    }

    fn is_closed(&self) -> bool {
        false
    }

    fn is_periodic(&self) -> bool {
        false
    }

    fn period(&self) -> Option<f64> {
        None
    }

    fn continuity(&self) -> Continuity {
        Continuity::CN
    }

    fn is_cn(&self, _n: u32) -> bool {
        true
    }

    fn point(&self, t: f64) -> Point {
        Point::ORIGIN + self.derivative(t, 0)
    }

    fn d1(&self, t: f64) -> (Point, Vector) {
        (self.point(t), self.derivative(t, 1))
    }

    fn d2(&self, t: f64) -> (Point, Vector, Vector) {
        (self.point(t), self.derivative(t, 1), self.derivative(t, 2))
    }

    fn d3(&self, t: f64) -> (Point, Vector, Vector, Vector) {
        (self.point(t), self.derivative(t, 1), self.derivative(t, 2), self.derivative(t, 3))
    }

    fn dn(&self, t: f64, n: u32) -> Vector {
        assert!(n > 0, "dn needs n > 0");
        self.derivative(t, n)
    }

    fn reversed_parameter(&self, t: f64) -> f64 {
        self.first + self.last - t
    }

    fn reverse(&mut self) {
        unimplemented!("reversing a helix curve")
    }

    fn resolution(&self, tolerance: f64) -> f64 {
        let widest = self.start_radius.max(self.start_radius + self.widening() * self.last).max(self.start_radius + self.widening() * self.first);
        let speed = (widest * widest + self.widening().powi(2) + self.rise().powi(2)).sqrt();
        tolerance / speed.max(1e-300)
    }
}

/// One part of a helical wire: rising `height` along the axis with `pitch` a turn, its
/// diameter changing linearly to `end_diameter`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HelixPart {
    pub height: f64,
    pub pitch: f64,
    pub end_diameter: f64,
}

/// How a helix is approximated by B-splines.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HelixOptions {
    /// The largest allowed distance from the exact helix.
    pub tolerance: f64,
    pub max_degree: usize,
    pub max_segments: usize,
    pub left_handed: bool,
}

impl Default for HelixOptions {
    fn default() -> Self {
        let d = crate::pieces::set40::HelixOptions::default();
        HelixOptions { tolerance: d.tolerance, max_degree: d.max_degree, max_segments: d.max_segments, left_handed: d.left_handed }
    }
}

/// A helical wire and how closely its B-splines follow the exact helix.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Helix {
    pub wire: Ref,
    pub tolerance_reached: f64,
}

/// A helical wire about the z axis of `frame`, starting `start_diameter / 2` along its x
/// axis, in `parts` one above the other. Each part is one B-spline edge, however many turns
/// it has, approximating the exact helix (see [`HelixCurve`]) with continuous curvature;
/// where parts differ in pitch or taper the wire has a corner. Fails for a part with no
/// height, pitch or diameter to speak of, and for more than a million turns.
pub fn helix(model: &mut Model, frame: &Frame, start_diameter: f64, parts: &[HelixPart], options: &HelixOptions) -> Result<Helix> {
    use crate::pieces::set40;
    let pieces: Vec<set40::HelixPart> = parts.iter().map(|p| set40::HelixPart { height: p.height, pitch: p.pitch, end_diameter: p.end_diameter }).collect();
    let o = set40::HelixOptions { tolerance: options.tolerance, max_degree: options.max_degree, max_segments: options.max_segments, left_handed: options.left_handed };
    let made = set40::helix(start_diameter, &pieces, &o).map_err(crate::error::Error::InvalidInput)?;
    // (The helix is about the frame's z axis: its poles placed in the frame.)
    let (origin, x, y, z) = (frame.origin(), Vector::from(frame.x()), Vector::from(frame.y()), Vector::from(frame.z()));
    let place = |p: [f64; 3]| origin + x * p[0] + y * p[1] + z * p[2];
    let mut edges = Vec::with_capacity(made.edges.len());
    for e in made.edges {
        let curve = crate::geometry::curve::BSplineCurve::try_new(e.poles.into_iter().map(place).collect(), e.knots, e.multiplicities, e.degree)?;
        edges.push(crate::make::edge_from_curve(model, crate::geometry::curve::Curve::BSpline(curve))?);
    }
    let wire = crate::make::wire(model, &edges)?;
    Ok(Helix { wire, tolerance_reached: made.tolerance_reached })
}

#[cfg(test)]
mod tests {
    use crate::geometry::curve::Curve;
    use super::*;

    /// The edges' curves of a wire, in order.
    fn curves(model: &Model, wire: Ref) -> Vec<(Curve, f64, f64)> {
        crate::sweep::shapes::wire_edges(model, &wire).unwrap().iter().filter_map(|e| crate::sweep::shapes::curve_of(model, e).unwrap()).collect()
    }

    /// Checks that `made` has one edge a part, each within the tolerance of the exact helix
    /// (worked out here from its height), and joined end to end.
    fn follows(model: &Model, made: &Helix, start_diameter: f64, parts: &[HelixPart], options: &HelixOptions) {
        let edges = curves(model, made.wire);
        assert_eq!(edges.len(), parts.len());
        assert!(made.tolerance_reached <= options.tolerance, "{}", made.tolerance_reached);
        let (mut bottom, mut angle, mut radius) = (0.0, 0.0, 0.5 * start_diameter);
        for (part, (c, a, b)) in parts.iter().zip(&edges) {
            for i in 0..=1000 {
                let p = c.point(a + (b - a) * i as f64 / 1000.0);
                let up = p.z - bottom;
                let r = radius + (0.5 * part.end_diameter - radius) * up / part.height;
                let turn = (angle + std::f64::consts::TAU * up / part.pitch) * if options.left_handed { -1.0 } else { 1.0 };
                // (At the same height: a little more than the distance.)
                let off = p.distance(Point::new(r * turn.cos(), r * turn.sin(), p.z));
                assert!(off < 10.0 * options.tolerance, "{off} at {p:?}");
            }
            let end = c.point(*b);
            bottom += part.height;
            angle += std::f64::consts::TAU * part.height / part.pitch;
            radius = 0.5 * part.end_diameter;
            assert!((end.z - bottom).abs() < 1e-9 && (end.x.hypot(end.y) - radius).abs() < 1e-9, "{end:?}");
        }
        for w in edges.windows(2) {
            assert!(w[0].0.point(w[0].2).distance(w[1].0.point(w[1].1)) < 1e-9);
        }
    }

    #[test]
    fn each_part_is_one_edge_on_the_helix() {
        let mut model = Model::new();
        let part = |height: f64, pitch: f64, end_diameter: f64| HelixPart { height, pitch, end_diameter };
        let options = HelixOptions::default();
        let left = HelixOptions { left_handed: true, ..options };
        for (start, parts, options) in [
            (20.0, vec![part(10.0, 4.0, 30.0), part(10.0, 2.0, 40.0)], options),
            (10.0, vec![part(6.0, 2.0, 10.0)], options),
            (10.0, vec![part(1.0, 4.0, 10.0)], left),
            (10.0, vec![part(4.0, 2.0, 6.0), part(3.0, 1.5, 6.0), part(2.5, 1.0, 8.0)], options),
        ] {
            let made = helix(&mut model, &Frame::WORLD, start, &parts, &options).unwrap();
            follows(&model, &made, start, &parts, &options);
        }
    }

    /// A thin wire wound three times round, swept along its one edge: its volume is its
    /// section's area times the length (Pappus: the section's centre is on the path).
    #[test]
    fn a_wire_swept_along_a_helix_of_several_turns() {
        use crate::geometry::curve::Circle;
        use crate::math::Direction;
        let mut model = Model::new();
        let made = helix(&mut model, &Frame::WORLD, 10.0, &[HelixPart { height: 6.0, pitch: 2.0, end_diameter: 10.0 }], &HelixOptions::default()).unwrap();
        let rise = 2.0 / std::f64::consts::TAU;
        let along = Direction::new(0.0, 5.0, rise);
        let circle = Circle::new(Frame::new(Point::new(5.0, 0.0, 0.0), along, Direction::X), 0.4);
        let edge = crate::make::edge_from_curve(&mut model, Curve::Circle(circle)).unwrap();
        let ring = crate::make::wire(&mut model, &[edge]).unwrap();
        let disc = crate::make::planar_face(&mut model, ring).unwrap();
        let solid = crate::sweep::pipe(&mut model, disc, made.wire).unwrap();
        let expected = std::f64::consts::PI * 0.16 * 3.0 * std::f64::consts::TAU * 5f64.hypot(rise);
        let volume = crate::properties::volume(&model, solid.shape).mass;
        assert!((volume - expected).abs() < 1e-3 * expected, "{volume} against {expected}");
    }

    #[test]
    fn invalid_helices_are_refused() {
        let mut model = Model::new();
        let options = HelixOptions::default();
        let part = |height: f64, pitch: f64, end_diameter: f64| [HelixPart { height, pitch, end_diameter }];
        assert!(helix(&mut model, &Frame::WORLD, 10.0, &[], &options).is_err());
        assert!(helix(&mut model, &Frame::WORLD, 10.0, &part(5.0, -1.0, 10.0), &options).is_err());
        assert!(helix(&mut model, &Frame::WORLD, 0.0, &part(5.0, 1.0, 0.0), &options).is_err());
        assert!(helix(&mut model, &Frame::WORLD, 10.0, &part(1e-30, 1.0, 20.0), &options).is_err());
    }
}
