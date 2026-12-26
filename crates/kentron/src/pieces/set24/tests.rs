use super::vector::*;
use super::*;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

// ---------------------------------------------------------------------------------------
// A small scene
// ---------------------------------------------------------------------------------------

enum Region {
    /// A convex polygon, counter-clockwise in the plane's frame, less some round holes.
    Polygon { corners: Vec<P2>, holes: Vec<(P2, f64)> },
    /// A disc about the plane's origin.
    Disc { radius: f64 },
    /// On a curved surface: heights along the axis, and angles about it (None: all round).
    Band { low: f64, high: f64, angles: Option<(f64, f64)> },
}

struct Face {
    surface: Surface,
    region: Region,
    /// Material outside the curved surface (a hole).
    hollow: bool,
}

enum Shape {
    /// `a + (b − a)·tᵖ`, t from 0 to 1.
    Segment { a: P3, b: P3, power: i32 },
    Arc { frame: Frame, radius: f64, from: f64, to: f64 },
    Point,
}

struct Edge {
    shape: Shape,
    faces: Vec<usize>,
}

#[derive(Default)]
struct Model {
    faces: Vec<Face>,
    edges: Vec<Edge>,
}

fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn unit(a: P3) -> P3 {
    scale(a, 1.0 / norm(a))
}

/// A frame about `z`, its y as near "up" as can be.
fn frame(origin: P3, z: P3) -> Frame {
    let z = unit(z);
    let up = if z[2].abs() < 0.999 { [0.0, 0.0, 1.0] } else { [0.0, 1.0, 0.0] };
    let x = unit(cross(up, z));
    Frame { origin, x, y: cross(z, x), z }
}

fn upright(origin: P3) -> Frame {
    Frame { origin, x: [1.0, 0.0, 0.0], y: [0.0, 1.0, 0.0], z: [0.0, 0.0, 1.0] }
}

fn curved_frame(s: &Surface) -> Frame {
    match s {
        Surface::Plane { frame }
        | Surface::Cylinder { frame, .. }
        | Surface::Cone { frame, .. }
        | Surface::Sphere { frame, .. } => *frame,
    }
}

impl Scene for Model {
    fn face_count(&self) -> usize {
        self.faces.len()
    }
    fn surface(&self, f: usize) -> Surface {
        self.faces[f].surface
    }
    fn inside(&self, f: usize, p: P3) -> bool {
        let fr = curved_frame(&self.faces[f].surface);
        let w = sub(p, fr.origin);
        let q = [dot(w, fr.x), dot(w, fr.y)];
        match &self.faces[f].region {
            Region::Polygon { corners, holes } => {
                (0..corners.len()).all(|i| {
                    let side = sub2(corners[(i + 1) % corners.len()], corners[i]);
                    area2(side, sub2(q, corners[i])) >= -LINEAR * side[0].hypot(side[1])
                }) && holes.iter().all(|(c, r)| {
                    // Squares: with hundreds of holes, the roots would take most of the
                    // timing test's time.
                    let (w, least) = (sub2(q, *c), r - LINEAR);
                    dot2(w, w) >= least * least
                })
            }
            Region::Disc { radius } => q[0].hypot(q[1]) <= radius + LINEAR,
            Region::Band { low, high, angles } => {
                let h = dot(w, fr.z);
                let rho = q[0].hypot(q[1]);
                h >= low - LINEAR
                    && h <= high + LINEAR
                    && angles.is_none_or(|(a, b)| {
                        let slack = LINEAR / rho.max(LINEAR);
                        (q[1].atan2(q[0]) - a + slack).rem_euclid(TAU) <= b - a + 2.0 * slack
                    })
            }
        }
    }
    fn normal(&self, f: usize, p: P3) -> P3 {
        let face = &self.faces[f];
        let fr = curved_frame(&face.surface);
        let w = sub(p, fr.origin);
        let across = along(w, fr.z, -dot(w, fr.z));
        let out = match face.surface {
            Surface::Plane { .. } => return fr.z,
            Surface::Cylinder { .. } => unit(across),
            Surface::Cone { half_angle, .. } => {
                along(scale(unit(across), half_angle.cos()), fr.z, -half_angle.sin())
            }
            Surface::Sphere { .. } => unit(w),
        };
        scale(out, if face.hollow { -1.0 } else { 1.0 })
    }
    fn face_box(&self, f: usize) -> (P3, P3) {
        let face = &self.faces[f];
        let fr = curved_frame(&face.surface);
        let mut min = [f64::INFINITY; 3];
        let mut max = [f64::NEG_INFINITY; 3];
        let mut ball = |c: P3, reach: P3| {
            for k in 0..3 {
                min[k] = min[k].min(c[k] - reach[k]);
                max[k] = max[k].max(c[k] + reach[k]);
            }
        };
        let round = |r: f64| fr.z.map(|z| r * (1.0 - z * z).max(0.0).sqrt());
        match (&face.region, &face.surface) {
            (Region::Polygon { corners, .. }, _) => {
                for c in corners {
                    ball(along(along(fr.origin, fr.x, c[0]), fr.y, c[1]), [0.0; 3]);
                }
            }
            (Region::Disc { radius }, _) => ball(fr.origin, round(*radius)),
            (Region::Band { .. }, Surface::Sphere { radius, .. }) => {
                ball(fr.origin, [*radius; 3])
            }
            (Region::Band { low, high, .. }, s) => {
                for h in [*low, *high] {
                    let r = match s {
                        Surface::Cylinder { radius, .. } => *radius,
                        Surface::Cone { radius, half_angle, .. } => {
                            (radius + h * half_angle.tan()).abs()
                        }
                        _ => 0.0,
                    };
                    ball(along(fr.origin, fr.z, h), round(r));
                }
            }
        }
        (min, max)
    }
    fn edge_count(&self) -> usize {
        self.edges.len()
    }
    fn edge_range(&self, e: usize) -> Option<(f64, f64)> {
        match self.edges[e].shape {
            Shape::Segment { .. } => Some((0.0, 1.0)),
            Shape::Arc { from, to, .. } => Some((from, to)),
            Shape::Point => None,
        }
    }
    fn edge_point(&self, e: usize, t: f64) -> P3 {
        match &self.edges[e].shape {
            Shape::Segment { a, b, power } => along(*a, sub(*b, *a), t.powi(*power)),
            Shape::Arc { frame, radius, .. } => along(
                along(frame.origin, frame.x, radius * t.cos()),
                frame.y,
                radius * t.sin(),
            ),
            Shape::Point => [0.0; 3],
        }
    }
    fn edge_faces(&self, e: usize) -> Vec<usize> {
        self.edges[e].faces.clone()
    }
}

impl Model {
    fn segment(&mut self, a: P3, b: P3, faces: Vec<usize>) {
        self.edges.push(Edge { shape: Shape::Segment { a, b, power: 1 }, faces });
    }
    fn rim(&mut self, centre: P3, radius: f64, faces: Vec<usize>) {
        let shape = Shape::Arc { frame: upright(centre), radius, from: 0.0, to: TAU };
        self.edges.push(Edge { shape, faces });
    }
    fn disc(&mut self, centre: P3, radius: f64, up: f64) {
        self.faces.push(Face {
            surface: Surface::Plane { frame: frame(centre, [0.0, 0.0, up]) },
            region: Region::Disc { radius },
            hollow: false,
        });
    }
}

/// An axis-aligned block with round holes along z, given as (x, y, radius). Its faces are
/// numbered 2·axis + side, then one per hole; its edges: the twelve, then three per hole.
fn block(low: P3, high: P3, holes: &[(f64, f64, f64)]) -> Model {
    let mut m = Model::default();
    let corner = |s: [usize; 3]| -> P3 {
        let pick = |k: usize| if s[k] == 1 { high[k] } else { low[k] };
        [pick(0), pick(1), pick(2)]
    };
    for axis in 0..3 {
        for side in 0..2 {
            let (j, k) = ((axis + 1) % 3, (axis + 2) % 3);
            let mut ring: Vec<P3> = [(0, 0), (1, 0), (1, 1), (0, 1)]
                .iter()
                .map(|&(a, b)| {
                    let mut s = [0; 3];
                    s[axis] = side;
                    s[j] = a;
                    s[k] = b;
                    corner(s)
                })
                .collect();
            let mut z = [0.0; 3];
            z[axis] = 1.0;
            if side == 0 {
                ring.reverse();
                z[axis] = -1.0;
            }
            let x = unit(sub(ring[1], ring[0]));
            let fr = Frame { origin: ring[0], x, y: cross(z, x), z };
            let flat = |p: P3| {
                let w = sub(p, fr.origin);
                [dot(w, fr.x), dot(w, fr.y)]
            };
            let pierced = if axis == 2 { holes } else { &[] };
            m.faces.push(Face {
                surface: Surface::Plane { frame: fr },
                region: Region::Polygon {
                    corners: ring.iter().map(|&p| flat(p)).collect(),
                    holes: pierced
                        .iter()
                        .map(|h| (flat([h.0, h.1, ring[0][2]]), h.2))
                        .collect(),
                },
                hollow: false,
            });
        }
    }
    for axis in 0..3 {
        let (j, k) = ((axis + 1) % 3, (axis + 2) % 3);
        for a in 0..2 {
            for b in 0..2 {
                let mut s = [0; 3];
                s[j] = a;
                s[k] = b;
                let start = corner(s);
                s[axis] = 1;
                m.segment(start, corner(s), vec![2 * j + a, 2 * k + b]);
            }
        }
    }
    for &(x, y, r) in holes {
        let f = m.faces.len();
        m.faces.push(Face {
            surface: Surface::Cylinder { frame: upright([x, y, low[2]]), radius: r },
            region: Region::Band { low: 0.0, high: high[2] - low[2], angles: None },
            hollow: true,
        });
        m.rim([x, y, low[2]], r, vec![4, f]);
        m.rim([x, y, high[2]], r, vec![5, f]);
        m.segment([x + r, y, low[2]], [x + r, y, high[2]], vec![f, f]);
    }
    m
}

/// Edges: bottom rim, top rim, seam.
fn cylinder(r: f64, h: f64) -> Model {
    let mut m = Model::default();
    m.faces.push(Face {
        surface: Surface::Cylinder { frame: upright([0.0; 3]), radius: r },
        region: Region::Band { low: 0.0, high: h, angles: None },
        hollow: false,
    });
    m.disc([0.0; 3], r, -1.0);
    m.disc([0.0, 0.0, h], r, 1.0);
    m.rim([0.0; 3], r, vec![0, 1]);
    m.rim([0.0, 0.0, h], r, vec![0, 2]);
    m.segment([r, 0.0, 0.0], [r, 0.0, h], vec![0, 0]);
    m
}

/// Base radius 1 at height 0, apex at height 2.
fn cone() -> Model {
    let mut m = Model::default();
    m.faces.push(Face {
        surface: Surface::Cone {
            frame: upright([0.0; 3]),
            radius: 1.0,
            half_angle: -(0.5f64).atan(),
        },
        region: Region::Band { low: 0.0, high: 2.0, angles: None },
        hollow: false,
    });
    m.disc([0.0; 3], 1.0, -1.0);
    m.rim([0.0; 3], 1.0, vec![0, 1]);
    m.segment([1.0, 0.0, 0.0], [0.0, 0.0, 2.0], vec![0, 0]);
    m.edges.push(Edge { shape: Shape::Point, faces: vec![0] });
    m
}

fn ball(r: f64) -> Model {
    let mut m = Model::default();
    m.faces.push(Face {
        surface: Surface::Sphere { frame: upright([0.0; 3]), radius: r },
        region: Region::Band { low: -r, high: r, angles: None },
        hollow: false,
    });
    let meridian = Frame {
        origin: [0.0; 3],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 0.0, 1.0],
        z: [0.0, -1.0, 0.0],
    };
    let shape = Shape::Arc { frame: meridian, radius: r, from: -FRAC_PI_2, to: FRAC_PI_2 };
    m.edges.push(Edge { shape, faces: vec![0, 0] });
    m
}

// ---------------------------------------------------------------------------------------
// Helpers for checking
// ---------------------------------------------------------------------------------------

fn length(line: &DrawnLine) -> f64 {
    line.points.windows(2).map(|w| dist2(w[0], w[1])).sum()
}

fn of_kind(lines: &[DrawnLine], kind: LineKind) -> Vec<&DrawnLine> {
    lines.iter().filter(|l| l.kind == kind).collect()
}

fn near(a: P2, b: P2, eps: f64) -> bool {
    dist2(a, b) <= eps
}

/// Whether the line's ends are these, in either order.
fn joins(line: &DrawnLine, a: P2, b: P2, eps: f64) -> bool {
    let (p, q) = (line.points[0], line.points[line.points.len() - 1]);
    (near(p, a, eps) && near(q, b, eps)) || (near(p, b, eps) && near(q, a, eps))
}

// ---------------------------------------------------------------------------------------
// H1
// ---------------------------------------------------------------------------------------

#[test]
fn box_from_a_corner() {
    let m = block([0.0; 3], [1.0, 2.0, 3.0], &[]);
    let view = frame([0.0; 3], [1.0, 1.0, 1.0]);
    let d = draw(&m, &view, 1e-3).unwrap();
    assert_eq!((d.visible.len(), d.hidden.len()), (9, 3));
    for line in &d.hidden {
        // The far corner is the origin, which draws at (0, 0).
        assert_eq!(line.points.len(), 2);
        assert!(line.points.iter().any(|&p| near(p, [0.0, 0.0], 1e-9)));
    }
    assert!(d.visible.iter().all(|l| l.kind == LineKind::Sharp && l.points.len() == 2));
}

#[test]
fn box_from_the_front() {
    // Four edges are end on; the back four lie right behind the front four.
    let m = block([0.0; 3], [1.0, 2.0, 3.0], &[]);
    let d = draw(&m, &frame([0.0; 3], [1.0, 0.0, 0.0]), 1e-3).unwrap();
    assert_eq!((d.visible.len(), d.hidden.len()), (4, 4));
}

#[test]
fn cylinder_at_a_tilt() {
    let slant = 50f64.to_radians();
    let (s, c) = slant.sin_cos();
    let view = frame([0.0; 3], [s, 0.0, c]);
    // Tall and short (hidden through the side, through the top), and large, where the
    // outlines pass within LINEAR of the top rim for longer than the tolerance.
    for (r, h, tol) in [(1.0, 5.0, 1e-3), (1.0, 0.3, 1e-3), (100.0, 300.0, 1e-3)] {
        let d = draw(&cylinder(r, h), &view, tol).unwrap();
        assert_eq!(d.hidden.len(), 1, "r {r} h {h}");
        let far = &d.hidden[0];
        assert_eq!(far.kind, LineKind::Sharp);
        assert!(joins(far, [r, 0.0], [-r, 0.0], 0.02 * r));
        // The bottom rim's point at angle u draws at (r sin u, −r c cos u).
        assert!(far.points.iter().all(|p| p[1] >= -0.02 * r));
        assert!(far.points.iter().any(|p| p[1] > 0.99 * r * c));

        let outlines = of_kind(&d.visible, LineKind::Outline);
        assert_eq!(outlines.len(), 2);
        for x in [-r, r] {
            assert!(outlines.iter().any(|l| joins(l, [x, 0.0], [x, h * s], 1e-6)));
        }
        // The near half in two (the rim starts there), and the top rim.
        let sharp = of_kind(&d.visible, LineKind::Sharp);
        assert_eq!(sharp.len(), 3);
        assert!(sharp[..2].iter().all(|l| l.points.iter().all(|p| p[1] <= 0.02 * r)));
        assert!(near(sharp[2].points[0], sharp[2].points[sharp[2].points.len() - 1], 1e-9));
        for p in &sharp[2].points {
            let q = [p[0] / r, (p[1] - h * s) / (r * c)];
            assert!((q[0].hypot(q[1]) - 1.0).abs() < 1e-9);
        }
    }
}

#[test]
fn cylinder_in_two_halves() {
    // The edges between the halves are smooth: not drawn. One outline on each half.
    let mut m = cylinder(1.0, 2.0);
    m.faces[0].region = Region::Band { low: 0.0, high: 2.0, angles: Some((0.0, PI)) };
    m.faces.push(Face {
        surface: m.faces[0].surface,
        region: Region::Band { low: 0.0, high: 2.0, angles: Some((PI, TAU)) },
        hollow: false,
    });
    m.edges.clear();
    for (z, cap) in [(0.0, 1), (2.0, 2)] {
        for (from, to, side) in [(0.0, PI, 0), (PI, TAU, 3)] {
            let shape = Shape::Arc { frame: upright([0.0, 0.0, z]), radius: 1.0, from, to };
            m.edges.push(Edge { shape, faces: vec![side, cap] });
        }
    }
    for x in [1.0, -1.0] {
        m.segment([x, 0.0, 0.0], [x, 0.0, 2.0], vec![0, 3]);
    }
    let d = draw(&m, &frame([0.0; 3], [1.0, 0.2, 0.7]), 1e-3).unwrap();
    assert_eq!(of_kind(&d.visible, LineKind::Outline).len(), 2);
    assert_eq!(of_kind(&d.hidden, LineKind::Outline).len(), 0);
    let straight = |l: &&DrawnLine| l.kind == LineKind::Sharp && l.points.len() == 2;
    assert_eq!(d.visible.iter().chain(&d.hidden).filter(straight).count(), 0);
}

#[test]
fn cone_from_the_side_and_the_top() {
    let m = cone();
    let d = draw(&m, &frame([0.0; 3], [1.0, 0.0, 0.0]), 1e-3).unwrap();
    let outlines = of_kind(&d.visible, LineKind::Outline);
    assert_eq!(outlines.len(), 2);
    for x in [-1.0, 1.0] {
        assert!(outlines.iter().any(|l| joins(l, [0.0, 2.0], [x, 0.0], 1e-6)));
    }
    assert!(of_kind(&d.hidden, LineKind::Outline).is_empty());

    let d = draw(&m, &frame([0.0; 3], [0.0, 0.0, 1.0]), 1e-3).unwrap();
    assert_eq!(d.visible.len(), 1);
    assert_eq!(d.visible[0].kind, LineKind::Sharp);
    assert!(d.hidden.is_empty());
}

#[test]
fn ball_is_one_circle() {
    for z in [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.3, -0.5, 0.8]] {
        let d = draw(&ball(2.0), &frame([0.0; 3], z), 1e-3).unwrap();
        assert!(d.hidden.is_empty());
        assert_eq!(d.visible.len(), 1);
        let line = &d.visible[0];
        assert_eq!(line.kind, LineKind::Outline);
        assert!(near(line.points[0], line.points[line.points.len() - 1], 1e-9));
        for w in line.points.windows(2) {
            let middle = mix2(w[0], w[1], 0.5);
            assert!((w[0][0].hypot(w[0][1]) - 2.0).abs() < 1e-9);
            assert!(middle[0].hypot(middle[1]) > 2.0 - 1e-3);
        }
    }
}

#[test]
fn ball_partly_behind_a_block() {
    // The block covers x < 0 in the drawing: the circle splits in two, not three, wherever
    // its own start falls.
    for turn in 0..4 {
        let mut m = ball(1.0);
        let wall = block([-3.0, -3.0, 4.0], [0.0, 3.0, 5.0], &[]);
        m.faces.extend(wall.faces);
        let mut view = upright([0.0; 3]);
        for _ in 0..turn {
            view = Frame { x: view.y, y: scale(view.x, -1.0), ..view };
        }
        let d = draw(&m, &view, 1e-3).unwrap();
        assert_eq!((d.visible.len(), d.hidden.len()), (1, 1), "turn {turn}");
        assert!((length(&d.visible[0]) - PI).abs() < 0.01);
        assert!((length(&d.hidden[0]) - PI).abs() < 0.01);
    }
}

#[test]
fn hole_through_a_block() {
    let m = block([-2.0, -2.0, 0.0], [2.0, 2.0, 1.0], &[(0.0, 0.0, 0.8)]);
    let d = draw(&m, &frame([0.0; 3], [0.5, 0.2, 1.0]), 1e-3).unwrap();
    assert!(of_kind(&d.visible, LineKind::Outline).is_empty());
    assert_eq!(of_kind(&d.hidden, LineKind::Outline).len(), 2);
    // Part of the bottom rim is seen through the hole: a piece of line that is not
    // straight, besides the top rim.
    let round = d.visible.iter().filter(|l| l.points.len() > 2).count();
    assert!(round >= 2);
}

#[test]
fn line_behind_and_through_a_block() {
    // Behind a narrow post, with a parameter that runs unevenly along it: the post's edges
    // must show where to look.
    let mut m = block([-0.1, -1.0, -1.0], [0.1, 1.0, 1.0], &[]);
    m.edges.push(Edge {
        shape: Shape::Segment { a: [-4.0, 0.1, -3.0], b: [4.0, 0.3, -3.0], power: 3 },
        faces: vec![],
    });
    let view = upright([0.0; 3]);
    let d = draw(&m, &view, 1e-4).unwrap();
    let slanted = |lines: &[DrawnLine]| -> Vec<DrawnLine> {
        let runs = |l: &DrawnLine, k: usize| (l.points[0][k] - l.points[1][k]).abs() > 1e-4;
        lines.iter().filter(|l| runs(l, 0) && runs(l, 1)).cloned().collect()
    };
    let (seen, hidden) = (slanted(&d.visible), slanted(&d.hidden));
    assert_eq!((seen.len(), hidden.len()), (2, 1));
    assert!(joins(&hidden[0], [-0.1, 0.1975], [0.1, 0.2025], 1e-4));

    // Through the top face at x = −1/6, ending under the block.
    let mut m = block([-1.0; 3], [1.0; 3], &[]);
    m.edges.clear();
    m.segment([-0.5, 0.1, 3.0], [0.5, 0.1, -3.0], vec![]);
    let d = draw(&m, &view, 1e-4).unwrap();
    assert_eq!((d.visible.len(), d.hidden.len()), (1, 1));
    assert!(joins(&d.visible[0], [-0.5, 0.1], [-1.0 / 6.0, 0.1], 1e-4));
    assert!(joins(&d.hidden[0], [-1.0 / 6.0, 0.1], [0.5, 0.1], 1e-4));
}

#[test]
fn nothing_is_lost_or_doubled() {
    // Seen and hidden lengths add up to the edges' own drawn lengths.
    let m = block(
        [0.0; 3],
        [6.0, 4.0, 1.5],
        &[(1.0, 1.0, 0.5), (3.0, 1.0, 0.7), (5.0, 1.2, 0.4), (2.0, 3.0, 0.6), (4.5, 3.0, 0.8)],
    );
    let tol = 1e-3;
    for z in [[1.0, 1.0, 1.0], [0.2, -0.7, 0.4], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [-3.0, 1.0, -2.0]] {
        let view = frame([1.0, 2.0, 3.0], z);
        let d = draw(&m, &view, tol).unwrap();
        assert_eq!(d, draw(&m, &view, tol).unwrap());
        let all: Vec<&DrawnLine> = d.visible.iter().chain(&d.hidden).collect();
        assert!(all.iter().all(|l| l.points.iter().flatten().all(|v| v.is_finite())));
        let drawn: f64 =
            all.iter().filter(|l| l.kind == LineKind::Sharp).map(|l| length(l)).sum();
        let mut wanted = 0.0;
        for e in 0..m.edge_count() {
            let faces = m.edge_faces(e);
            if faces[0] == faces[1] {
                continue;
            }
            let (a, b) = m.edge_range(e).unwrap();
            let at = |i: usize| {
                let w = sub(m.edge_point(e, a + (b - a) * i as f64 / 4000.0), view.origin);
                [dot(w, view.x), dot(w, view.y)]
            };
            wanted += (0..4000).map(|i| dist2(at(i), at(i + 1))).sum::<f64>();
        }
        let slack = tol * 2.0 * all.len() as f64 + 5e-3 * wanted;
        assert!((drawn - wanted).abs() < slack, "{z:?}: {drawn} for {wanted}");
    }
}

#[test]
fn unusable_tolerances_and_empty_scenes() {
    let m = block([0.0; 3], [1.0; 3], &[]);
    let view = frame([0.0; 3], [1.0, 1.0, 1.0]);
    for tol in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(draw(&m, &view, tol), Err(()));
    }
    assert_eq!(draw(&Model::default(), &view, 1e-3), Ok(Drawing::default()));
    // Larger than everything: all dropped.
    assert_eq!(draw(&m, &view, 100.0), Ok(Drawing::default()));
}

/// The drawing with every curve taken the long way: all marks collected, then cut.
fn long_way(m: &Model, view: &Frame, tol: f64) -> Drawing {
    super::drawing::draw(m, view, tol, false)
}

#[test]
fn shortcuts_change_nothing() {
    let holes = [(1.0, 1.0, 0.35), (2.0, 1.0, 0.35), (3.0, 1.0, 0.35), (1.0, 2.0, 0.35), (2.3, 2.1, 0.5)];
    let mut post = block([0.0; 3], [4.0, 3.0, 0.8], &holes);
    post.segment([-1.0, 0.3, -1.0], [5.0, 2.0, 2.0], vec![]);
    let models = [
        block([0.0; 3], [1.0, 2.0, 3.0], &[]),
        block([0.0; 3], [4.0, 3.0, 0.8], &holes),
        post,
        cylinder(1.0, 5.0),
        cylinder(1.0, 0.3),
        cone(),
        ball(2.0),
    ];
    let along = [
        [1.0, 1.0, 1.0],
        [0.5, 0.3, 1.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        [0.0, -1.0, 0.0],
        [-0.3, 0.8, -0.4],
        [1.0, 0.2, 0.05],
    ];
    for (i, m) in models.iter().enumerate() {
        for z in along {
            for tol in [1e-2, 1e-3] {
                let view = frame([0.1, 0.2, 0.3], z);
                let quick = draw(m, &view, tol).unwrap();
                assert!(quick == long_way(m, &view, tol), "model {i} along {z:?} to {tol}");
            }
        }
    }
}

#[test]
#[ignore]
fn timing_plate_with_holes() {
    let holes: Vec<(f64, f64, f64)> = (0..17 * 17)
        .map(|i| ((i % 17) as f64 + 1.0, (i / 17) as f64 + 1.0, 0.35))
        .collect();
    let m = block([0.0; 3], [18.0, 18.0, 0.8], &holes);
    for z in [[0.5, 0.3, 1.0], [1.0, 1.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]] {
        let view = frame([0.0; 3], z);
        let started = std::time::Instant::now();
        let d = draw(&m, &view, 1e-3).unwrap();
        let taken = started.elapsed();
        assert!(d == long_way(&m, &view, 1e-3), "along {z:?}");
        println!(
            "{} faces, {} edges, seen along {z:?}: {:?} ({} seen, {} hidden lines)",
            m.face_count(),
            m.edge_count(),
            taken,
            d.visible.len(),
            d.hidden.len()
        );
    }
}

// ---------------------------------------------------------------------------------------
// R1, T1
// ---------------------------------------------------------------------------------------

#[test]
fn frame_round_a_circle() {
    let point = |u: f64| [3.0 * u.cos(), 3.0 * u.sin(), 0.0];
    let tangent = |u: f64| [-u.sin(), u.cos(), 0.0];
    let step = TAU / 40.0;
    let mut across = [1.0, 0.0, 0.0];
    let mut up = [0.0, 0.0, 1.0];
    for i in 0..40 {
        let (u, v) = (i as f64 * step, (i + 1) as f64 * step);
        across = double_reflection(point(u), tangent(u), across, point(v), tangent(v));
        up = double_reflection(point(u), tangent(u), up, point(v), tangent(v));
        assert!(norm(sub(across, [v.cos(), v.sin(), 0.0])) < 1e-12);
        assert!(norm(sub(up, [0.0, 0.0, 1.0])) < 1e-12);
    }
}

#[test]
fn frame_along_a_helix() {
    // Radius a, rise b per radian, speed c: torsion b/c². Against the curve's own normal
    // the frame turns by −torsion·length, that is −(b/c)·u.
    let (a, b) = (2.0f64, 0.5f64);
    let c = a.hypot(b);
    let point = |u: f64| [a * u.cos(), a * u.sin(), b * u];
    let tangent = |u: f64| [-a * u.sin() / c, a * u.cos() / c, b / c];
    let n = 400;
    let step = 2.0 * TAU / n as f64;
    let mut r = [-1.0, 0.0, 0.0];
    for i in 0..n {
        let (u, v) = (i as f64 * step, (i + 1) as f64 * step);
        r = double_reflection(point(u), tangent(u), r, point(v), tangent(v));
        assert!(dot(r, tangent(v)).abs() < 1e-12);
        assert!((norm(r) - 1.0).abs() < 1e-12);
        let normal = [-v.cos(), -v.sin(), 0.0];
        let binormal = cross(tangent(v), normal);
        let turn = -b / c * v;
        let wanted = add(scale(normal, turn.cos()), scale(binormal, turn.sin()));
        assert!(norm(sub(r, wanted)) < 1e-5, "at {v}");
    }
}

#[test]
fn frame_with_a_reflection_skipped() {
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    // Nothing moves; straight ahead; a corner turned on the spot (one reflection only, which
    // swaps the two directions).
    assert_eq!(double_reflection(x, x, y, x, x), y);
    assert!(norm(sub(double_reflection([0.0; 3], x, y, [5.0, 0.0, 0.0], x), y)) < 1e-15);
    let r = double_reflection([0.0; 3], x, y, [0.0; 3], y);
    assert!(norm(sub(r, x)) < 1e-15);
    assert!(norm(sub(double_reflection([0.0; 3], x, z, [0.0; 3], y), z)) < 1e-15);
}

#[test]
fn corners_that_turn_back() {
    let a = unit([1.0, 2.0, -0.5]);
    let side = unit(cross(a, [0.0, 0.0, 1.0]));
    let folded = |angle: f64| add(scale(a, -angle.cos()), scale(side, angle.sin()));
    assert!(turns_back(a, scale(a, -1.0)));
    assert!(turns_back(a, folded(1e-13)));
    assert!(!turns_back(a, folded(1e-11)));
    assert!(!turns_back(a, folded(1e-6)));
    assert!(!turns_back(a, side));
    assert!(!turns_back(a, a));
}
