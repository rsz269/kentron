//! L2: cutting faces closed by a seam.

use std::f64::consts::{FRAC_PI_2, PI};
#[allow(unused_imports)]
use crate::geometry::{ParametricCurve, ParametricSurface};

use crate::math::Frame;
use crate::geometry::surface::Surface;
use crate::topo::{AnyId, Attributes, EdgeId, Error, FaceId, Model, Ref};

use super::support::*;
use super::super::split_closed_faces;

/// Runs L2 on the built shape and checks what holds for every case: the result is the
/// shape, the check finds nothing new, the old face is gone from the shape, the areas add
/// up, no face is closed by a seam, and edges are shared as before. Returns the faces.
fn run(b: &mut Built, faces_after: usize, closed: bool) -> Vec<FaceId> {
    let before = b.m.check_below(b.root).unwrap();
    let area_before = total_area(&b.m, b.root);
    let seam_area = area(&b.m, b.face);
    assert!(close(seam_area, b.expected_area, 1e-6), "seam face area {} expected {}", seam_area, b.expected_area);
    if closed {
        assert_closed(&b.m, b.root);
    }

    let r = ok(split_closed_faces(&mut b.m, Ref::to(b.root)));
    assert_eq!(r, Ref::to(b.root));

    let after = b.m.check_below(b.root).unwrap();
    for d in &after {
        assert!(before.contains(d), "new defect {:?}", d);
    }
    let faces = b.m.below::<FaceId>(b.root).unwrap();
    assert_eq!(faces.len(), faces_after);
    assert!(!faces.contains(&b.face));
    let area_after = total_area(&b.m, b.root);
    assert!(close(area_after, area_before, 1e-7), "areas {} before, {} after", area_before, area_after);
    assert_no_seams(&b.m, b.root);
    if closed {
        assert_closed(&b.m, b.root);
    } else {
        assert_no_overuse(&b.m, b.root);
    }
    faces
}

/// The faces of `faces` on the same kind of surface as the original seam face.
fn pieces_of(m: &Model, faces: &[FaceId], like: &Surface) -> Vec<FaceId> {
    faces
        .iter()
        .copied()
        .filter(|&f| std::mem::discriminant(m.face(f).unwrap().surface()) == std::mem::discriminant(like))
        .collect()
}

/// Edges with a 3D curve used by both of two faces.
fn shared_edges(m: &Model, f: FaceId, g: FaceId) -> Vec<EdgeId> {
    let edges = |x: FaceId| -> Vec<EdgeId> { m.below::<EdgeId>(x).unwrap() };
    let (a, b) = (edges(f), edges(g));
    a.into_iter().filter(|e| b.contains(e) && !m.edge(*e).unwrap().is_degenerate()).collect()
}

fn point_near(m: &Model, v: crate::topo::VertexId, s: &Surface, u: f64, w: f64) -> bool {
    m.vertex(v).unwrap().point().distance(s.point(u, w)) <= 1e-9
}

#[test]
fn full_cylinder_with_end_caps() {
    for frame in frames() {
        let (r, h) = (2.0, 3.0);
        let mut b = cylinder(frame, r, h, true);
        let surface = b.m.face(b.face).unwrap().surface().clone();
        let faces = run(&mut b, 4, true);
        let m = &b.m;
        let pieces = pieces_of(m, &faces, &surface);
        assert_eq!(pieces.len(), 2);
        // The shell holds both pieces where the lateral face was, caps after them.
        let shell = m.below::<crate::topo::ShellId>(b.root).unwrap()[0];
        let held: Vec<AnyId> = m.children(shell.into()).unwrap().iter().map(|c| c.id).collect();
        assert_eq!(&held[..2], &[AnyId::from(pieces[0]), AnyId::from(pieces[1])]);
        for &p in &pieces {
            assert!(close(area(m, p), PI * r * h, 1e-7));
            assert_eq!(m.face(p).unwrap().surface(), &surface);
            assert!(!m.face(p).unwrap().flipped());
        }
        // The cut runs along u = π from the bottom circle to the top circle.
        let shared = shared_edges(m, pieces[0], pieces[1]);
        let cut: Vec<EdgeId> = shared
            .into_iter()
            .filter(|&e| {
                let x = m.edge(e).unwrap();
                point_near(m, x.start(), &surface, PI, 0.0) && point_near(m, x.end(), &surface, PI, h)
            })
            .collect();
        assert_eq!(cut.len(), 1);
        assert_eq!(m.edge(cut[0]).unwrap().curve(), Some(&surface.u_iso(PI)));
        assert_eq!(m.edge(cut[0]).unwrap().range(), (0.0, h));
        // The caps follow the split of their circles.
        for &f in &faces {
            if !pieces.contains(&f) {
                assert_eq!(m.loop_edges(m.face(f).unwrap().loops()[0]).unwrap().len(), 2);
            }
        }
    }
}

#[test]
fn partial_cylinder_has_no_seam_and_is_left_unchanged() {
    for frame in frames() {
        let mut b = partial_cylinder(frame, 1.0, 2.0);
        let epoch = b.m.epoch();
        let r = ok(split_closed_faces(&mut b.m, Ref::to(b.root)));
        assert_eq!(r, Ref::to(b.root));
        assert_eq!(b.m.epoch(), epoch);
        assert_eq!(b.m.below::<FaceId>(b.root).unwrap(), vec![b.face]);
        // A face without seam given directly is also left as it is.
        let r = ok(split_closed_faces(&mut b.m, Ref::to(b.face)));
        assert_eq!(r, Ref::to(b.face));
        assert_eq!(b.m.epoch(), epoch);
    }
}

#[test]
fn cone_is_cut_from_its_apex() {
    for frame in frames() {
        let mut b = cone(frame, 0.5, 1.5);
        let surface = b.m.face(b.face).unwrap().surface().clone();
        let lp = b.m.face(b.face).unwrap().loops()[0];
        let apex = b.m.edge(b.m.loop_edges(lp).unwrap()[0].id).unwrap().start();
        let faces = run(&mut b, 3, true);
        let m = &b.m;
        let pieces = pieces_of(m, &faces, &surface);
        assert_eq!(pieces.len(), 2);
        // The old seam also starts at the apex; the cut is the one on u = π.
        let cut: Vec<EdgeId> = shared_edges(m, pieces[0], pieces[1])
            .into_iter()
            .filter(|&e| m.edge(e).unwrap().start() == apex)
            .filter(|&e| m.edge(e).unwrap().curve() == Some(&surface.u_iso(PI)))
            .collect();
        assert_eq!(cut.len(), 1);
        // The apex pole became two degenerate halves, one per piece.
        for &p in &pieces {
            let poles = m.below::<EdgeId>(p).unwrap().into_iter().filter(|&e| m.edge(e).unwrap().is_degenerate()).count();
            assert_eq!(poles, 1);
        }
    }
}

#[test]
fn sphere_is_cut_from_pole_to_pole() {
    for frame in frames() {
        let mut b = sphere(frame, 1.25);
        let surface = b.m.face(b.face).unwrap().surface().clone();
        let faces = run(&mut b, 2, true);
        let m = &b.m;
        let cut: Vec<EdgeId> = shared_edges(m, faces[0], faces[1])
            .into_iter()
            .filter(|&e| {
                let x = m.edge(e).unwrap();
                point_near(m, x.start(), &surface, PI, -FRAC_PI_2) && x.range() == (-FRAC_PI_2, FRAC_PI_2)
            })
            .filter(|&e| m.edge(e).unwrap().curve() == Some(&surface.u_iso(PI)))
            .collect();
        assert_eq!(cut.len(), 1);
        for &f in &faces {
            assert!(close(area(m, f), 0.5 * b.expected_area, 1e-7));
        }
    }
}

#[test]
fn torus_is_cut_in_both_directions_into_four() {
    for frame in frames() {
        let mut b = torus(frame, 3.0, 1.0);
        let faces = run(&mut b, 4, true);
        for &f in &faces {
            assert!(close(area(&b.m, f), 0.25 * b.expected_area, 1e-7));
            assert_eq!(b.m.face(f).unwrap().loops().len(), 1);
        }
    }
}

#[test]
fn face_with_a_hole_across_the_cut() {
    for frame in frames() {
        let mut b = cylinder_with_hole(frame, 1.0, 4.0, (2.5, 4.0), (1.0, 2.5));
        let faces = run(&mut b, 2, false);
        for &f in &faces {
            // The hole is shared out: each piece has a single outer loop round it.
            assert_eq!(b.m.face(f).unwrap().loops().len(), 1);
        }
        assert!(close(total_area(&b.m, b.root), b.expected_area, 1e-6));
    }
}

#[test]
fn face_with_a_hole_on_one_side() {
    for frame in frames() {
        let mut b = cylinder_with_hole(frame, 1.0, 4.0, (0.5, 2.0), (1.0, 2.5));
        let faces = run(&mut b, 2, false);
        let loops: Vec<usize> = faces.iter().map(|&f| b.m.face(f).unwrap().loops().len()).collect();
        assert_eq!(loops, vec![2, 1]);
        let low = b.m.face(faces[0]).unwrap();
        assert_eq!(b.m.loop_(low.loops()[0]).unwrap().role(), crate::topo::LoopRole::Outer);
        assert_eq!(b.m.loop_(low.loops()[1]).unwrap().role(), crate::topo::LoopRole::Inner);
        assert!(close(total_area(&b.m, b.root), b.expected_area, 1e-6));
    }
}

// ---- boundaries with general 2D curves (Bezier2) ---------------------------------------

#[test]
fn wavy_boundary_crossing_the_cut_once() {
    for frame in frames() {
        let mut b = wavy_cylinder(frame, 1.5, 4.0);
        let faces = run(&mut b, 2, false);
        for &f in &faces {
            assert_eq!(b.m.face(f).unwrap().loops().len(), 1);
            // Each piece carries one half of the wave, over half of its 2D range.
            let halves: Vec<(f64, f64)> = b.m.loop_(b.m.face(f).unwrap().loops()[0])
                .unwrap()
                .uses()
                .iter()
                .filter(|&&u| matches!(b.m.edge_use(u).unwrap().curve2(), Some(crate::geometry::curve2::Curve2::Bezier(_))))
                .map(|&u| b.m.edge_use_curve2_range(u).unwrap())
                .collect();
            assert_eq!(halves.len(), 1);
            assert!(close(halves[0].1 - halves[0].0, 0.5, 1e-12), "{:?}", halves);
        }
        assert!(close(total_area(&b.m, b.root), b.expected_area, 1e-6));
    }
}

#[test]
fn wavy_hole_crossing_the_cut_twice() {
    // A deep bulge (crossings far apart) and a shallow one (crossings close together).
    for k in [1.0, 0.4005] {
        for frame in frames() {
            let mut b = cylinder_with_wavy_hole(frame, 1.0, 4.0, k);
            let faces = run(&mut b, 2, false);
            for &f in &faces {
                assert_eq!(b.m.face(f).unwrap().loops().len(), 1, "k = {}", k);
            }
            // The wave was split at its two crossings: three Bezier pieces in all.
            let bezier_uses: usize = faces
                .iter()
                .flat_map(|&f| b.m.face(f).unwrap().loops().to_vec())
                .flat_map(|lp| b.m.loop_(lp).unwrap().uses().to_vec())
                .filter(|&u| matches!(b.m.edge_use(u).unwrap().curve2(), Some(crate::geometry::curve2::Curve2::Bezier(_))))
                .count();
            assert_eq!(bezier_uses, 3, "k = {}", k);
            assert!(close(total_area(&b.m, b.root), b.expected_area, 1e-6), "k = {}", k);
        }
    }
}

#[test]
fn wavy_hole_crossing_the_cut_four_times() {
    // The hole's left side is u(s) = π + 20 Π (s − rᵢ) with roots 0.15, 0.4, 0.6, 0.85:
    // two lobes of the hole reach past the cut, and between them (0.4 < s < 0.6) a sliver
    // of the face is cut off from the rest of the high side, so that side gives two faces.
    let roots = [0.15, 0.4, 0.6, 0.85];
    let scale = 20.0;
    let xs: Vec<f64> = bernstein_from_roots(&roots, scale).into_iter().map(|b| PI + b).collect();
    // The sliver: r ∫ (u(s) − π) dv over 0.4 < s < 0.6, with dv = 2 ds; in x = s − 0.5 the
    // product is (x² − 0.35²)(x² − 0.1²).
    let (p, q) = (0.35f64 * 0.35, 0.1f64 * 0.1);
    let w = 0.1f64;
    let integral = 2.0 * (w.powi(5) / 5.0 - (p + q) * w.powi(3) / 3.0 + p * q * w);
    let sliver = scale * 2.0 * integral;
    for frame in frames() {
        let mut b = cylinder_with_bezier_hole(frame, 1.0, 4.0, &xs);
        let faces = run(&mut b, 3, false);
        for &f in &faces {
            assert_eq!(b.m.face(f).unwrap().loops().len(), 1);
        }
        let areas: Vec<f64> = faces.iter().map(|&f| area(&b.m, f)).collect();
        assert_eq!(areas.iter().filter(|&&a| close(a, sliver, 1e-6)).count(), 1, "{:?} sliver {}", areas, sliver);
        // The wave was split at its four crossings: five Bezier pieces in all.
        let bezier_uses: usize = faces
            .iter()
            .flat_map(|&f| b.m.face(f).unwrap().loops().to_vec())
            .flat_map(|lp| b.m.loop_(lp).unwrap().uses().to_vec())
            .filter(|&u| matches!(b.m.edge_use(u).unwrap().curve2(), Some(crate::geometry::curve2::Curve2::Bezier(_))))
            .count();
        assert_eq!(bezier_uses, 5);
        assert!(close(total_area(&b.m, b.root), b.expected_area, 1e-6));
    }
}

#[test]
fn wavy_hole_only_touching_the_cut() {
    for frame in frames() {
        let mut b = cylinder_with_wavy_hole(frame, 1.0, 4.0, 0.4);
        let faces = run(&mut b, 2, false);
        // Nothing of the hole was split: it lies whole in the high piece.
        let loops: Vec<usize> = faces.iter().map(|&f| b.m.face(f).unwrap().loops().len()).collect();
        assert_eq!(loops, vec![1, 2]);
        let high = b.m.face(faces[1]).unwrap();
        assert_eq!(b.m.loop_(high.loops()[1]).unwrap().role(), crate::topo::LoopRole::Inner);
        assert_eq!(b.m.loop_(high.loops()[1]).unwrap().uses().len(), 4);
        assert!(close(total_area(&b.m, b.root), b.expected_area, 1e-6));
    }
}

#[test]
fn holders_keep_orientation_placement_and_attributes() {
    let mut b = cylinder(Frame::WORLD, 1.0, 1.0, false);
    let shell = b.root;
    let placed = Ref::to(b.face).flipped().placed(&crate::math::Transform::translation(crate::math::Vector::new(0.0, 0.0, 5.0)));
    let c = b.m.add_compound(&[placed]).unwrap();
    b.m.set_ref_attributes(c.into(), 0, Some(Attributes::named("occurrence"))).unwrap();
    b.m.set_attributes(b.face.into(), Some(Attributes::named("lateral"))).unwrap();

    let r = ok(split_closed_faces(&mut b.m, Ref::to(c)));
    assert_eq!(r, Ref::to(c));
    let kids = b.m.children(c.into()).unwrap();
    assert_eq!(kids.len(), 2);
    for (i, k) in kids.iter().enumerate() {
        assert!(k.reversed);
        assert_eq!(k.placement, placed.placement);
        assert_eq!(b.m.ref_attributes(c.into(), i).unwrap(), Some(&Attributes::named("occurrence")));
        assert_eq!(b.m.attributes(k.id).unwrap(), Some(&Attributes::named("lateral")));
    }
    // The shell was outside the shape: it still holds the old face, which is still whole,
    // and (split_edge reaching the whole model) uses the split circles: 4 + 2 uses.
    assert_eq!(b.m.below::<FaceId>(shell).unwrap(), vec![b.face]);
    assert_eq!(b.m.check_below(shell), Ok(vec![]));
    assert_eq!(b.m.loop_edges(b.m.face(b.face).unwrap().loops()[0]).unwrap().len(), 6);
    assert_no_seams(&b.m, c.into());
}

#[test]
fn a_second_run_changes_nothing() {
    let mut b = torus(super::support::tilted(), 2.0, 0.5);
    ok(split_closed_faces(&mut b.m, Ref::to(b.root)));
    let epoch = b.m.epoch();
    ok(split_closed_faces(&mut b.m, Ref::to(b.root)));
    assert_eq!(b.m.epoch(), epoch);
}

/// A face closed by a seam given as the shape itself has nowhere to put its two pieces
/// (QUESTIONS.md, Q2): refused, nothing changed.
#[test]
fn a_seam_face_given_alone_is_refused() {
    let mut b = cylinder(Frame::WORLD, 1.0, 1.0, false);
    let epoch = b.m.epoch();
    assert!(matches!(split_closed_faces(&mut b.m, Ref::to(b.face)), Err(Error::NotAllowed(_))));
    assert_eq!(b.m.epoch(), epoch);
}
