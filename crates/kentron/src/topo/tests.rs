//! Unit tests, one or more per operation. Fixture: a tetrahedron built bottom-up.

use std::collections::HashSet;

use crate::topo::geometry::Motion;
use crate::topo::geometry::testing::{curve, curve2, surface};
use crate::topo::geometry::Transformable;
use crate::topo::geometry::{Point, Point2, Polyline, Transform, TriangleMesh};
use crate::topo::*;

const TOL: f64 = 1e-7;

fn p(x: f64, y: f64, z: f64) -> Point {
    Point { x, y, z }
}

/// Edge order: 01, 02, 03, 12, 13, 23.
const PAIRS: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
/// Faces as vertex cycles; every edge is used once in each direction across the faces.
const TRIS: [[usize; 3]; 4] = [[0, 1, 2], [0, 3, 1], [1, 3, 2], [0, 2, 3]];

struct Tet {
    m: Model,
    v: Vec<VertexId>,
    e: Vec<EdgeId>,
    f: Vec<FaceId>,
    shell: ShellId,
    solid: SolidId,
}

fn tet() -> Tet {
    let mut m = Model::new();
    let pts = [p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(0.0, 1.0, 0.0), p(0.0, 0.0, 1.0)];
    let v: Vec<VertexId> = pts.iter().map(|&q| m.add_vertex(q, TOL).unwrap()).collect();
    let e: Vec<EdgeId> = PAIRS
        .iter()
        .enumerate()
        .map(|(i, &(a, b))| m.add_edge(v[a], v[b], Some(curve(i as u32)), (0.0, 1.0), TOL).unwrap())
        .collect();
    let mut f = Vec::new();
    for (k, t) in TRIS.iter().enumerate() {
        let mut uses = Vec::new();
        for j in 0..3 {
            let (a, b) = (t[j], t[(j + 1) % 3]);
            let (lo, hi, rev) = if a < b { (a, b, false) } else { (b, a, true) };
            let ei = PAIRS.iter().position(|&q| q == (lo, hi)).unwrap();
            let tag = 100 + (k * 10 + j) as u32;
            uses.push(m.add_edge_use(e[ei], rev, Some(curve2(tag))).unwrap());
        }
        let l = m.add_loop(&uses, LoopRole::Outer).unwrap();
        f.push(m.add_face(surface(k as u32), TOL, false, &[l]).unwrap());
    }
    let faces: Vec<Child<FaceId>> = f.iter().map(|&x| Child::forward(x)).collect();
    let shell = m.add_shell(&faces).unwrap();
    let solid = m.add_solid(&[Child::forward(shell)]).unwrap();
    Tet { m, v, e, f, shell, solid }
}

fn any<I: Into<AnyId>>(x: I) -> AnyId {
    x.into()
}

fn first_loop(m: &Model, f: FaceId) -> LoopId {
    m.face(f).unwrap().loops()[0]
}

// ---- building and basic queries -------------------------------------------------------

#[test]
fn tetrahedron_is_consistent_and_counts_are_right() {
    let t = tet();
    assert!(t.m.check().is_empty(), "{:?}", t.m.check());
    assert_eq!(t.m.count(Kind::Vertex), 4);
    assert_eq!(t.m.count(Kind::Edge), 6);
    assert_eq!(t.m.count(Kind::EdgeUse), 12);
    assert_eq!(t.m.count(Kind::Loop), 4);
    assert_eq!(t.m.count(Kind::Face), 4);
    assert_eq!(t.m.kind_of(any(t.solid)), Ok(Kind::Solid));
    assert_eq!(any(t.f[0]).kind(), Kind::Face);
}

#[test]
fn queries_give_geometry_tolerance_and_children_in_order() {
    let t = tet();
    let m = &t.m;
    assert_eq!(m.vertex(t.v[1]).unwrap().point(), p(1.0, 0.0, 0.0));
    assert_eq!(m.tolerance_of(any(t.e[0])), Ok(Some(TOL)));
    assert_eq!(m.tolerance_of(any(t.shell)), Ok(None));
    assert_eq!(m.edge(t.e[0]).unwrap().curve(), Some(&curve(0)));
    assert_eq!(m.face(t.f[2]).unwrap().surface(), &surface(2));

    let kids = m.children(any(t.e[0])).unwrap();
    assert_eq!(kids, vec![Ref::to(t.v[0]), Ref::to(t.v[1])]);

    let lp = first_loop(m, t.f[0]);
    let uses = m.loop_(lp).unwrap().uses().to_vec();
    assert_eq!(m.children(any(lp)).unwrap(), uses.iter().map(|&u| Ref::to(u)).collect::<Vec<_>>());
    // f0 = 0→1→2: e01 forward, e12 forward, e02 reversed.
    let dirs: Vec<(EdgeId, bool)> =
        uses.iter().map(|&u| (m.edge_use(u).unwrap().edge(), m.edge_use(u).unwrap().reversed())).collect();
    assert_eq!(dirs, vec![(t.e[0], false), (t.e[3], false), (t.e[1], true)]);
    assert_eq!(m.edge_use_ends(uses[2]), Ok((t.v[2], t.v[0])));
    assert_eq!(m.edge_use(uses[0]).unwrap().owner(), Some(any(lp)));
    assert!(!m.edge_use(uses[0]).unwrap().is_embedded());
    assert_eq!(m.loop_(lp).unwrap().owner(), Some(t.f[0]));

    let shell_kids = m.children(any(t.shell)).unwrap();
    assert_eq!(shell_kids.len(), 4);
    assert_eq!(shell_kids[3], Ref::to(t.f[3]));
    assert_eq!(m.child_count(any(t.solid)), Ok(1));
}

#[test]
fn closed_degenerate_and_seam_edges() {
    let mut m = Model::new();
    let vb = m.add_vertex(p(1.0, 0.0, 0.0), TOL).unwrap();
    let vt = m.add_vertex(p(1.0, 0.0, 1.0), TOL).unwrap();
    let tau = std::f64::consts::TAU;
    let bottom = m.add_edge(vb, vb, Some(curve(1)), (0.0, tau), TOL).unwrap();
    let top = m.add_edge(vt, vt, Some(curve(2)), (0.0, tau), TOL).unwrap();
    let seam = m.add_edge(vb, vt, Some(curve(3)), (0.0, 1.0), TOL).unwrap();
    assert!(m.edge(bottom).unwrap().is_closed());
    assert_eq!(m.children(any(bottom)).unwrap(), vec![Ref::to(vb)]);

    // Degenerate edge: no curve, one vertex.
    let pole = m.add_edge(vt, vt, None, (0.0, tau), TOL).unwrap();
    assert!(m.edge(pole).unwrap().is_degenerate());
    assert!(matches!(m.add_edge(vb, vt, None, (0.0, 1.0), TOL), Err(Error::InvalidValue(_))));

    // Lateral face of a cylinder: the seam is used twice, once each way, different 2D curves.
    let u1 = m.add_edge_use(bottom, false, Some(curve2(11))).unwrap();
    let u2 = m.add_edge_use(seam, false, Some(curve2(12))).unwrap();
    let u3 = m.add_edge_use(top, true, Some(curve2(13))).unwrap();
    let u4 = m.add_edge_use(seam, true, Some(curve2(14))).unwrap();
    let l = m.add_loop(&[u1, u2, u3, u4], LoopRole::Outer).unwrap();
    let face = m.add_face(surface(9), TOL, false, &[l]).unwrap();
    assert_eq!(m.check_below(any(face)), Ok(vec![]));
    assert_ne!(m.edge_use(u2).unwrap().curve2(), m.edge_use(u4).unwrap().curve2());
    assert_eq!(m.ids_below(any(face), Kind::Edge).unwrap(), vec![any(bottom), any(seam), any(top)]);

    // A face with no loop (e.g. a whole sphere).
    let sphere = m.add_face(surface(10), TOL, true, &[]).unwrap();
    assert!(m.face(sphere).unwrap().loops().is_empty());
    assert!(m.face(sphere).unwrap().flipped());
    assert_eq!(m.check_below(any(sphere)), Ok(vec![]));
}

#[test]
fn building_rejects_bad_input_without_changing_anything() {
    let mut t = tet();
    let epoch = t.m.epoch();
    assert!(matches!(t.m.add_vertex(p(f64::NAN, 0.0, 0.0), TOL), Err(Error::InvalidValue(_))));
    assert!(matches!(t.m.add_vertex(p(0.0, 0.0, 0.0), -1.0), Err(Error::InvalidValue(_))));
    assert!(matches!(t.m.add_edge(t.v[0], t.v[1], Some(curve(1)), (1.0, 0.0), TOL), Err(Error::InvalidValue(_))));
    let owned = t.m.loop_(first_loop(&t.m, t.f[0])).unwrap().uses()[0];
    assert_eq!(t.m.add_loop(&[owned], LoopRole::Outer), Err(Error::AlreadyOwned(any(owned))));
    let free = t.m.add_edge_use(t.e[0], false, None).unwrap();
    assert_eq!(t.m.add_loop(&[free, free], LoopRole::Outer), Err(Error::Duplicate(any(free))));
    let lp = first_loop(&t.m, t.f[0]);
    assert_eq!(t.m.add_face(surface(1), TOL, false, &[lp]), Err(Error::AlreadyOwned(any(lp))));
    let scale = Transform::from_rows([[2.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]]).unwrap();
    assert_eq!(t.m.add_compound(&[Ref::to(t.solid).placed(&scale)]), Err(Error::NotRigid));
    assert!(matches!(t.m.add_compound(&[Ref::to(lp)]), Err(Error::NotAllowed(_))));
    // Only the successful add_edge_use advanced the clock.
    assert_eq!(t.m.epoch(), epoch + 1);
    assert!(!format!("{}", Error::NotRigid).is_empty());
}

// ---- stale ids and reclamation ------------------------------------------------------

#[test]
fn reclaim_releases_unreachable_and_detects_stale_ids() {
    let mut t = tet();
    let stray = t.m.add_vertex(p(5.0, 5.0, 5.0), TOL).unwrap();
    let r = t.m.reclaim(&[any(t.solid)]);
    assert_eq!(r.get(Kind::Vertex), 1);
    assert_eq!(r.total(), 1);
    assert!(!t.m.is_live(stray));
    assert!(matches!(t.m.vertex(stray), Err(Error::Stale(_))));
    assert!(t.m.check().is_empty());

    // The slot is reused, with a new generation; the old id stays stale.
    let cap = t.m.vertices.capacity();
    let again = t.m.add_vertex(p(6.0, 6.0, 6.0), TOL).unwrap();
    assert_eq!(t.m.vertices.capacity(), cap);
    assert_eq!(again.index(), stray.index());
    assert_ne!(again.generation(), stray.generation());
    assert!(matches!(t.m.vertex(stray), Err(Error::Stale(_))));
    assert_eq!(t.m.vertex(again).unwrap().point(), p(6.0, 6.0, 6.0));
    assert!(matches!(t.m.ids_below(any(stray), Kind::Vertex), Err(Error::Stale(_))));
}

#[test]
fn reclaim_keeping_a_loop_keeps_its_face_whole() {
    let mut t = tet();
    let lp = first_loop(&t.m, t.f[0]);
    let r = t.m.reclaim(&[any(lp)]);
    assert!(t.m.is_live(t.f[0]));
    assert!(!t.m.is_live(t.f[1]));
    assert!(!t.m.is_live(t.solid));
    assert!(t.m.is_live(t.e[0]) && t.m.is_live(t.e[3]) && t.m.is_live(t.e[1]));
    assert!(!t.m.is_live(t.e[4]));
    assert_eq!(r.get(Kind::Face), 3);
    assert!(t.m.check().is_empty(), "{:?}", t.m.check());
}

// ---- listing ----------------------------------------------------------------------------

#[test]
fn listing_is_distinct_and_in_documented_preorder() {
    let t = tet();
    let edges = t.m.ids_below(any(t.solid), Kind::Edge).unwrap();
    // Pre-order: f0 gives e01, e12, e02; f1 adds e03, e13; f2 adds e23.
    let want: Vec<AnyId> = [0, 3, 1, 2, 4, 5].iter().map(|&i| any(t.e[i])).collect();
    assert_eq!(edges, want);
    let verts: Vec<VertexId> = t.m.below(t.solid).unwrap();
    assert_eq!(verts, t.v);
    let faces: Vec<FaceId> = t.m.below(t.solid).unwrap();
    assert_eq!(faces, t.f);
    assert_eq!(t.m.ids_below(any(t.solid), Kind::Solid).unwrap(), vec![any(t.solid)]);
    assert_eq!(t.m.all_below(any(t.solid)).unwrap().len(), 1 + 1 + 4 + 4 + 12 + 6 + 4);

    // Same construction, same order and same slots (the model serial differs).
    let t2 = tet();
    let slots = |ids: Vec<AnyId>| ids.into_iter().map(|i| (i.kind(), i.index(), i.generation())).collect::<Vec<_>>();
    assert_eq!(slots(t2.m.ids_below(any(t2.solid), Kind::Edge).unwrap()), slots(edges));
    assert_ne!(t2.m.serial(), t.m.serial());
}

#[test]
fn placed_occurrences_are_listed_per_placement() {
    let mut t = tet();
    let a = crate::topo::geometry::shift(10.0, 0.0, 0.0);
    let b = crate::topo::geometry::shift(20.0, 0.0, 0.0);
    let c = t.m.add_compound(&[Ref::to(t.solid).placed(&a), Ref::to(t.solid).placed(&b).flipped()]).unwrap();
    let outer = t.m.add_compound(&[Ref::to(c).placed(&a)]).unwrap();

    assert_eq!(t.m.ids_below(any(c), Kind::Solid).unwrap().len(), 1);
    let solids = t.m.refs_below(&Ref::to(c), Kind::Solid).unwrap();
    assert_eq!(solids.len(), 2);
    assert_eq!(solids[0].placement, Some(a));
    assert!(!solids[0].reversed);
    assert!(solids[1].reversed);
    assert_eq!(t.m.refs_below(&Ref::to(c), Kind::Vertex).unwrap().len(), 8);

    // Placements compose: member placement first, then the parent's.
    let nested = t.m.refs_below(&Ref::to(outer), Kind::Solid).unwrap();
    assert_eq!(nested[0].placement, Some(a.then(&a)));
    assert_eq!(nested[1].placement, Some(b.then(&a)));
}

#[test]
fn orientation_composes_through_references() {
    let mut t = tet();
    t.m.set_child_reversed(any(t.shell), 0, true).unwrap();
    let faces = t.m.refs_below(&Ref::to(t.shell), Kind::Face).unwrap();
    assert!(faces[0].reversed && !faces[1].reversed);
    let faces = t.m.refs_below(&Ref::to(t.shell).flipped(), Kind::Face).unwrap();
    assert!(!faces[0].reversed && faces[1].reversed);
    assert!(t.m.shell(t.shell).unwrap().faces()[0].reversed);
    assert!(matches!(t.m.set_child_reversed(any(t.f[0]), 0, true), Err(Error::NotAllowed(_))));
}

// ---- upward queries --------------------------------------------------------------------

#[test]
fn ancestors_within_a_shape() {
    let t = tet();
    let faces = t.m.ancestors(any(t.solid), any(t.e[0]), Kind::Face).unwrap();
    assert_eq!(faces, vec![any(t.f[0]), any(t.f[1])]);
    let edges = t.m.ancestors(any(t.solid), any(t.v[0]), Kind::Edge).unwrap();
    assert_eq!(edges, vec![any(t.e[0]), any(t.e[1]), any(t.e[2])]);

    let idx = AncestorIndex::build(&t.m, any(t.solid), Kind::Edge, Kind::Face).unwrap();
    assert_eq!(idx.parents_of(t.e[5]).to_vec(), vec![any(t.f[2]), any(t.f[3])]);
    assert!(idx.parents_of(t.v[0]).is_empty());

    // Within a smaller shape, only that shape's users count.
    assert_eq!(t.m.ancestors(any(t.f[0]), any(t.e[0]), Kind::Face).unwrap(), vec![any(t.f[0])]);
}

/// The definition the single-walk index must agree with: for each parent in pre-order,
/// every entity of the child kind below it.
fn naive_ancestors(m: &Model, root: AnyId, child: Kind, parent: Kind) -> std::collections::HashMap<AnyId, Vec<AnyId>> {
    let mut map: std::collections::HashMap<AnyId, Vec<AnyId>> = std::collections::HashMap::new();
    for p in m.ids_below(root, parent).unwrap() {
        for c in m.ids_below(p, child).unwrap() {
            if c != p {
                map.entry(c).or_default().push(p);
            }
        }
    }
    map
}

#[test]
fn single_walk_ancestor_index_matches_the_definition_for_every_kind_pair() {
    let mut t = tet();
    // Sharing and instancing: a second solid sharing f0, a shell using f1 twice (placed),
    // nested compounds referring to the same solids several times.
    let s2 = t.m.add_shell(&[Child::backward(t.f[0]), Child::forward(t.f[1]),
        Child::forward(t.f[1]).placed(&crate::topo::geometry::shift(0.0, 0.0, 4.0))]).unwrap();
    let solid2 = t.m.add_solid(&[Child::forward(s2)]).unwrap();
    let inner = t.m.add_compound(&[Ref::to(t.solid), Ref::to(solid2), Ref::to(t.e[5])]).unwrap();
    let outer = t.m.add_compound(&[
        Ref::to(inner),
        Ref::to(inner).placed(&crate::topo::geometry::shift(9.0, 0.0, 0.0)),
        Ref::to(t.solid),
        Ref::to(t.f[2]),
    ]).unwrap();
    for root in [any(outer), any(inner), any(t.solid), any(t.f[0]), any(t.e[0])] {
        for &child in Kind::ALL.iter() {
            for &parent in Kind::ALL.iter() {
                let idx = AncestorIndex::build(&t.m, root, child, parent).unwrap();
                let want = naive_ancestors(&t.m, root, child, parent);
                for c in t.m.ids_below(root, child).unwrap() {
                    let expected: &[AnyId] = want.get(&c).map(|v| v.as_slice()).unwrap_or(&[]);
                    assert_eq!(idx.parents_of(c), expected, "root {} child {} {:?} over {:?}", root, c, child, parent);
                }
            }
        }
    }
    // Spot checks.
    let idx = AncestorIndex::build(&t.m, any(outer), Kind::Face, Kind::Solid).unwrap();
    assert_eq!(idx.parents_of(t.f[0]).to_vec(), vec![any(t.solid), any(solid2)]);
    let idx = AncestorIndex::build(&t.m, any(outer), Kind::Edge, Kind::Compound).unwrap();
    assert_eq!(idx.parents_of(t.e[5]).to_vec(), vec![any(outer), any(inner)]);
    assert!(AncestorIndex::build(&t.m, any(outer), Kind::Face, Kind::Edge).unwrap().parents_of(t.f[0]).is_empty());
}

#[test]
fn face_shared_by_two_solids() {
    let mut t = tet();
    // A second solid sharing face f0 (used reversed on its side).
    let s2 = t.m.add_shell(&[Child::backward(t.f[0])]).unwrap();
    let solid2 = t.m.add_solid(&[Child::forward(s2)]).unwrap();
    let all = t.m.add_compound(&[Ref::to(t.solid), Ref::to(solid2)]).unwrap();
    let users = t.m.ancestors(any(all), any(t.f[0]), Kind::Solid).unwrap();
    assert_eq!(users, vec![any(t.solid), any(solid2)]);
    assert_eq!(t.m.ids_below(any(all), Kind::Face).unwrap().len(), 4);
}

// ---- same / identical ------------------------------------------------------------------

#[test]
fn same_entity_versus_identical() {
    let t = tet();
    let a = Ref::to(t.f[0]);
    let flipped = a.flipped();
    let moved = a.placed(&crate::topo::geometry::shift(1.0, 0.0, 0.0));
    assert!(a.same_entity(&flipped) && !a.identical(&flipped));
    assert!(a.same_entity(&moved) && !a.identical(&moved));
    assert!(a.identical(&a.placed(&Transform::IDENTITY)));
    assert!(a.identical(&flipped.flipped()));
    assert!(!a.same_entity(&Ref::to(t.f[1])));
    assert_eq!(a, Ref::oriented(t.f[0], false));
}

// ---- geometry changes and attached meshes ---------------------------------------------

#[test]
fn geometry_changes_drop_meshes_and_polylines() {
    let mut t = tet();
    let mesh = TriangleMesh::new(vec![p(0.0, 0.0, 0.0)], vec![]);
    t.m.set_face_mesh(t.f[0], Some(mesh.clone())).unwrap();
    t.m.set_face_tolerance(t.f[0], 1e-6).unwrap();
    assert_eq!(t.m.face(t.f[0]).unwrap().mesh(), Some(&mesh));
    assert_eq!(t.m.face(t.f[0]).unwrap().tolerance(), 1e-6);
    t.m.set_face_surface(t.f[0], surface(50)).unwrap();
    assert!(t.m.face(t.f[0]).unwrap().mesh().is_none());
    assert_eq!(t.m.face(t.f[0]).unwrap().surface(), &surface(50));

    t.m.set_face_mesh(t.f[0], Some(mesh)).unwrap();
    let u = t.m.loop_(first_loop(&t.m, t.f[0])).unwrap().uses()[0];
    t.m.set_edge_use_curve2(u, Some(curve2(77))).unwrap();
    assert!(t.m.face(t.f[0]).unwrap().mesh().is_none());

    t.m.set_edge_polyline(t.e[0], Some(Polyline::default())).unwrap();
    t.m.set_edge_tolerance(t.e[0], 1e-5).unwrap();
    assert!(t.m.edge(t.e[0]).unwrap().polyline().is_some());
    t.m.set_edge_curve(t.e[0], Some(curve(60)), (0.0, 2.0)).unwrap();
    assert!(t.m.edge(t.e[0]).unwrap().polyline().is_none());
    assert_eq!(t.m.edge(t.e[0]).unwrap().range(), (0.0, 2.0));
    assert!(matches!(t.m.set_edge_curve(t.e[0], None, (0.0, 1.0)), Err(Error::InvalidValue(_))));

    t.m.set_vertex_point(t.v[3], p(0.0, 0.0, 2.0)).unwrap();
    t.m.set_vertex_tolerance(t.v[3], 1e-4).unwrap();
    assert_eq!(t.m.vertex(t.v[3]).unwrap().point(), p(0.0, 0.0, 2.0));
    assert_eq!(t.m.vertex(t.v[3]).unwrap().tolerance(), 1e-4);
    assert!(matches!(t.m.set_vertex_tolerance(t.v[3], f64::INFINITY), Err(Error::InvalidValue(_))));
}

// ---- local structural edits ------------------------------------------------------------

#[test]
fn insert_and_remove_children() {
    let mut t = tet();
    let lp = first_loop(&t.m, t.f[0]);
    let removed = t.m.remove_child(any(lp), 1).unwrap();
    let u = EdgeUseId::from_any(removed.id).unwrap();
    assert_eq!(t.m.edge_use(u).unwrap().owner(), None);
    let defects = t.m.check_below(any(t.f[0])).unwrap();
    assert!(defects.iter().any(|d| matches!(d, Defect::OpenLoop { .. })), "{:?}", defects);

    t.m.insert_child(any(lp), 1, removed).unwrap();
    assert_eq!(t.m.check_below(any(t.f[0])), Ok(vec![]));
    assert_eq!(t.m.insert_child(any(lp), 0, removed), Err(Error::AlreadyOwned(removed.id)));
    assert_eq!(
        t.m.insert_child(any(t.shell), 0, Ref::to(t.v[0])),
        Err(Error::WrongKind { expected: Kind::Face, found: Kind::Vertex })
    );
    assert_eq!(t.m.insert_child(any(t.shell), 9, Ref::to(t.f[0])), Err(Error::IndexOutOfRange { index: 9, len: 4 }));
    assert!(matches!(t.m.insert_child(any(t.e[0]), 0, Ref::to(t.v[0])), Err(Error::NotAllowed(_))));
    let scale = Transform::from_rows([[2.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]]).unwrap();
    assert_eq!(t.m.insert_child(any(t.shell), 0, Ref::to(t.f[0]).placed(&scale)), Err(Error::NotRigid));
    assert!(matches!(
        t.m.insert_child(any(t.f[0]), 0, Ref::to(first_loop(&t.m, t.f[1])).placed(&crate::topo::geometry::shift(1.0, 0.0, 0.0))),
        Err(Error::NotAllowed(_))
    ));

    let gone = t.m.remove_child(any(t.shell), 3).unwrap();
    assert_eq!(gone, Ref::to(t.f[3]));
    assert_eq!(t.m.shell(t.shell).unwrap().faces().len(), 3);
    t.m.insert_child(any(t.shell), 3, gone.flipped()).unwrap();
    assert!(t.m.shell(t.shell).unwrap().faces()[3].reversed);

    let fl = t.m.remove_child(any(t.f[1]), 0).unwrap();
    assert_eq!(t.m.loop_(LoopId::from_any(fl.id).unwrap()).unwrap().owner(), None);
    t.m.insert_child(any(t.f[1]), 0, fl).unwrap();
    assert_eq!(t.m.check(), vec![]);

    t.m.set_edge_vertices(t.e[5], t.v[3], t.v[2]).unwrap();
    assert_eq!(t.m.edge(t.e[5]).unwrap().start(), t.v[3]);
}

#[test]
fn compounds_never_contain_themselves() {
    let mut m = Model::new();
    let c2 = m.add_compound(&[]).unwrap();
    let c1 = m.add_compound(&[Ref::to(c2)]).unwrap();
    assert_eq!(m.insert_child(any(c2), 0, Ref::to(c1)), Err(Error::WouldCreateCycle));
    assert_eq!(m.insert_child(any(c1), 0, Ref::to(c1)), Err(Error::WouldCreateCycle));
    let c3 = m.add_compound(&[]).unwrap();
    m.insert_child(any(c2), 0, Ref::to(c3)).unwrap();
    assert_eq!(m.ids_below(any(c1), Kind::Compound).unwrap(), vec![any(c1), any(c2), any(c3)]);
    let r = m.remove_child(any(c2), 0).unwrap();
    assert_eq!(r, Ref::to(c3));
}

// ---- replace / remove within a shape ------------------------------------------------

#[test]
fn replace_copy_on_write_leaves_original_and_shares_untouched_parts() {
    let mut t = tet();
    let nv = t.m.add_vertex(p(0.0, 0.0, 0.0), TOL).unwrap();
    let r = t.m.replace_within(any(t.solid), any(t.v[0]), Some(any(nv)), Mode::CopyOnWrite).unwrap();
    let root = r.root.unwrap();
    assert_ne!(root, any(t.solid));
    let verts: Vec<VertexId> = t.m.below(root).unwrap();
    assert!(verts.contains(&nv) && !verts.contains(&t.v[0]));
    let old_verts: Vec<VertexId> = t.m.below(t.solid).unwrap();
    assert_eq!(old_verts, t.v);
    let faces: Vec<FaceId> = t.m.below(root).unwrap();
    assert!(faces.contains(&t.f[2]), "face without v0 is shared, not copied");
    assert!(!faces.contains(&t.f[0]));
    let edges: Vec<EdgeId> = t.m.below(root).unwrap();
    assert_eq!(edges.len(), 6, "copied edges are shared between copied faces");
    assert_eq!(r.records[0], Record::changed_into(any(t.v[0]), any(nv)));
    assert!(r.records.contains(&Record::changed_into(any(t.solid), root)));
    assert_eq!(t.m.check(), vec![]);
}

#[test]
fn replace_in_place_edits_users() {
    let mut t = tet();
    let ne = t.m.add_edge(t.v[0], t.v[1], Some(curve(99)), (0.0, 1.0), TOL).unwrap();
    let r = t.m.replace_within(any(t.solid), any(t.e[0]), Some(any(ne)), Mode::InPlace).unwrap();
    assert_eq!(r.root, Some(any(t.solid)));
    assert_eq!(r.records, vec![Record::changed_into(any(t.e[0]), any(ne))]);
    let edges: Vec<EdgeId> = t.m.below(t.solid).unwrap();
    assert!(edges.contains(&ne) && !edges.contains(&t.e[0]));
    assert_eq!(t.m.check_below(any(t.solid)), Ok(vec![]));

    // Merge vertex v3 into a new vertex, in place.
    let nv = t.m.add_vertex(p(0.0, 0.0, 1.0), TOL).unwrap();
    t.m.replace_within(any(t.solid), any(t.v[3]), Some(any(nv)), Mode::InPlace).unwrap();
    assert_eq!(t.m.edge(t.e[2]).unwrap().end(), nv);
    assert_eq!(t.m.check_below(any(t.solid)), Ok(vec![]));
}

#[test]
fn replace_with_removal_and_refusals() {
    let mut t = tet();
    let r = t.m.replace_within(any(t.solid), any(t.f[3]), None, Mode::CopyOnWrite).unwrap();
    let faces: Vec<FaceId> = t.m.below(r.root.unwrap()).unwrap();
    assert_eq!(faces, vec![t.f[0], t.f[1], t.f[2]]);
    assert_eq!(r.records[0], Record::deleted(any(t.f[3])));
    assert_eq!(t.m.shell(t.shell).unwrap().faces().len(), 4);

    t.m.replace_within(any(t.solid), any(t.f[3]), None, Mode::InPlace).unwrap();
    assert_eq!(t.m.shell(t.shell).unwrap().faces().len(), 3);

    assert!(matches!(t.m.replace_within(any(t.solid), any(t.e[0]), None, Mode::InPlace), Err(Error::NotAllowed(_))));
    assert_eq!(
        t.m.replace_within(any(t.solid), any(t.e[0]), Some(any(t.v[0])), Mode::InPlace),
        Err(Error::WrongKind { expected: Kind::Edge, found: Kind::Vertex })
    );
    let lp = first_loop(&t.m, t.f[0]);
    assert!(matches!(t.m.replace_within(any(t.solid), any(lp), None, Mode::InPlace), Err(Error::NotAllowed(_))));

    // Not below the root: nothing changes, nothing recorded.
    let nf = t.m.add_face(surface(3), TOL, false, &[]).unwrap();
    let r = t.m.replace_within(any(t.f[0]), any(t.f[1]), Some(any(nf)), Mode::CopyOnWrite).unwrap();
    assert_eq!(r.root, Some(any(t.f[0])));
    assert!(r.records.is_empty());
}

#[test]
fn replace_in_place_refuses_compound_cycles() {
    let mut m = Model::new();
    let leaf = m.add_compound(&[]).unwrap();
    let mid = m.add_compound(&[Ref::to(leaf)]).unwrap();
    let top = m.add_compound(&[Ref::to(mid)]).unwrap();
    // Replacing leaf by top inside mid would put top below itself.
    assert_eq!(m.replace_within(any(top), any(leaf), Some(any(top)), Mode::InPlace), Err(Error::WouldCreateCycle));
    // Copy-on-write cannot create a cycle: the rebuilt parents are new entities.
    let r = m.replace_within(any(top), any(leaf), Some(any(top)), Mode::CopyOnWrite).unwrap();
    assert!(m.check().is_empty());
    assert_ne!(r.root, Some(any(top)));
}

// ---- reverse --------------------------------------------------------------------------

#[test]
fn reversing_references() {
    let t = tet();
    let r = Ref::to(t.solid);
    assert!(r.flipped().reversed);
    assert!(!r.flipped().flipped().reversed);
    let o = Child::forward(t.f[0]).flipped();
    assert!(o.reversed);
    assert_eq!(Ref::from(o), Ref::oriented(t.f[0], true));
}

// ---- copies ---------------------------------------------------------------------------

#[test]
fn shallow_copy_shares_children_and_copies_exclusive_ones() {
    let mut t = tet();
    t.m.set_face_mesh(t.f[0], Some(TriangleMesh::default())).unwrap();
    let c = t.m.shallow_copy(any(t.f[0])).unwrap();
    let nf = FaceId::from_any(c.root).unwrap();
    assert_ne!(nf, t.f[0]);
    let e_new: Vec<EdgeId> = t.m.below(nf).unwrap();
    let e_old: Vec<EdgeId> = t.m.below(t.f[0]).unwrap();
    assert_eq!(e_new, e_old);
    assert_ne!(first_loop(&t.m, nf), first_loop(&t.m, t.f[0]));
    assert!(t.m.face(nf).unwrap().mesh().is_some());
    assert_eq!(t.m.check_below(any(nf)), Ok(vec![]));
    assert_eq!(c.records.len(), 3 + 1 + 1);
    assert_eq!(*c.records.last().unwrap(), Record::made_from(any(t.f[0]), c.root));

    let cs = t.m.shallow_copy(any(t.shell)).unwrap();
    let fs: Vec<FaceId> = t.m.below(cs.root).unwrap();
    assert_eq!(fs, t.f);

    let cv = t.m.shallow_copy(any(t.v[0])).unwrap();
    assert_eq!(t.m.vertex(VertexId::from_any(cv.root).unwrap()).unwrap().point(), p(0.0, 0.0, 0.0));
}

#[test]
fn deep_copy_preserves_internal_sharing() {
    let mut t = tet();
    let c = t.m.deep_copy(any(t.solid)).unwrap();
    let orig: HashSet<AnyId> = t.m.all_below(any(t.solid)).unwrap().into_iter().collect();
    let copy = t.m.all_below(c.root).unwrap();
    assert_eq!(copy.len(), orig.len());
    assert!(copy.iter().all(|id| !orig.contains(id)));
    assert_eq!(t.m.ids_below(c.root, Kind::Edge).unwrap().len(), 6);
    assert_eq!(c.records.len(), orig.len());
    assert_eq!(*c.records.last().unwrap(), Record::made_from(any(t.solid), c.root));
    assert_eq!(t.m.check(), vec![]);
}

// ---- transforms ----------------------------------------------------------------------

#[test]
fn transform_in_place_moves_geometry_and_drops_meshes() {
    let mut t = tet();
    let tr = crate::topo::geometry::shift(1.0, 0.0, 0.0);
    t.m.set_face_mesh(t.f[0], Some(TriangleMesh::default())).unwrap();
    t.m.transform_in_place(any(t.f[0]), &tr).unwrap();
    assert_eq!(t.m.vertex(t.v[0]).unwrap().point(), p(1.0, 0.0, 0.0));
    assert_eq!(t.m.vertex(t.v[3]).unwrap().point(), p(0.0, 0.0, 1.0), "v3 is not on f0");
    assert_eq!(t.m.edge(t.e[0]).unwrap().curve(), Some(&curve(0).transformed(&tr)));
    assert_eq!(t.m.face(t.f[0]).unwrap().surface(), &surface(0).transformed(&tr));
    assert!(t.m.face(t.f[0]).unwrap().mesh().is_none());

    let scale = Transform::from_rows([[2.0, 0.0, 0.0, 0.0], [0.0, 2.0, 0.0, 0.0], [0.0, 0.0, 2.0, 0.0]]).unwrap();
    assert_eq!(t.m.transform_in_place(any(t.solid), &scale), Err(Error::NotRigid));
}

#[test]
fn transforming_a_solid_or_shell_changes_child_placements_only() {
    let mut t = tet();
    let tr = crate::topo::geometry::shift(1.0, 0.0, 0.0);
    t.m.transform_in_place(any(t.solid), &tr).unwrap();
    assert_eq!(t.m.solid(t.solid).unwrap().shells()[0].placement, Some(tr));
    assert_eq!(t.m.vertex(t.v[0]).unwrap().point(), p(0.0, 0.0, 0.0));
    let vs = t.m.refs_below(&Ref::to(t.solid), Kind::Vertex).unwrap();
    assert_eq!(vs[0].placement, Some(tr));

    t.m.transform_in_place(any(t.shell), &tr).unwrap();
    assert_eq!(t.m.shell(t.shell).unwrap().faces()[2].placement, Some(tr));
    let vs = t.m.refs_below(&Ref::to(t.solid), Kind::Vertex).unwrap();
    // v0 is now reached through two placements: the face's in the shell, then the shell's in the solid.
    assert_eq!(vs[0].placement, Some(crate::topo::geometry::shift(1.0, 0.0, 0.0).then(&tr)));
}

#[test]
fn transforming_a_compound_changes_placements_only() {
    let mut t = tet();
    let a = crate::topo::geometry::shift(0.0, 5.0, 0.0);
    let tr = crate::topo::geometry::shift(1.0, 0.0, 0.0);
    let c = t.m.add_compound(&[Ref::to(t.solid), Ref::to(t.solid).placed(&a)]).unwrap();
    t.m.transform_in_place(any(c), &tr).unwrap();
    let ms = t.m.compound(c).unwrap().members().to_vec();
    assert_eq!(ms[0].placement, Some(tr));
    assert_eq!(ms[1].placement, Some(a.then(&tr)));
    assert_eq!(t.m.vertex(t.v[0]).unwrap().point(), p(0.0, 0.0, 0.0));
}

#[test]
fn transform_copy_leaves_original() {
    let mut t = tet();
    let tr = crate::topo::geometry::shift(0.0, 0.0, 3.0);
    let c = t.m.transform_copy(any(t.solid), &tr).unwrap();
    assert_eq!(t.m.vertex(t.v[0]).unwrap().point(), p(0.0, 0.0, 0.0));
    assert_eq!(t.m.solid(t.solid).unwrap().shells()[0].placement, None);
    // The copy is moved by placement; baking turns that into geometry.
    let baked = t.m.bake_placements(&Ref::to(c.root)).unwrap();
    let vs: Vec<VertexId> = t.m.below(baked.root).unwrap();
    assert_eq!(t.m.vertex(vs[0]).unwrap().point(), p(0.0, 0.0, 3.0));
    let face_copy = t.m.face(t.m.below::<FaceId>(baked.root).unwrap()[0]).unwrap();
    assert_eq!(face_copy.surface(), &surface(0).transformed(&tr));
}

// ---- placements inside shapes ----------------------------------------------------------

#[test]
fn faces_and_shells_can_be_placed_inside_shapes() {
    let mut t = tet();
    let a = crate::topo::geometry::shift(0.0, 0.0, 7.0);
    // A shell using f0 twice: once as is, once moved up by `a` and reversed.
    let s = t.m.add_shell(&[Child::forward(t.f[0]), Child::forward(t.f[0]).placed(&a).flipped()]).unwrap();
    let faces = t.m.refs_below(&Ref::to(s), Kind::Face).unwrap();
    assert_eq!(faces.len(), 2);
    assert_eq!(faces[1].placement, Some(a));
    assert!(faces[1].reversed);
    assert_eq!(t.m.ids_below(any(s), Kind::Face).unwrap(), vec![any(t.f[0])]);
    assert_eq!(t.m.children(any(s)).unwrap()[1], Ref::to(t.f[0]).placed(&a).flipped());

    // A solid placing its shell.
    let so = t.m.add_solid(&[Child::forward(s).placed(&a)]).unwrap();
    let vs = t.m.refs_below(&Ref::to(so), Kind::Vertex).unwrap();
    assert_eq!(vs.len(), 6);
    assert_eq!(vs[0].placement, Some(a));
    assert_eq!(vs[3].placement, Some(a.then(&a)));

    // Changing a stored placement.
    t.m.set_child_placement(any(s), 1, None).unwrap();
    assert_eq!(t.m.refs_below(&Ref::to(s), Kind::Face).unwrap().len(), 1);
    t.m.set_child_placement(any(t.shell), 0, Some(a)).unwrap();
    assert_eq!(t.m.shell(t.shell).unwrap().faces()[0].placement, Some(a));
    t.m.set_child_placement(any(t.shell), 0, Some(Transform::IDENTITY)).unwrap();
    assert_eq!(t.m.shell(t.shell).unwrap().faces()[0].placement, None);
    let scale = Transform::from_rows([[2.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]]).unwrap();
    assert_eq!(t.m.set_child_placement(any(t.shell), 0, Some(scale)), Err(Error::NotRigid));
    assert_eq!(t.m.add_shell(&[Child::forward(t.f[0]).placed(&scale)]), Err(Error::NotRigid));
    assert!(matches!(t.m.set_child_placement(any(t.f[0]), 0, None), Err(Error::NotAllowed(_))));

    // Replacement keeps placements.
    let nf = t.m.shallow_copy(any(t.f[0])).unwrap().root;
    t.m.set_child_placement(any(s), 1, Some(a)).unwrap();
    let r = t.m.replace_within(any(s), any(t.f[0]), Some(nf), Mode::CopyOnWrite).unwrap();
    let kids = t.m.children(r.root.unwrap()).unwrap();
    assert_eq!(kids, vec![Ref::to(nf), Ref::to(nf).placed(&a).flipped()]);

    // A non-rigid placement smuggled in is reported by the check.
    t.m.shell_mut(s).unwrap().faces[0].placement = Some(scale);
    assert!(t.m.check().contains(&Defect::NotRigid { parent: any(s), position: 0 }));

    // The rigidity test uses RIGID_TOLERANCE.
    let near = |d: f64| Transform::from_rows([[1.0 + d, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]]).unwrap();
    assert!(is_rigid(&near(RIGID_TOLERANCE / 10.0)));
    assert!(!is_rigid(&near(RIGID_TOLERANCE * 10.0)));
}

#[test]
fn baking_an_assembly_gives_one_part_per_placement() {
    let mut t = tet();
    let a = crate::topo::geometry::shift(10.0, 0.0, 0.0);
    let c = t.m.add_compound(&[Ref::to(t.solid), Ref::to(t.solid).placed(&a)]).unwrap();
    let baked = t.m.bake_placements(&Ref::to(c)).unwrap();
    let root = baked.root;
    // Unplaced faces are reused; placed ones are new.
    let faces: Vec<FaceId> = t.m.below(root).unwrap();
    assert_eq!(faces.len(), 8);
    assert_eq!(&faces[..4], &t.f[..]);
    let verts: Vec<VertexId> = t.m.below(root).unwrap();
    assert_eq!(verts.len(), 8);
    assert_eq!(t.m.vertex(verts[4]).unwrap().point(), p(10.0, 0.0, 0.0));
    // Same world geometry, no placements left.
    assert!(t.m.refs_below(&Ref::to(root), Kind::Vertex).unwrap().iter().all(|r| r.placement.is_none()));
    assert_eq!(t.m.ids_below(root, Kind::Edge).unwrap().len(), 12);
    assert_eq!(t.m.check_below(root), Ok(vec![]));
    assert!(baked.records.contains(&Record::made_from(any(c), root)));
    // Original untouched.
    assert_eq!(t.m.compound(c).unwrap().members()[1].placement, Some(a));
}

// ---- ids from another model ----------------------------------------------------------

#[test]
fn ids_from_another_model_are_detected() {
    let a = tet();
    let mut b = tet();
    assert_eq!(a.v[0].index(), b.v[0].index());
    assert!(matches!(b.m.vertex(a.v[0]), Err(Error::ForeignId(_))));
    assert!(!b.m.is_live(a.v[0]));
    assert_eq!(b.m.kind_of(any(a.solid)), Err(Error::ForeignId(any(a.solid))));
    assert_eq!(b.m.add_shell(&[Child::forward(a.f[0])]), Err(Error::ForeignId(any(a.f[0]))));
    assert_eq!(b.m.insert_child(any(b.shell), 0, Ref::to(a.f[0])), Err(Error::ForeignId(any(a.f[0]))));
    assert!(matches!(b.m.ids_below(any(a.solid), Kind::Face), Err(Error::ForeignId(_))));
    assert_eq!(a.v[0].model(), a.m.serial());
    let r = b.m.reclaim(&[any(a.solid)]);
    assert_eq!(r.total(), 32, "foreign ids in `keep` keep nothing");
}

// ---- duplicating a model ---------------------------------------------------------------

#[test]
fn duplicate_gives_an_independent_model_with_its_own_serial() {
    let mut t = tet();
    let c = t.m.add_compound(&[Ref::to(t.solid).placed(&crate::topo::geometry::shift(1.0, 0.0, 0.0))]).unwrap();
    let (mut d, ids) = t.m.duplicate_with(&[any(t.solid), any(c)]).unwrap();
    assert_ne!(d.serial(), t.m.serial());
    assert_eq!(ids[0].model(), d.serial());
    assert_eq!((ids[0].index(), ids[0].generation()), (any(t.solid).index(), any(t.solid).generation()));

    // Same structure, same order, consistent, and every stored id rewritten.
    let slots = |ids: Vec<AnyId>| ids.into_iter().map(|i| (i.kind(), i.index(), i.generation())).collect::<Vec<_>>();
    assert_eq!(slots(d.all_below(ids[1]).unwrap()), slots(t.m.all_below(any(c)).unwrap()));
    assert!(d.all_below(ids[1]).unwrap().iter().all(|i| i.model() == d.serial()));
    assert_eq!(d.check(), vec![]);
    assert_eq!(d.compound(CompoundId::from_any(ids[1]).unwrap()).unwrap().members()[0].placement,
        Some(crate::topo::geometry::shift(1.0, 0.0, 0.0)));

    // Ids do not cross over, in either direction.
    assert!(matches!(d.vertex(t.v[0]), Err(Error::ForeignId(_))));
    let fresh = d.add_vertex(p(3.0, 3.0, 3.0), TOL).unwrap();
    assert!(matches!(t.m.vertex(fresh), Err(Error::ForeignId(_))));
    let later = t.m.add_vertex(p(4.0, 4.0, 4.0), TOL).unwrap();
    assert!(matches!(d.vertex(later), Err(Error::ForeignId(_))));

    // Independent: changing the copy leaves the original alone.
    let dv: Vec<VertexId> = d.below(ids[0]).unwrap();
    d.set_vertex_point(dv[0], p(-1.0, 0.0, 0.0)).unwrap();
    assert_eq!(t.m.vertex(t.v[0]).unwrap().point(), p(0.0, 0.0, 0.0));

    // A plain duplicate; stale ids are refused by duplicate_with.
    let d2 = t.m.duplicate();
    assert_eq!(d2.count(Kind::Vertex), t.m.count(Kind::Vertex));
    t.m.reclaim(&[any(t.solid)]);
    assert!(matches!(t.m.duplicate_with(&[later.into()]), Err(Error::Stale(_))));
    assert!(matches!(t.m.duplicate_with(&[any(t.solid), fresh.into()]), Err(Error::ForeignId(_))));
}

// ---- reversing loops and faces --------------------------------------------------------

#[test]
fn reversing_loops_and_faces_keeps_them_closed() {
    let mut t = tet();
    let lp = first_loop(&t.m, t.f[0]);
    let before = t.m.loop_(lp).unwrap().uses().to_vec();
    let c2 = t.m.edge_use(before[0]).unwrap().curve2().cloned();
    t.m.reverse_loop(lp).unwrap();
    let after = t.m.loop_(lp).unwrap().uses().to_vec();
    let mut rev = before.clone();
    rev.reverse();
    assert_eq!(after, rev);
    assert!(t.m.edge_use(before[0]).unwrap().reversed());
    assert_eq!(t.m.edge_use(before[0]).unwrap().curve2().cloned(), c2, "2D curves follow the edge");
    assert_eq!(t.m.check_below(any(t.f[0])), Ok(vec![]));
    // Ends now run v0 → v2 → v1 → v0.
    assert_eq!(t.m.edge_use_ends(after[0]), Ok((t.v[0], t.v[2])));

    t.m.set_face_mesh(t.f[1], Some(TriangleMesh::default())).unwrap();
    t.m.reverse_face(t.f[1]).unwrap();
    assert!(t.m.face(t.f[1]).unwrap().flipped());
    assert!(t.m.face(t.f[1]).unwrap().mesh().is_none());
    assert_eq!(t.m.check(), vec![]);
    t.m.reverse_face(t.f[1]).unwrap();
    assert!(!t.m.face(t.f[1]).unwrap().flipped());
}

// ---- history -------------------------------------------------------------------------

#[test]
fn history_follows_results_back_across_steps() {
    let mut t = tet();
    let mut h = History::new();
    let copy = t.m.deep_copy(any(t.solid)).unwrap();
    h.push_step("copy", copy.records.clone());
    let v0_copy = copy.records.iter().find(|r| r.input == any(t.v[0])).unwrap().output.unwrap();

    let nv = t.m.add_vertex(p(0.0, 0.0, 0.0), TOL).unwrap();
    let rw = t.m.replace_within(copy.root, v0_copy, Some(any(nv)), Mode::CopyOnWrite).unwrap();
    h.push_step("merge", rw.records.clone());
    let fin = rw.root.unwrap();

    let origins = h.origins(fin);
    assert_eq!(origins, vec![copy.root, any(t.solid)]);
    assert_eq!(h.first_origins(fin), vec![any(t.solid)]);
    // nv replaced the copy of v0, which was made from v0.
    assert_eq!(h.first_origins(any(nv)), vec![any(t.v[0])]);
    // An entity with no recorded origin is its own first origin.
    assert_eq!(h.first_origins(any(t.f[0])), vec![any(t.f[0])]);
    assert!(h.results(any(t.v[0])).contains(&any(nv)));
    assert_eq!(h.sources(fin), vec![(1, Record::changed_into(copy.root, fin))]);
    assert_eq!(h.steps().len(), 2);
    assert_eq!(h.steps()[1].label, "merge");

    let del = t.m.replace_within(any(t.solid), any(t.f[2]), None, Mode::InPlace).unwrap();
    h.push_step("remove", del.records);
    assert!(h.was_deleted(any(t.f[2])));
    assert!(!h.was_deleted(any(t.f[1])));
}

// ---- caches --------------------------------------------------------------------------

#[test]
fn cache_is_invalidated_by_changes_below_only() {
    let mut t = tet();
    let mut cache: DerivedCache<u32> = DerivedCache::new();
    cache.insert(&t.m, any(t.solid), 7).unwrap();
    cache.insert(&t.m, any(t.f[2]), 2).unwrap(); // f2 = (1, 3, 2): no v0
    assert_eq!(cache.get(&t.m, any(t.solid)), Some(&7));

    // A change elsewhere does not invalidate.
    t.m.add_vertex(p(9.0, 9.0, 9.0), TOL).unwrap();
    assert_eq!(cache.get(&t.m, any(t.solid)), Some(&7));

    // A change deep below does.
    t.m.set_vertex_point(t.v[0], p(0.0, 0.0, -1.0)).unwrap();
    assert_eq!(cache.get(&t.m, any(t.solid)), None);
    assert_eq!(cache.get(&t.m, any(t.f[2])), Some(&2));

    // Structural change: removing a child invalidates the parent.
    cache.insert(&t.m, any(t.shell), 5).unwrap();
    let f = t.m.remove_child(any(t.shell), 0).unwrap();
    assert_eq!(cache.get(&t.m, any(t.shell)), None);
    t.m.insert_child(any(t.shell), 0, f).unwrap();

    let mut calls = 0;
    let v = *cache.get_or_compute(&t.m, any(t.solid), |_| { calls += 1; 8 }).unwrap();
    assert_eq!((v, calls), (8, 1));
    let v = *cache.get_or_compute(&t.m, any(t.solid), |_| { calls += 1; 9 }).unwrap();
    assert_eq!((v, calls), (8, 1));

    // Reclaimed entities never hit.
    let free = t.m.add_vertex(p(1.0, 1.0, 1.0), TOL).unwrap();
    cache.insert(&t.m, any(free), 1).unwrap();
    t.m.reclaim(&[any(t.solid)]);
    assert_eq!(cache.get(&t.m, any(free)), None);
    cache.purge(&t.m);
    assert_eq!(cache.len(), 2); // solid and f2 remain valid
}

// ---- consistency check ---------------------------------------------------------------

#[test]
fn check_reports_defects_without_panicking() {
    let mut t = tet();
    let lp = first_loop(&t.m, t.f[0]);
    let u = t.m.loop_(lp).unwrap().uses()[0];
    t.m.set_edge_use_curve2(u, None).unwrap();
    assert!(t.m.check().contains(&Defect::MissingCurve2(u)));

    // A second outer loop that reuses the same edges in the same directions.
    let dup = t.m.shallow_copy(any(lp)).unwrap();
    t.m.insert_child(any(t.f[0]), 1, Ref::to(dup.root)).unwrap();
    let d = t.m.check();
    assert!(d.contains(&Defect::SeveralOuterLoops(t.f[0])));
    assert!(d.contains(&Defect::EdgeOverused { face: t.f[0], edge: t.e[0] }));

    // Corrupt the model behind its back: release an edge still in use.
    t.m.edges.remove(t.e[5].index());
    let d = t.m.check();
    assert!(d.iter().any(|x| matches!(x, Defect::Missing { to, .. } if *to == any(t.e[5]))), "{:?}", d);
    assert!(matches!(t.m.ids_below(any(t.solid), Kind::Vertex), Err(Error::Stale(_))));
    assert!(!t.m.check_below(any(t.solid)).unwrap().is_empty());

    // Owner links that disagree.
    let lp1 = first_loop(&t.m, t.f[1]);
    let u1 = t.m.loop_(lp1).unwrap().uses()[0];
    t.m.edge_use_mut(u1).unwrap().owner = Some(any(lp));
    let d = t.m.check();
    assert!(d.contains(&Defect::OwnerMismatch { child: any(u1), listed_in: any(lp1), recorded: Some(any(lp)) }));
    assert!(d.contains(&Defect::NotListedByOwner { child: any(u1), owner: any(lp) }));

    // A compound cycle made behind the model's back.
    let c2 = t.m.add_compound(&[]).unwrap();
    let c1 = t.m.add_compound(&[Ref::to(c2)]).unwrap();
    t.m.compound_mut(c2).unwrap().members.push(Ref::to(c1));
    let d = t.m.check();
    assert!(d.iter().any(|x| matches!(x, Defect::CompoundCycle(_))));
    assert!(t.m.check_below(any(c1)).is_ok());

    // An empty loop.
    let empty = t.m.add_loop(&[], LoopRole::Inner).unwrap();
    assert!(t.m.check().contains(&Defect::EmptyLoop(empty)));
}

// ---- threads -------------------------------------------------------------------------

#[test]
fn model_is_shared_between_reader_threads() {
    fn assert_sync<T: Send + Sync>() {}
    assert_sync::<Model>();
    assert_sync::<DerivedCache<u64>>();
    assert_sync::<History>();

    let t = tet();
    let mut cache: DerivedCache<usize> = DerivedCache::new();
    cache.insert(&t.m, any(t.solid), 4).unwrap();
    std::thread::scope(|s| {
        for _ in 0..4 {
            s.spawn(|| {
                assert_eq!(t.m.ids_below(any(t.solid), Kind::Face).unwrap().len(), 4);
                assert_eq!(cache.get(&t.m, any(t.solid)), Some(&4));
            });
        }
    });
}

// ---- round 5: wires ------------------------------------------------------------------

#[test]
fn wires_stand_alone_and_convert_to_and_from_loops() {
    let mut t = tet();
    let lp = first_loop(&t.m, t.f[0]);
    let w = t.m.wire_from_loop(lp).unwrap();
    let edges = t.m.wire(w).unwrap().edges().to_vec();
    assert_eq!(edges, vec![Directed::forward(t.e[0]), Directed::forward(t.e[3]), Directed::backward(t.e[1])]);
    assert_eq!(edges, t.m.loop_edges(lp).unwrap());
    assert!(t.m.wire_is_closed(w).unwrap());
    assert_eq!(t.m.children(any(w)).unwrap(), vec![Ref::to(t.e[0]), Ref::to(t.e[3]), Ref::oriented(t.e[1], true)]);
    assert_eq!(t.m.ids_below(any(w), Kind::Vertex).unwrap(), vec![any(t.v[0]), any(t.v[1]), any(t.v[2])]);

    // A face built from the wire: same edges, order and directions, new edge uses.
    let l2 = t.m.loop_from_wire(w, vec![Some(curve2(1)), Some(curve2(2)), Some(curve2(3))], LoopRole::Outer).unwrap();
    assert_eq!(t.m.loop_edges(l2).unwrap(), edges);
    let f2 = t.m.add_face(surface(7), TOL, false, &[l2]).unwrap();
    let e_f2: Vec<EdgeId> = t.m.below(f2).unwrap();
    let e_f0: Vec<EdgeId> = t.m.below(t.f[0]).unwrap();
    assert_eq!(e_f2, e_f0, "the edges are shared");
    assert_eq!(t.m.check_below(any(f2)), Ok(vec![]));
    assert!(matches!(t.m.loop_from_wire(w, vec![], LoopRole::Outer), Err(Error::InvalidValue(_))));

    // An open wire, member of a compound, listed like other entities.
    let open = t.m.add_wire(&[Directed::forward(t.e[0]), Directed::forward(t.e[4])]).unwrap();
    assert!(!t.m.wire_is_closed(open).unwrap());
    assert_eq!(t.m.check_below(any(open)), Ok(vec![]));
    let c = t.m.add_compound(&[Ref::to(open), Ref::to(t.solid)]).unwrap();
    assert_eq!(t.m.ids_below(any(c), Kind::Wire).unwrap(), vec![any(open)]);
    assert_eq!(t.m.count(Kind::Wire), 2);

    // Edits; gaps are reported by the check.
    t.m.insert_child(any(open), 2, Ref::to(t.e[0])).unwrap();
    assert!(t.m.check().contains(&Defect::WireGap { wire: open, position: 1 }));
    t.m.remove_child(any(open), 2).unwrap();
    t.m.reverse_wire(open).unwrap();
    assert_eq!(t.m.wire(open).unwrap().edges(), &[Directed::backward(t.e[4]), Directed::backward(t.e[0])]);
    assert_eq!(t.m.check(), vec![]);
    let moved = Ref::to(t.e[0]).placed(&crate::topo::geometry::shift(1.0, 0.0, 0.0));
    assert!(matches!(t.m.insert_child(any(open), 0, moved), Err(Error::NotAllowed(_))));
    t.m.set_child_reversed(any(open), 0, false).unwrap();
    assert!(!t.m.wire(open).unwrap().edges()[0].reversed);
    let empty = t.m.add_wire(&[]).unwrap();
    assert!(t.m.check().contains(&Defect::EmptyWire(empty)));

    // Copies keep sharing between the wire and the solid.
    let d = t.m.deep_copy(any(c)).unwrap();
    assert_eq!(t.m.ids_below(d.root, Kind::Wire).unwrap().len(), 1);
    assert_eq!(t.m.ids_below(d.root, Kind::Edge).unwrap().len(), 6);
}

// ---- round 5: embedded parts ----------------------------------------------------------

#[test]
fn embedded_parts_of_faces_and_solids_are_listed_and_distinguished() {
    let mut t = tet();
    let a = t.m.add_vertex(p(0.2, 0.2, 0.0), TOL).unwrap();
    let b = t.m.add_vertex(p(0.4, 0.2, 0.0), TOL).unwrap();
    let inner = t.m.add_edge(a, b, Some(curve(40)), (0.0, 1.0), TOL).unwrap();
    let u = t.m.add_edge_use(inner, false, Some(curve2(41))).unwrap();
    let pt = t.m.add_vertex(p(0.1, 0.3, 0.0), TOL).unwrap();
    t.m.set_face_mesh(t.f[0], Some(TriangleMesh::default())).unwrap();
    t.m.insert_child(any(t.f[0]), 1, Ref::to(u).as_embedded()).unwrap();
    t.m.insert_child(any(t.f[0]), 2, Ref::to(pt).as_embedded()).unwrap();
    assert!(t.m.face(t.f[0]).unwrap().mesh().is_none(), "the mesh no longer fits the face");
    assert_eq!(t.m.edge_use(u).unwrap().owner(), Some(any(t.f[0])));
    assert!(t.m.edge_use(u).unwrap().is_embedded());
    assert_eq!(t.m.edge_use_face(u), Ok(Some(t.f[0])));
    assert_eq!(t.m.face(t.f[0]).unwrap().embedded_uses(), &[u]);
    assert_eq!(t.m.face(t.f[0]).unwrap().embedded_vertices(), &[pt]);
    let kids = t.m.children(any(t.f[0])).unwrap();
    assert_eq!(kids.len(), 3);
    assert!(!kids[0].embedded && kids[1].embedded && kids[2].embedded);
    assert_eq!(t.m.check(), vec![]);

    // Listings include them; boundary listings leave them out; occurrences say which.
    let verts = t.m.ids_below(any(t.f[0]), Kind::Vertex).unwrap();
    assert_eq!(verts, vec![any(t.v[0]), any(t.v[1]), any(t.v[2]), any(a), any(b), any(pt)]);
    assert_eq!(t.m.boundary_ids_below(any(t.f[0]), Kind::Vertex).unwrap().len(), 3);
    let occ = t.m.refs_below(&Ref::to(t.solid), Kind::Edge).unwrap();
    let emb: Vec<AnyId> = occ.iter().filter(|r| r.embedded).map(|r| r.id).collect();
    assert_eq!(emb, vec![any(inner)]);
    assert_eq!(occ.len(), 7);

    // Refusals.
    assert!(matches!(t.m.insert_child(any(t.f[0]), 3, Ref::to(pt)), Err(Error::NotAllowed(_))));
    assert_eq!(t.m.insert_child(any(t.f[0]), 3, Ref::to(pt).as_embedded()), Err(Error::Duplicate(any(pt))));
    assert!(matches!(t.m.insert_child(any(t.f[0]), 0, Ref::to(a).as_embedded()), Err(Error::NotAllowed(_))));

    // A solid with a face, an edge and a vertex inside its volume.
    let mid = t.m.add_vertex(p(0.1, 0.1, 0.1), TOL).unwrap();
    let sheet = t.m.add_face(surface(42), TOL, false, &[]).unwrap();
    t.m.insert_child(any(t.solid), 1, Ref::to(sheet).as_embedded()).unwrap();
    t.m.insert_child(any(t.solid), 2, Ref::to(inner).as_embedded()).unwrap();
    let up = crate::topo::geometry::shift(0.0, 0.0, 0.1);
    t.m.insert_child(any(t.solid), 3, Ref::to(mid).as_embedded().placed(&up)).unwrap();
    assert!(matches!(t.m.insert_child(any(t.solid), 0, Ref::to(sheet).as_embedded()), Err(Error::NotAllowed(_))));
    assert_eq!(
        t.m.insert_child(any(t.solid), 1, Ref::to(sheet)),
        Err(Error::WrongKind { expected: Kind::Shell, found: Kind::Face })
    );
    assert!(matches!(t.m.insert_child(any(t.solid), 1, Ref::to(t.shell).as_embedded()), Err(Error::NotAllowed(_))));
    assert_eq!(t.m.solid(t.solid).unwrap().embedded().len(), 3);
    assert_eq!(t.m.child_count(any(t.solid)), Ok(4));
    let faces = t.m.refs_below(&Ref::to(t.solid), Kind::Face).unwrap();
    assert_eq!(faces.len(), 5);
    assert!(faces[4].embedded && faces.iter().take(4).all(|r| !r.embedded));
    let boundary: Vec<AnyId> = t.f.iter().map(|&f| any(f)).collect();
    assert_eq!(t.m.boundary_ids_below(any(t.solid), Kind::Face).unwrap(), boundary);
    let vs = t.m.refs_below(&Ref::to(t.solid), Kind::Vertex).unwrap();
    assert_eq!(vs.last().map(|r| (r.id, r.placement, r.embedded)), Some((any(mid), Some(up), true)));
    assert_eq!(t.m.check(), vec![]);

    // Copies keep them; a deep copy reproduces the sharing of `inner`.
    let c = t.m.deep_copy(any(t.solid)).unwrap();
    assert_eq!(t.m.ids_below(c.root, Kind::Edge).unwrap().len(), 7);
    let cs = SolidId::from_any(c.root).unwrap();
    assert_eq!(t.m.solid(cs).unwrap().embedded().len(), 3);
    assert_eq!(t.m.check(), vec![]);

    // Removal gives the part back, still marked embedded.
    let r = t.m.remove_child(any(t.f[0]), 1).unwrap();
    assert!(r.embedded);
    assert_eq!(t.m.edge_use(u).unwrap().owner(), None);
    t.m.insert_child(any(t.f[0]), 1, r).unwrap();

    // Reclamation keeps the embedded parts of kept shapes.
    t.m.reclaim(&[any(t.solid)]);
    assert!(t.m.is_live(pt) && t.m.is_live(mid) && t.m.is_live(sheet) && t.m.is_live(u));
    assert_eq!(t.m.check(), vec![]);

    // A forbidden embedded part smuggled in is reported.
    t.m.solid_mut(t.solid).unwrap().embedded.push(Ref::to(t.shell));
    assert!(t.m.check().contains(&Defect::ForbiddenEmbedded { solid: t.solid, position: 4 }));
}

// ---- round 5: solid groups ------------------------------------------------------------

#[test]
fn solid_groups_hold_solids_sharing_faces() {
    let mut t = tet();
    let s2 = t.m.add_shell(&[Child::backward(t.f[0])]).unwrap();
    let solid2 = t.m.add_solid(&[Child::forward(s2)]).unwrap();
    let g = t.m.add_solid_group(&[Child::forward(t.solid), Child::forward(solid2)]).unwrap();
    assert_eq!(t.m.kind_of(any(g)), Ok(Kind::SolidGroup));
    assert_eq!(t.m.ids_below(any(g), Kind::Face).unwrap().len(), 4);
    assert_eq!(t.m.ancestors(any(g), any(t.f[0]), Kind::Solid).unwrap(), vec![any(t.solid), any(solid2)]);

    // Distinct from a compound, and may be a compound member.
    let c = t.m.add_compound(&[Ref::to(g)]).unwrap();
    assert_eq!(t.m.ids_below(any(c), Kind::SolidGroup).unwrap(), vec![any(g)]);
    assert_eq!(t.m.ids_below(any(c), Kind::Compound).unwrap(), vec![any(c)]);
    assert_eq!(
        t.m.insert_child(any(g), 0, Ref::to(t.shell)),
        Err(Error::WrongKind { expected: Kind::Solid, found: Kind::Shell })
    );

    // Placements and transforms as for other containers.
    let tr = crate::topo::geometry::shift(1.0, 0.0, 0.0);
    t.m.transform_in_place(any(g), &tr).unwrap();
    assert_eq!(t.m.solid_group(g).unwrap().solids()[1].placement, Some(tr));
    let baked = t.m.bake_placements(&Ref::to(g)).unwrap();
    let bf: Vec<FaceId> = t.m.below(baked.root).unwrap();
    assert_eq!(bf.len(), 4, "the shared face stays shared after baking");
    assert_eq!(t.m.check(), vec![]);
    let r = t.m.replace_within(any(g), any(solid2), None, Mode::CopyOnWrite).unwrap();
    assert_eq!(t.m.child_count(r.root.unwrap()), Ok(1));
    assert_eq!(t.m.child_count(any(g)), Ok(2));

    // The check reports a solid that shares no face with another solid of its group
    // (Q13); building such a group is not refused.
    let lone_face = t.m.add_face(surface(30), TOL, false, &[]).unwrap();
    let s3 = t.m.add_shell(&[Child::forward(lone_face)]).unwrap();
    let solid3 = t.m.add_solid(&[Child::forward(s3)]).unwrap();
    t.m.insert_child(any(g), 2, Ref::to(solid3)).unwrap();
    let d = t.m.check_below(any(g)).unwrap();
    assert_eq!(d, vec![Defect::UnsharedSolid { group: g, position: 2 }]);
    // A solid listed twice does not share with itself.
    let twice = t.m.add_solid_group(&[Child::forward(solid3), Child::forward(solid3).placed(&tr)]).unwrap();
    let d = t.m.check_below(any(twice)).unwrap();
    assert_eq!(d.len(), 2);
}

// ---- round 5: attributes --------------------------------------------------------------

#[test]
fn attributes_on_entities_and_references_survive_copies() {
    let mut t = tet();
    let red = Rgba { r: 1.0, g: 0.0, b: 0.0, a: 1.0 };
    let a = Attributes::named("top").with_colour(red).with_value("material", AttrValue::Text("steel".into()));
    t.m.set_attributes(any(t.f[0]), Some(a.clone())).unwrap();
    assert_eq!(t.m.attributes(any(t.f[0])), Ok(Some(&a)));
    assert_eq!(t.m.attributes(any(t.f[1])), Ok(None));

    // Attributes of a stored reference: the second occurrence of the solid.
    let c = t.m.add_compound(&[Ref::to(t.solid), Ref::to(t.solid).placed(&crate::topo::geometry::shift(5.0, 0.0, 0.0))]).unwrap();
    let inst = Attributes::named("copy 2").with_value("id", AttrValue::Int(2));
    t.m.set_ref_attributes(any(c), 1, Some(inst.clone())).unwrap();
    assert_eq!(t.m.ref_attributes(any(c), 1), Ok(Some(&inst)));
    assert_eq!(t.m.ref_attributes(any(c), 0), Ok(None));
    let kids = t.m.children(any(c)).unwrap();
    assert_eq!(t.m.attributes_of_ref(&kids[1]), Some(&inst));
    let solids = t.m.refs_below(&Ref::to(c), Kind::Solid).unwrap();
    assert_eq!(t.m.attributes_of_ref(&solids[1]), Some(&inst));
    assert_eq!(t.m.attributes_of_ref(&Ref::to(t.solid)), None);
    assert!(matches!(t.m.set_ref_attributes(any(t.f[0]), 0, Some(inst.clone())), Err(Error::NotAllowed(_))));
    assert_eq!(t.m.ref_attributes(any(c), 5), Err(Error::IndexOutOfRange { index: 5, len: 2 }));

    // A change of attributes invalidates cached values of the entity.
    let mut cache: DerivedCache<u8> = DerivedCache::new();
    cache.insert(&t.m, any(c), 1).unwrap();
    t.m.set_ref_attributes(any(c), 1, Some(Attributes::named("renamed"))).unwrap();
    assert_eq!(cache.get(&t.m, any(c)), None);

    // Copies keep them, each with its own copy of the reference attributes.
    let d = t.m.deep_copy(any(c)).unwrap();
    let name = |m: &Model, parent: AnyId| m.ref_attributes(parent, 1).unwrap().and_then(|x| x.name.clone());
    assert_eq!(name(&t.m, d.root), Some("renamed".to_string()));
    let f0_copy = d.records.iter().find(|r| r.input == any(t.f[0])).unwrap().output.unwrap();
    assert_eq!(t.m.attributes(f0_copy), Ok(Some(&a)));
    t.m.set_ref_attributes(d.root, 1, None).unwrap();
    assert_eq!(t.m.ref_attributes(d.root, 1), Ok(None));
    assert_eq!(name(&t.m, any(c)), Some("renamed".to_string()), "the original keeps its own");
    let s = t.m.shallow_copy(any(c)).unwrap();
    assert_eq!(name(&t.m, s.root), Some("renamed".to_string()));
    let r = t.m.replace_within(any(c), any(t.f[3]), None, Mode::CopyOnWrite).unwrap();
    assert_eq!(name(&t.m, r.root.unwrap()), Some("renamed".to_string()));
    let baked = t.m.bake_placements(&Ref::to(c)).unwrap();
    assert_eq!(name(&t.m, baked.root), Some("renamed".to_string()));
    let bf: Vec<FaceId> = t.m.below(baked.root).unwrap();
    assert_eq!(t.m.attributes(any(bf[4])), Ok(Some(&a)), "the moved copy of f0 keeps its attributes");

    // Removing a reference drops its attributes; reclamation drops unused ones.
    let before = t.m.ref_attrs.len();
    t.m.remove_child(any(c), 1).unwrap();
    assert_eq!(t.m.ref_attrs.len(), before - 1);
    let scrap = t.m.add_vertex(p(9.0, 9.0, 9.0), TOL).unwrap();
    t.m.set_attributes(any(scrap), Some(Attributes::named("scrap"))).unwrap();
    t.m.set_attributes(any(scrap), None).unwrap();
    assert_eq!(t.m.attributes(any(scrap)), Ok(None));
    t.m.set_attributes(any(scrap), Some(Attributes::named("scrap"))).unwrap();
    t.m.reclaim(&[any(c)]);
    assert!(!t.m.attrs.contains_key(&any(scrap)));
    assert_eq!(t.m.ref_attrs.len(), 0);

    // A duplicated model keeps them.
    let (d2, ids) = t.m.duplicate_with(&[any(t.f[0])]).unwrap();
    assert_eq!(d2.attributes(ids[0]), Ok(Some(&a)));
}

// ---- round 5: copying between models ---------------------------------------------------

#[test]
fn deep_copy_from_another_model_keeps_sharing_and_maps_ids() {
    let mut src = tet();
    src.m.set_attributes(any(src.e[0]), Some(Attributes::named("edge zero"))).unwrap();
    let mesh = TriangleMesh::new(vec![p(0.0, 0.0, 0.0); 3], vec![[0, 1, 2]]);
    src.m.set_face_mesh(src.f[0], Some(mesh)).unwrap();
    let u0 = src.m.loop_(first_loop(&src.m, src.f[0])).unwrap().uses()[0];
    let poly = MeshPath { indices: vec![0, 1], points: vec![Point2 { x: 0.0, y: 0.0 }, Point2 { x: 1.0, y: 0.0 }] };
    src.m.set_edge_use_mesh_path(u0, Some(poly.clone())).unwrap();
    let c = src
        .m
        .add_compound(&[Ref::to(src.solid), Ref::to(src.solid).placed(&crate::topo::geometry::shift(3.0, 0.0, 0.0))])
        .unwrap();
    src.m.set_ref_attributes(any(c), 1, Some(Attributes::named("second"))).unwrap();
    let src_epoch = src.m.epoch();

    let mut dst = Model::new();
    let other = dst.add_vertex(p(7.0, 7.0, 7.0), TOL).unwrap();
    let imp = dst.deep_copy_from(&src.m, any(c)).unwrap();
    assert_eq!(imp.root.model(), dst.serial());
    assert_eq!(dst.ids_below(imp.root, Kind::Edge).unwrap().len(), 6, "internal sharing kept");
    assert_eq!(dst.ids_below(imp.root, Kind::Face).unwrap().len(), 4);
    assert_eq!(imp.pairs.len(), src.m.all_below(any(c)).unwrap().len());
    assert_eq!(imp.pairs.last(), Some(&(any(c), imp.root)));
    let sources: HashSet<AnyId> = imp.pairs.iter().map(|q| q.0).collect();
    assert_eq!(sources.len(), imp.pairs.len());

    // The correspondence, with geometry, attributes and mesh paths.
    let e0 = imp.counterpart(any(src.e[0])).unwrap();
    assert_eq!(dst.edge(EdgeId::from_any(e0).unwrap()).unwrap().curve(), Some(&curve(0)));
    assert_eq!(dst.attributes(e0), Ok(Some(&Attributes::named("edge zero"))));
    assert_eq!(dst.ref_attributes(imp.root, 1), Ok(Some(&Attributes::named("second"))));
    let nu0 = EdgeUseId::from_any(imp.counterpart(any(u0)).unwrap()).unwrap();
    assert_eq!(dst.edge_use(nu0).unwrap().mesh_path(), Some(&poly));

    // Same structure and order, consistent, nothing pointing back to the source.
    let kinds = |m: &Model, r: AnyId| m.all_below(r).unwrap().into_iter().map(|i| i.kind()).collect::<Vec<_>>();
    assert_eq!(kinds(&dst, imp.root), kinds(&src.m, any(c)));
    assert_eq!(dst.check(), vec![]);
    assert!(dst.all_below(imp.root).unwrap().iter().all(|i| i.model() == dst.serial()));
    assert!(dst.is_live(other));
    assert_eq!(src.m.epoch(), src_epoch, "the source is only read");

    // A root that is not in the source creates nothing.
    let before = dst.count(Kind::Vertex);
    assert!(matches!(dst.deep_copy_from(&src.m, any(other)), Err(Error::ForeignId(_))));
    assert_eq!(dst.count(Kind::Vertex), before);
}

// ---- round 5: mesh paths of edge uses --------------------------------------------------

#[test]
fn mesh_paths_on_edge_uses_go_with_the_face_mesh() {
    let mut t = tet();
    let lp = first_loop(&t.m, t.f[0]);
    let uses = t.m.loop_(lp).unwrap().uses().to_vec();
    let poly = MeshPath { indices: vec![0, 1], points: vec![Point2 { x: 0.0, y: 0.0 }, Point2 { x: 1.0, y: 0.0 }] };
    assert!(matches!(t.m.set_edge_use_mesh_path(uses[0], Some(poly.clone())), Err(Error::NotAllowed(_))));
    let mesh = TriangleMesh::new(vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(0.0, 1.0, 0.0)], vec![[0, 1, 2]]);
    t.m.set_face_mesh(t.f[0], Some(mesh.clone())).unwrap();
    t.m.set_edge_use_mesh_path(uses[0], Some(poly.clone())).unwrap();
    assert_eq!(t.m.edge_use(uses[0]).unwrap().mesh_path(), Some(&poly));
    let bad = MeshPath { indices: vec![0, 3], ..poly.clone() };
    assert_eq!(t.m.set_edge_use_mesh_path(uses[1], Some(bad)), Err(Error::IndexOutOfRange { index: 3, len: 3 }));
    let short = MeshPath { indices: vec![0], ..poly.clone() };
    assert!(matches!(t.m.set_edge_use_mesh_path(uses[1], Some(short)), Err(Error::InvalidValue(_))));
    let free = t.m.add_edge_use(t.e[0], false, Some(curve2(9))).unwrap();
    assert!(matches!(t.m.set_edge_use_mesh_path(free, Some(poly.clone())), Err(Error::NotAllowed(_))));
    assert_eq!(t.m.check(), vec![]);

    // A copy of the face keeps the mesh and the mesh paths.
    let c = t.m.shallow_copy(any(t.f[0])).unwrap();
    let cf = FaceId::from_any(c.root).unwrap();
    let cu = t.m.loop_(first_loop(&t.m, cf)).unwrap().uses()[0];
    assert_eq!(t.m.edge_use(cu).unwrap().mesh_path(), Some(&poly));
    // A copy of the loop alone belongs to no face, so it has none.
    let cl = t.m.shallow_copy(any(lp)).unwrap();
    let clu = t.m.loop_(LoopId::from_any(cl.root).unwrap()).unwrap().uses()[0];
    assert!(t.m.edge_use(clu).unwrap().mesh_path().is_none());

    // Dropped with the mesh: on a change of the face's boundary geometry...
    t.m.set_edge_use_curve2(uses[2], Some(curve2(5))).unwrap();
    assert!(t.m.face(t.f[0]).unwrap().mesh().is_none());
    assert!(t.m.edge_use(uses[0]).unwrap().mesh_path().is_none());
    // ...or when the mesh is replaced, or the use leaves the face.
    t.m.set_face_mesh(t.f[0], Some(mesh.clone())).unwrap();
    t.m.set_edge_use_mesh_path(uses[0], Some(poly.clone())).unwrap();
    t.m.set_face_mesh(t.f[0], Some(mesh.clone())).unwrap();
    assert!(t.m.edge_use(uses[0]).unwrap().mesh_path().is_none());
    t.m.set_edge_use_mesh_path(uses[0], Some(poly.clone())).unwrap();
    let gone = t.m.remove_child(any(lp), 0).unwrap();
    assert!(t.m.edge_use(EdgeUseId::from_any(gone.id).unwrap()).unwrap().mesh_path().is_none());
    t.m.insert_child(any(lp), 0, gone).unwrap();
    // The copied face is unaffected by all this.
    assert_eq!(t.m.edge_use(cu).unwrap().mesh_path(), Some(&poly));

    // A mesh path smuggled onto a use of a face without a mesh is reported.
    t.m.set_face_mesh(t.f[0], None).unwrap();
    t.m.edge_use_mut(uses[1]).unwrap().mesh_path = Some(poly);
    assert!(t.m.check().contains(&Defect::MeshPathWithoutMesh(uses[1])));
}

// ---- round 5: 2D-curve ranges ----------------------------------------------------------

#[test]
fn edge_use_curve2_ranges_may_differ_from_the_edge() {
    let mut t = tet();
    let lp = first_loop(&t.m, t.f[0]);
    let u = t.m.loop_(lp).unwrap().uses()[0];
    assert_eq!(t.m.edge_use_curve2_range(u), Ok((0.0, 1.0)));
    assert_eq!(t.m.edge_use_range_matches(u), Ok(true));
    t.m.set_face_mesh(t.f[0], Some(TriangleMesh::default())).unwrap();
    t.m.set_edge_use_curve2_range(u, Some((0.0, 2.0))).unwrap();
    assert_eq!(t.m.edge_use(u).unwrap().curve2_range(), Some((0.0, 2.0)));
    assert_eq!(t.m.edge_use_curve2_range(u), Ok((0.0, 2.0)));
    assert_eq!(t.m.edge_use_range_matches(u), Ok(false));
    assert!(t.m.face(t.f[0]).unwrap().mesh().is_some(), "a re-parameterisation changes no geometry");

    // Stored equal to the edge's range: matches, until the edge's range changes.
    t.m.set_edge_use_curve2_range(u, Some((0.0, 1.0))).unwrap();
    assert_eq!(t.m.edge_use_range_matches(u), Ok(true));
    t.m.set_edge_curve(t.e[0], Some(curve(0)), (0.0, 3.0)).unwrap();
    assert_eq!(t.m.edge_use_range_matches(u), Ok(false));
    assert!(matches!(t.m.set_edge_use_curve2_range(u, Some((1.0, 1.0))), Err(Error::InvalidValue(_))));

    // Copies keep the range; reversal leaves it.
    let c = t.m.shallow_copy(any(t.f[0])).unwrap();
    let cu = t.m.loop_(first_loop(&t.m, FaceId::from_any(c.root).unwrap())).unwrap().uses()[0];
    assert_eq!(t.m.edge_use(cu).unwrap().curve2_range(), Some((0.0, 1.0)));
    t.m.reverse_loop(lp).unwrap();
    assert_eq!(t.m.edge_use(u).unwrap().curve2_range(), Some((0.0, 1.0)));

    // Unset: the edge's range again.
    t.m.set_edge_use_curve2_range(u, None).unwrap();
    assert_eq!(t.m.edge_use_curve2_range(u), Ok((0.0, 3.0)));
    assert_eq!(t.m.edge_use_range_matches(u), Ok(true));
    t.m.edge_use_mut(u).unwrap().curve2_range = Some((2.0, f64::NAN));
    assert!(t.m.check().contains(&Defect::BadRange2(u)));
}
