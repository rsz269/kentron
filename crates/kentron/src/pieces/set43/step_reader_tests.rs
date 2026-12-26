use super::step_reader::{FaceMesh, Plan};
use super::*;
use std::collections::HashSet;

const VERTEX: Shape = Shape(1);
const EDGE: Shape = Shape(2);
const WHOLE_FACE: Shape = Shape(3);
const BOUNDED_FACE: Shape = Shape(4);
const WIRE: Shape = Shape(5);
const SOLID: Shape = Shape(6);

/// A file with one element, whose operation named in `failing` gives an error.
struct OneElement {
    kind: Kind,
    three_d: bool,
    range: Option<(f64, f64)>,
    finite: bool,
    segments: Vec<Shape>,
    joins: bool,
    other: Option<Shape>,
    failing: &'static str,
    edge_range: Option<(f64, f64)>,
}

fn element(kind: Kind) -> OneElement {
    OneElement {
        kind,
        three_d: true,
        range: Some((0.25, 2.0)),
        finite: true,
        segments: vec![Shape(10), Shape(11), Shape(12)],
        joins: true,
        other: Some(SOLID),
        failing: "",
        edge_range: None,
    }
}

impl OneElement {
    fn give<T>(&self, operation: &str, value: T) -> Result<T, String> {
        if self.failing == operation {
            Err(format!("{operation} failed"))
        } else {
            Ok(value)
        }
    }
}

impl SetOps for OneElement {
    fn kind(&self, _: usize) -> Kind {
        self.kind
    }
    fn type_name(&self, _: usize) -> String {
        "SOME_TYPE".to_string()
    }
    fn three_d(&self, _: usize) -> bool {
        self.three_d
    }
    fn curve(&mut self, id: usize) -> Result<Curve, String> {
        self.give("curve", Curve(id))
    }
    fn curve_range(&mut self, _: usize, _: Curve) -> Result<Option<(f64, f64)>, String> {
        self.give("curve_range", self.range)
    }
    fn surface(&mut self, id: usize) -> Result<Surface, String> {
        self.give("surface", Surface(id))
    }
    fn finite(&self, _: Surface) -> bool {
        self.finite
    }
    fn free_edge(&mut self, _: Curve, range: (f64, f64), _: usize) -> Result<Shape, String> {
        self.edge_range = Some(range);
        self.give("free_edge", EDGE)
    }
    fn free_vertex(&mut self, _: usize) -> Result<Shape, String> {
        self.give("free_vertex", VERTEX)
    }
    fn whole_face(&mut self, _: Surface, _: usize) -> Result<Shape, String> {
        self.give("whole_face", WHOLE_FACE)
    }
    fn bounded_face(&mut self, _: usize) -> Result<Shape, String> {
        self.give("bounded_face", BOUNDED_FACE)
    }
    fn segments(&mut self, _: usize) -> Result<Vec<Shape>, String> {
        self.give("segments", self.segments.clone())
    }
    fn wire(&mut self, edges: &[Shape], _: usize) -> Result<Shape, String> {
        assert_eq!(edges, self.segments, "the wire is made from all segments in order");
        if self.joins {
            Ok(WIRE)
        } else {
            Err("gap".to_string())
        }
    }
    fn other(&mut self, _: usize) -> Result<Option<Shape>, String> {
        self.give("other", self.other)
    }
}

const GEOMETRY: [Kind; 5] = [Kind::Point, Kind::Curve, Kind::CompositeCurve, Kind::CurveBoundedSurface, Kind::Surface];

#[test]
fn every_finite_kind_is_shown() {
    let expected = [VERTEX, EDGE, WIRE, BOUNDED_FACE, WHOLE_FACE];
    for (kind, shape) in GEOMETRY.into_iter().zip(expected) {
        assert_eq!(set_element(&mut element(kind), 7), Ok(vec![shape]), "{kind:?}");
    }
    assert_eq!(set_element(&mut element(Kind::Other), 7), Ok(vec![SOLID]));
}

#[test]
fn the_edge_has_the_range_of_the_curve() {
    let mut ops = element(Kind::Curve);
    set_element(&mut ops, 7).unwrap();
    assert_eq!(ops.edge_range, Some((0.25, 2.0)));
}

#[test]
fn two_dimensional_geometry_gives_nothing() {
    for kind in GEOMETRY {
        let mut ops = OneElement { three_d: false, ..element(kind) };
        assert_eq!(set_element(&mut ops, 7), Ok(vec![]), "{kind:?}");
    }
}

#[test]
fn other_things_are_passed_on_whatever_their_dimension_is_said_to_be() {
    let mut ops = OneElement { three_d: false, ..element(Kind::Other) };
    assert_eq!(set_element(&mut ops, 7), Ok(vec![SOLID]));
}

#[test]
fn things_without_end_give_nothing() {
    for range in [None, Some((0.0, f64::INFINITY)), Some((f64::NEG_INFINITY, 0.0))] {
        let mut ops = OneElement { range, ..element(Kind::Curve) };
        assert_eq!(set_element(&mut ops, 7), Ok(vec![]), "{range:?}");
        assert_eq!(ops.edge_range, None);
    }
    let mut ops = OneElement { finite: false, ..element(Kind::Surface) };
    assert_eq!(set_element(&mut ops, 7), Ok(vec![]));
}

#[test]
fn a_bounded_surface_is_shown_even_on_an_endless_one() {
    let mut ops = OneElement { finite: false, ..element(Kind::CurveBoundedSurface) };
    assert_eq!(set_element(&mut ops, 7), Ok(vec![BOUNDED_FACE]));
}

#[test]
fn a_composite_curve_with_gaps_gives_its_segments() {
    let mut ops = OneElement { joins: false, ..element(Kind::CompositeCurve) };
    assert_eq!(set_element(&mut ops, 7), Ok(vec![Shape(10), Shape(11), Shape(12)]));
}

#[test]
fn errors_name_the_instance() {
    let failures = [
        (Kind::Point, "free_vertex"),
        (Kind::Curve, "curve"),
        (Kind::Curve, "curve_range"),
        (Kind::Curve, "free_edge"),
        (Kind::CompositeCurve, "segments"),
        (Kind::CurveBoundedSurface, "bounded_face"),
        (Kind::Surface, "surface"),
        (Kind::Surface, "whole_face"),
        (Kind::Other, "other"),
    ];
    for (kind, failing) in failures {
        let mut ops = OneElement { failing, ..element(kind) };
        assert_eq!(set_element(&mut ops, 4711), Err(format!("#4711 (SOME_TYPE): {failing} failed")));
    }
}

#[test]
fn unusable_elements_are_reported() {
    let unusable = [
        OneElement { range: Some((f64::NAN, 1.0)), ..element(Kind::Curve) },
        OneElement { range: Some((0.0, f64::NAN)), ..element(Kind::Curve) },
        OneElement { segments: vec![], ..element(Kind::CompositeCurve) },
    ];
    for mut ops in unusable {
        assert!(set_element(&mut ops, 4711).unwrap_err().starts_with("#4711 (SOME_TYPE): "));
    }
}

#[test]
fn what_is_no_shape_gives_nothing() {
    let mut ops = OneElement { other: None, ..element(Kind::Other) };
    assert_eq!(set_element(&mut ops, 7), Ok(vec![]));
}

fn items(links: &[Option<usize>]) -> Vec<Item> {
    links.iter().map(|&exact_face| Item { exact_face }).collect()
}

/// Every list of up to four items linked to one of three exact faces or to none, against every set of these faces as the body.
#[test]
fn every_small_plan_keeps_the_promises() {
    for count in 0..=4u32 {
        for code in 0..4usize.pow(count) {
            let links: Vec<Option<usize>> = (0..count).map(|place| (code / 4usize.pow(place) % 4).checked_sub(1)).collect();
            for solid in [true, false] {
                check_plan(Body::None, &[], solid, &links);
                for subset in 0..8usize {
                    let body_faces: Vec<usize> = (0..3).filter(|face| subset >> face & 1 == 1).collect();
                    check_plan(Body::Exact(50), &body_faces, solid, &links);
                }
            }
        }
    }
}

fn check_plan(body: Body, body_faces: &[usize], solid: bool, links: &[Option<usize>]) {
    let result = plan(body, solid, &items(links), &|number| {
        assert_eq!(body, Body::Exact(number));
        body_faces.to_vec()
    });
    let context = format!("{body:?} {body_faces:?} solid {solid} {links:?} -> {result:?}");

    // Each item is accounted for exactly once, and as its link says.
    let mut used: Vec<usize> = [result.new_faces.as_slice(), result.unused_items.as_slice()].concat();
    for mesh in &result.meshes {
        assert!(!mesh.items.is_empty(), "{context}");
        assert!(mesh.items.iter().all(|&item| links[item] == Some(mesh.exact_face)), "{context}");
        used.extend(&mesh.items);
    }
    used.sort();
    assert_eq!(used, (0..links.len()).collect::<Vec<_>>(), "{context}");

    // Items without a face are new faces where there is no exact body, and nothing where there is one.
    let unlinked: Vec<usize> = (0..links.len()).filter(|&item| links[item].is_none()).collect();
    let (expected_new, expected_unused) = if body == Body::None { (unlinked, vec![]) } else { (vec![], unlinked) };
    assert_eq!(result.new_faces, expected_new, "{context}");
    assert_eq!(result.unused_items, expected_unused, "{context}");

    // Each exact face has one mesh and is in the result once: in the body or beside it.
    let meshed: HashSet<usize> = result.meshes.iter().map(|mesh| mesh.exact_face).collect();
    assert_eq!(meshed.len(), result.meshes.len(), "{context}");
    for face in 0..3 {
        let beside = result.added_exact_faces.iter().filter(|&&added| added == face).count();
        let expected = usize::from(meshed.contains(&face) && !body_faces.contains(&face));
        assert_eq!(beside, expected, "{context}");
    }

    // An exact body is used as it is; without one, whatever there is makes one solid or shell.
    let has_faces = !result.added_exact_faces.is_empty() || !result.new_faces.is_empty();
    let (expected_body, expected_gathering) = match body {
        Body::Exact(number) => (Some(number), Gathering::Neither),
        Body::None if !has_faces => (None, Gathering::Neither),
        Body::None => (None, if solid { Gathering::Solid } else { Gathering::Shell }),
    };
    assert_eq!(result.body, expected_body, "{context}");
    assert_eq!(result.gathering, expected_gathering, "{context}");
}

#[test]
fn several_items_make_one_mesh() {
    let result = plan(Body::Exact(9), true, &items(&[Some(5), None, Some(8), Some(5)]), &|_| vec![5, 6]);
    let expected = Plan {
        body: Some(9),
        meshes: vec![FaceMesh { exact_face: 5, items: vec![0, 3] }, FaceMesh { exact_face: 8, items: vec![2] }],
        added_exact_faces: vec![8],
        new_faces: vec![],
        unused_items: vec![1],
        gathering: Gathering::Neither,
    };
    assert_eq!(result, expected);
}

#[test]
fn a_link_of_the_whole_only_gives_the_exact_body_alone() {
    for solid in [true, false] {
        let result = plan(Body::Exact(9), solid, &items(&[None, None, None]), &|_| vec![5, 6]);
        let expected = Plan {
            body: Some(9),
            meshes: vec![],
            added_exact_faces: vec![],
            new_faces: vec![],
            unused_items: vec![0, 1, 2],
            gathering: Gathering::Neither,
        };
        assert_eq!(result, expected);
    }
}

/// All combinations of absent, empty, blank and telling attributes.
#[test]
fn names_say_something_if_any_attribute_does() {
    let says = |text: &str| !text.trim().is_empty();
    for id in ["", " \t", "id"] {
        for name in [None, Some(""), Some("  "), Some("name")] {
            let part = product_name(id, name);
            assert_eq!(part.is_empty(), !says(id) && !name.is_some_and(says));
            for description in [None, Some(""), Some("  "), Some("description")] {
                let occurrence = occurrence_name(id, name, description);
                let any = says(id) || name.is_some_and(says) || description.is_some_and(says);
                assert_eq!(occurrence.is_empty(), !any, "{id:?} {name:?} {description:?}");
            }
        }
    }
}

#[test]
fn names_come_from_the_attribute_meant_for_it() {
    assert_eq!(occurrence_name("17", Some("left wheel"), Some("mounted last")), "left wheel");
    assert_eq!(occurrence_name("17", Some(" "), Some("mounted last")), "17");
    assert_eq!(occurrence_name(" ", None, Some("mounted last")), "mounted last");
    assert_eq!(product_name("P-100", Some("wheel")), "wheel");
    assert_eq!(product_name("P-100", Some("")), "P-100");
    assert_eq!(product_name("P-100", None), "P-100");
}

#[test]
fn blanks_around_a_name_are_not_part_of_it() {
    assert_eq!(product_name("P-100", Some("  front wheel ")), "front wheel");
}
