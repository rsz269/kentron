//! BRepOffsetAPI_MakeOffset_Test.cxx (`BRepOffsetAPI_MakeOffset` is `offset::planar_wire`).

use std::f64::consts::PI;

use kentron::math::Point;
use kentron::topology::{Model, NodeKind, VertexId, WireId};
use kentron::{make, offset, properties, validity};

/// `CollapsedOffsetReportsFailure`: an inward offset wider than a thin triangle leaves
/// nothing. OCCT reports a failure; kentron returns an error or an empty result.
#[test]
fn collapsed_offset_reports_failure() {
    let mut model = Model::new();
    let points = [
        Point::new(13.9390666941141, 7.9420793981839504, 35.856828275703201),
        Point::new(13.9523335293328, 7.9409297860578096, 35.833849443048798),
        Point::new(13.912458477387499, 7.9435331519039503, 35.902915058972503),
    ];
    let tolerances = [1.0e-4, 1.0e-4, 1.0e-3];
    let vertices: Vec<_> = points.iter().map(|&p| make::vertex(&mut model, p)).collect();
    for (&v, &t) in vertices.iter().zip(&tolerances) {
        model.set_vertex_tolerance(VertexId::try_from(v.node).unwrap(), t).unwrap();
    }
    let edges = [
        make::edge(&mut model, vertices[0], vertices[1]).unwrap(),
        make::edge(&mut model, vertices[2], vertices[0]).unwrap(),
        make::edge(&mut model, vertices[2], vertices[1]).unwrap(),
    ];
    let spine = make::wire(&mut model, &edges).unwrap();
    match offset::planar_wire(&mut model, spine, -1.3157, Default::default()) {
        Err(_) => {}
        Ok(result) => assert_eq!(model.explore(result, NodeKind::Edge).count(), 0),
    }
}

#[test]
fn closed_offsets_keep_closed_wires() {
    let side = 10.0;
    for distance in [-1.0, 1.0] {
        let mut model = Model::new();
        let corners = [(0.0, 0.0), (side, 0.0), (side, side), (0.0, side)];
        let vertices: Vec<_> =
            corners.iter().map(|&(x, y)| make::vertex(&mut model, Point::new(x, y, 0.0))).collect();
        let edges: Vec<_> =
            (0..4).map(|i| make::edge(&mut model, vertices[i], vertices[(i + 1) % 4]).unwrap()).collect();
        let square = make::wire(&mut model, &edges).unwrap();
        let result = offset::planar_wire(&mut model, square, distance, Default::default()).unwrap();
        let report = validity::check(&model, result);
        assert!(report.problems.is_empty(), "distance {distance}: {report:?}");
        let wires: Vec<_> = model.unique_subshapes(result, NodeKind::Wire);
        assert_eq!(wires.len(), 1, "distance {distance}");
        for w in wires {
            assert!(model.is_closed_wire(WireId::try_from(w.node).unwrap()), "distance {distance}");
        }
        let length = if distance > 0.0 { 4.0 * side + 2.0 * PI * distance } else { 4.0 * (side + 2.0 * distance) };
        let measured = properties::length(&model, result).mass;
        assert!((measured - length).abs() <= 1e-7, "distance {distance}: {measured} vs {length}");
    }
}
