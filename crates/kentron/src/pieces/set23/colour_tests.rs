use super::Value::{Enumeration, Integer, List, Real, Reference, Unset};
use super::{style_colour, Entities, Value};

/// An entity: its id and its parts, a part being a type name with its attributes.
type Entity = (usize, Vec<(&'static str, Vec<Value>)>);

struct File(Vec<Entity>);

impl Entities for File {
    fn record(&self, id: usize, type_name: &str) -> Option<Vec<Value>> {
        let (_, parts) = self.0.iter().find(|(i, _)| *i == id)?;
        parts.iter().find(|(n, _)| *n == type_name).map(|(_, a)| a.clone())
    }
}

fn one(id: usize, name: &'static str, attributes: Vec<Value>) -> Entity {
    (id, vec![(name, attributes)])
}

fn text(s: &str) -> Value {
    Value::String(s.to_string())
}

fn refs(ids: &[usize]) -> Value {
    List(ids.iter().map(|i| Reference(*i)).collect())
}

fn rgb(id: usize, r: f64, g: f64, b: f64) -> Entity {
    one(id, "COLOUR_RGB", vec![text(""), Real(r), Real(g), Real(b)])
}

/// #1 assignment, #2 usage, #3 side style with the given elements.
fn surface(elements: &[usize], mut others: Vec<Entity>) -> File {
    let mut all = vec![
        one(1, "PRESENTATION_STYLE_ASSIGNMENT", vec![refs(&[2])]),
        one(2, "SURFACE_STYLE_USAGE", vec![Enumeration("BOTH".into()), Reference(3)]),
        one(3, "SURFACE_SIDE_STYLE", vec![text(""), refs(elements)]),
    ];
    all.append(&mut others);
    File(all)
}

/// #10 fill area element with colour #13.
fn fill() -> Vec<Entity> {
    vec![
        one(10, "SURFACE_STYLE_FILL_AREA", vec![Reference(11)]),
        one(11, "FILL_AREA_STYLE", vec![text(""), refs(&[12])]),
        one(12, "FILL_AREA_STYLE_COLOUR", vec![text(""), Reference(13)]),
        rgb(13, 0.1, 0.2, 0.3),
    ]
}

/// #30 boundary element with colour #32.
fn boundary() -> Vec<Entity> {
    vec![
        one(30, "SURFACE_STYLE_BOUNDARY", vec![Reference(31)]),
        one(31, "CURVE_STYLE", vec![text(""), Unset, Unset, Reference(32)]),
        rgb(32, 0.7, 0.8, 0.9),
    ]
}

fn curve(colour: Entity) -> File {
    let id = colour.0;
    File(vec![
        one(1, "PRESENTATION_STYLE_ASSIGNMENT", vec![refs(&[2])]),
        one(2, "CURVE_STYLE", vec![text(""), Unset, Unset, Reference(id)]),
        colour,
    ])
}

fn of(file: &File) -> Option<[f64; 4]> {
    style_colour(file, &[Reference(1)])
}

#[test]
fn fill_colour() {
    let mut others = fill();
    others.extend(boundary());
    // The boundary comes first, but the fill goes before it.
    assert_eq!(of(&surface(&[30, 10], others)), Some([0.1, 0.2, 0.3, 1.0]));
}

#[test]
fn rendering_over_fill() {
    let mut others = fill();
    others.extend([
        one(
            20,
            "SURFACE_STYLE_RENDERING_WITH_PROPERTIES",
            vec![Enumeration("NORMAL_SHADING".into()), Reference(21), refs(&[22])],
        ),
        rgb(21, 0.4, 0.5, 0.6),
        one(22, "SURFACE_STYLE_TRANSPARENT", vec![Real(0.25)]),
    ]);
    assert_eq!(of(&surface(&[10, 20], others)), Some([0.4, 0.5, 0.6, 0.75]));
}

#[test]
fn transparency_without_a_rendering_colour() {
    let mut others = fill();
    others.extend([
        one(20, "SURFACE_STYLE_RENDERING_WITH_PROPERTIES", vec![Unset, Unset, refs(&[22])]),
        one(22, "SURFACE_STYLE_TRANSPARENT", vec![Integer(1)]),
    ]);
    assert_eq!(of(&surface(&[20, 10], others)), Some([0.1, 0.2, 0.3, 0.0]));
}

#[test]
fn boundary_colour_only() {
    assert_eq!(of(&surface(&[30], boundary())), Some([0.7, 0.8, 0.9, 1.0]));
}

#[test]
fn curve_style_colour() {
    assert_eq!(of(&curve(rgb(9, 0.5, 0.25, 1.0))), Some([0.5, 0.25, 1.0, 1.0]));
}

#[test]
fn pre_defined_colours() {
    let expected = [
        ("red", [1.0, 0.0, 0.0, 1.0]),
        ("green", [0.0, 1.0, 0.0, 1.0]),
        ("blue", [0.0, 0.0, 1.0, 1.0]),
        ("yellow", [1.0, 1.0, 0.0, 1.0]),
        ("magenta", [1.0, 0.0, 1.0, 1.0]),
        ("cyan", [0.0, 1.0, 1.0, 1.0]),
        ("black", [0.0, 0.0, 0.0, 1.0]),
        ("white", [1.0, 1.0, 1.0, 1.0]),
    ];
    for (name, colour) in expected {
        let file = curve(one(9, "DRAUGHTING_PRE_DEFINED_COLOUR", vec![text(name)]));
        assert_eq!(of(&file), Some(colour), "{name}");
    }
}

#[test]
fn nothing_found() {
    assert_eq!(of(&curve(one(9, "DRAUGHTING_PRE_DEFINED_COLOUR", vec![text("mauve")]))), None);
    assert_eq!(of(&curve(one(9, "COLOUR_RGB", vec![text(""), Real(1.0)]))), None);
    assert_eq!(of(&File(vec![one(1, "PRESENTATION_STYLE_ASSIGNMENT", vec![refs(&[7])])])), None);
    assert_eq!(style_colour(&File(vec![]), &[Unset, Reference(4)]), None);
    assert_eq!(style_colour(&File(vec![]), &[]), None);
}

#[test]
fn first_style_that_gives_a_colour_wins() {
    let mut file = curve(rgb(9, 0.0, 0.5, 0.0));
    file.0.extend([
        one(40, "PRESENTATION_STYLE_ASSIGNMENT", vec![refs(&[41, 42, 2])]),
        one(41, "POINT_STYLE", vec![text(""), Unset, Unset, Reference(9)]),
        one(42, "CURVE_STYLE", vec![text(""), Unset, Unset, Reference(43)]),
        rgb(43, 0.5, 0.0, 0.0),
    ]);
    assert_eq!(style_colour(&file, &[Reference(40), Reference(1)]), Some([0.5, 0.0, 0.0, 1.0]));
}

#[test]
fn complex_entities() {
    let others = vec![
        (
            20,
            vec![
                ("SURFACE_STYLE_RENDERING", vec![Enumeration("NORMAL_SHADING".into()), Reference(21)]),
                ("SURFACE_STYLE_RENDERING_WITH_PROPERTIES", vec![refs(&[22])]),
            ],
        ),
        (
            21,
            vec![
                ("COLOUR", vec![]),
                ("COLOUR_RGB", vec![Real(0.4), Real(0.5), Real(0.6)]),
                ("COLOUR_SPECIFICATION", vec![text("mine")]),
            ],
        ),
        one(22, "SURFACE_STYLE_TRANSPARENT", vec![Real(0.5)]),
    ];
    assert_eq!(of(&surface(&[20], others)), Some([0.4, 0.5, 0.6, 0.5]));

    let named = (
        9,
        vec![
            ("COLOUR", vec![]),
            ("DRAUGHTING_PRE_DEFINED_COLOUR", vec![]),
            ("PRE_DEFINED_COLOUR", vec![]),
            ("PRE_DEFINED_ITEM", vec![text("cyan")]),
        ],
    );
    assert_eq!(of(&curve(named)), Some([0.0, 1.0, 1.0, 1.0]));
}
