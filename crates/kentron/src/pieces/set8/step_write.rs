//! Y. Writing STEP files.

use std::collections::{HashMap, HashSet};

use super::{Context, Frame, Mark, MarkTarget, ProductNode, ProductOut, Unit, Validation};

const WORLD: Frame = Frame { origin: [0.0; 3], z: [0.0, 0.0, 1.0], x: [1.0, 0.0, 0.0] };

/// A real in exchange-file syntax: a decimal point always, the exponent after `E`. The
/// shortest digits that read back as the same number.
fn real(value: f64) -> String {
    if value == 0.0 || !value.is_finite() {
        return "0.".to_string();
    }
    let digits = format!("{value:?}");
    let (mantissa, exponent) = match digits.split_once('e') {
        Some((mantissa, exponent)) => (mantissa, format!("E{exponent}")),
        None => (digits.as_str(), String::new()),
    };
    let point = if mantissa.contains('.') { "" } else { "." };
    format!("{mantissa}{point}{exponent}")
}

/// A list of references.
fn references(numbers: &[usize]) -> String {
    let each: Vec<String> = numbers.iter().map(|n| format!("#{n}")).collect();
    format!("({})", each.join(","))
}

/// See [`super::geometric_context`].
pub fn geometric_context(add: &mut dyn FnMut(String) -> usize, unit: &Unit) -> Context {
    let length = match unit {
        Unit::Si(prefix) => add(format!("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT({},.METRE.) )", prefix.unwrap_or("$"))),
        Unit::Converted { name, millimetres } => {
            let millimetre = add("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )".to_string());
            let factor = add(format!("LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{millimetre})", real(*millimetres)));
            let dimensions = add("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)".to_string());
            let name = name.replace('\'', "''");
            add(format!("( CONVERSION_BASED_UNIT('{name}',#{factor}) LENGTH_UNIT() NAMED_UNIT(#{dimensions}) )"))
        }
    };
    let angle = add("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )".to_string());
    let solid_angle = add("( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() )".to_string());
    let uncertainty = add(format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{length},'distance_accuracy_value','distance below which points coincide')",
        real(1e-7)
    ));
    let context = add(format!(
        "( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty})) \
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{solid_angle})) REPRESENTATION_CONTEXT('','3D') )"
    ));
    Context { context, length }
}

/// See [`super::validation`].
pub fn validation(add: &mut dyn FnMut(String) -> usize, v: &Validation, of: usize, context: Context) {
    if let Some(centre) = v.centroid.filter(|c| c.iter().all(|x| x.is_finite())) {
        let [x, y, z] = centre.map(real);
        let item = add(format!("CARTESIAN_POINT('centre point',({x},{y},{z}))"));
        validation_property(add, "centroid", item, of, context);
    }
    let measures = [
        (v.volume, "volume", "volume measure", "VOLUME_MEASURE", 3.0),
        (v.area, "surface area", "surface area measure", "AREA_MEASURE", 2.0),
    ];
    for (value, property, item_name, measure, power) in measures {
        let Some(value) = value.filter(|x| x.is_finite()) else { continue };
        let factor = add(format!("DERIVED_UNIT_ELEMENT(#{},{})", context.length, real(power)));
        let unit = add(format!("DERIVED_UNIT((#{factor}))"));
        let item = add(format!("MEASURE_REPRESENTATION_ITEM('{item_name}',{measure}({}),#{unit})", real(value)));
        validation_property(add, property, item, of, context);
    }
}

fn validation_property(add: &mut dyn FnMut(String) -> usize, property: &str, item: usize, of: usize, context: Context) {
    let definition = add(format!("PROPERTY_DEFINITION('geometric validation property','{property}',#{of})"));
    let representation = add(format!("REPRESENTATION('{property}',(#{item}),#{})", context.context));
    add(format!("PROPERTY_DEFINITION_REPRESENTATION(#{definition},#{representation})"));
}

/// A body written, and the styled item giving it its colour, if any.
struct Body {
    item: usize,
    styled: Option<usize>,
}

/// What occurrences need of a product written.
struct Written {
    definition: usize,
    representation: usize,
    /// The world axis among the representation's items.
    axis: usize,
    bodies: Vec<Body>,
}

struct Writer<'a> {
    out: &'a mut dyn ProductOut,
    product_context: usize,
    definition_context: usize,
    written: Vec<Written>,
    /// `ProductNode::definition` → index in `written`.
    by_key: HashMap<usize, usize>,
    product_ids: HashSet<String>,
}

/// See [`super::product`].
pub fn product(out: &mut dyn ProductOut, node: &ProductNode, product_context: usize, definition_context: usize) -> (usize, usize) {
    products(out, std::slice::from_ref(node), product_context, definition_context)[0]
}

/// See [`super::products`].
pub fn products(out: &mut dyn ProductOut, roots: &[ProductNode], product_context: usize, definition_context: usize) -> Vec<(usize, usize)> {
    let mut writer = Writer {
        out,
        product_context,
        definition_context,
        written: Vec::new(),
        by_key: HashMap::new(),
        product_ids: HashSet::new(),
    };
    let mut pairs = Vec::with_capacity(roots.len());
    for root in roots {
        let index = writer.product(root);
        let written = &writer.written[index];
        pairs.push((written.definition, written.representation));
    }
    pairs
}

impl Writer<'_> {
    fn add(&mut self, line: String) -> usize {
        self.out.add(line)
    }

    fn validation(&mut self, v: &Validation, of: usize, context: Context) {
        let out = &mut *self.out;
        validation(&mut |line| out.add(line), v, of, context);
    }

    /// The product's name, numbered where another product has it already.
    fn product_id(&mut self, name: &str) -> String {
        let mut id = name.to_string();
        let mut count = 1;
        while !self.product_ids.insert(id.clone()) {
            count += 1;
            id = format!("{name} ({count})");
        }
        id
    }

    /// Writes the node's product unless it is written already; its index in `written`.
    fn product(&mut self, node: &ProductNode) -> usize {
        if let Some(&index) = node.definition.as_ref().and_then(|key| self.by_key.get(key)) {
            return index;
        }
        let context = self.out.context();
        let id = self.product_id(&node.name);
        let id = self.out.escape(&id);
        let name = self.out.escape(&node.name);

        let product = self.add(format!("PRODUCT('{id}','{name}','',(#{}))", self.product_context));
        self.add(format!("PRODUCT_RELATED_PRODUCT_CATEGORY('part','',(#{product}))"));
        let formation = self.add(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        let definition = self.add(format!("PRODUCT_DEFINITION('design','',#{formation},#{})", self.definition_context));
        let definition_shape = self.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{definition})"));
        if node.has_material {
            self.out.material(node.id, definition_shape);
        }
        self.validation(&node.validation, definition_shape, context);

        let axis = self.out.axis(&WORLD);
        let mut items = vec![axis];
        let mut bodies = Vec::new();
        let mut styled_items = Vec::new();
        let mut only_solids = true;
        if node.has_shape {
            let own = self.out.bodies(node.id);
            let face_styles = self.out.face_styles();
            for (item, is_shell) in own {
                only_solids &= !is_shell;
                items.push(item);
                let styled = node.color.map(|rgb| self.out.style(item, rgb, node.alpha));
                styled_items.extend(styled);
                if let Some(layer) = &node.layer {
                    self.out.layer(layer, item);
                }
                bodies.push(Body { item, styled });
            }
            styled_items.extend(face_styles);
        }
        let mut places = Vec::with_capacity(node.children.len());
        for child in &node.children {
            places.push(self.out.axis(&child.placement));
        }
        items.extend(&places);

        let kind = if !bodies.is_empty() && only_solids && node.children.is_empty() {
            "ADVANCED_BREP_SHAPE_REPRESENTATION"
        } else {
            "SHAPE_REPRESENTATION"
        };
        let representation = self.add(format!("{kind}('{name}',{},#{})", references(&items), context.context));
        self.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{definition_shape},#{representation})"));
        self.presentation(&styled_items, context);

        for (i, (child, &place)) in node.children.iter().zip(&places).enumerate() {
            let index = self.product(child);
            self.occurrence(child, index, i + 1, place, (definition, representation), context);
        }

        let index = self.written.len();
        self.written.push(Written { definition, representation, axis, bodies });
        if let Some(key) = node.definition {
            self.by_key.insert(key, index);
        }
        index
    }

    fn presentation(&mut self, styled_items: &[usize], context: Context) {
        if !styled_items.is_empty() {
            self.add(format!(
                "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',{},#{})",
                references(styled_items),
                context.context
            ));
        }
    }

    /// Writes the occurrence of the product `written[index]` as the `position`-th child, at
    /// the axis `place`, of the parent (its definition and representation).
    fn occurrence(&mut self, child: &ProductNode, index: usize, position: usize, place: usize, parent: (usize, usize), context: Context) {
        let Written { definition, representation, axis, .. } = self.written[index];
        let transformation = self.add(format!("ITEM_DEFINED_TRANSFORMATION('','',#{axis},#{place})"));
        let relation = self.add(format!(
            "( REPRESENTATION_RELATIONSHIP('','',#{representation},#{}) \
             REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{transformation}) SHAPE_REPRESENTATION_RELATIONSHIP() )",
            parent.1
        ));
        let name = self.out.escape(&child.name);
        let usage = self.add(format!("NEXT_ASSEMBLY_USAGE_OCCURRENCE('{position}','{name}','',#{},#{definition},$)", parent.0));
        let usage_shape = self.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{usage})"));
        self.add(format!("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{relation},#{usage_shape})"));
        self.validation(&child.occurrence_validation, usage_shape, context);
        if let Some(color) = child.occurrence_color {
            self.occurrence_color(color, index, place, usage_shape, context);
        }
    }

    fn occurrence_color(&mut self, [r, g, b, opacity]: [f64; 4], index: usize, place: usize, usage_shape: usize, context: Context) {
        if self.written[index].bodies.is_empty() {
            return;
        }
        let shape = self.add(format!("SHAPE_REPRESENTATION('',(#{place}),#{})", context.context));
        self.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{usage_shape},#{shape})"));
        let usage = self.out.surface_usage([r, g, b], (opacity < 1.0).then_some(opacity));
        let style = self.add(format!("PRESENTATION_STYLE_BY_CONTEXT((#{usage}),#{shape})"));
        let mut overriding = Vec::new();
        for i in 0..self.written[index].bodies.len() {
            let Body { item, styled } = self.written[index].bodies[i];
            let base = match styled {
                Some(base) => base,
                None => {
                    let base = self.empty_style(item);
                    self.written[index].bodies[i].styled = Some(base);
                    base
                }
            };
            overriding.push(self.add(format!("OVER_RIDING_STYLED_ITEM('',(#{style}),#{item},#{base})")));
        }
        self.presentation(&overriding, context);
    }

    /// A styled item that gives the body no style: what an overriding one must refer to
    /// where the body has no colour of its own.
    fn empty_style(&mut self, item: usize) -> usize {
        let none = self.add("PRESENTATION_STYLE_ASSIGNMENT((NULL_STYLE(.NULL.)))".to_string());
        self.add(format!("STYLED_ITEM('',(#{none}),#{item})"))
    }
}

/// See [`super::merged_marks`].
pub fn merged_marks(marks: &[(MarkTarget, Mark)]) -> (HashMap<u64, Mark>, HashMap<u64, Mark>) {
    fn put(merged: &mut HashMap<u64, Mark>, key: u64, mark: &Mark) {
        let entry = merged.entry(key).or_default();
        if mark.name.is_some() {
            entry.name.clone_from(&mark.name);
        }
        if mark.color.is_some() {
            entry.color = mark.color;
        }
        if mark.layer.is_some() {
            entry.layer.clone_from(&mark.layer);
        }
    }
    let mut wholes = HashMap::new();
    let mut parts = HashMap::new();
    for (target, mark) in marks {
        match target {
            MarkTarget::Whole(key) => put(&mut wholes, *key, mark),
            MarkTarget::Parts(keys) => keys.iter().for_each(|key| put(&mut parts, *key, mark)),
        }
    }
    (wholes, parts)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pieces::set8::exchange::{parse, Record, Value};
    use crate::pieces::set8::P3;

    /// Records the instances, numbered from 1.
    #[derive(Default)]
    struct Mock {
        lines: Vec<String>,
        context: Option<Context>,
        /// The bodies of each node: whether each is a shell model.
        shapes: HashMap<usize, Vec<bool>>,
        /// Nodes one of whose faces has a colour.
        coloured_faces: HashSet<usize>,
        face_styles: Vec<usize>,
        layers: Vec<(String, usize)>,
        materials: Vec<(usize, usize)>,
    }

    impl ProductOut for Mock {
        fn add(&mut self, line: String) -> usize {
            self.lines.push(line);
            self.lines.len()
        }
        fn escape(&self, text: &str) -> String {
            text.replace('\'', "''")
        }
        fn context(&mut self) -> Context {
            if let Some(context) = self.context {
                return context;
            }
            let context = geometric_context(&mut |line| self.add(line), &Unit::Si(Some(".MILLI.")));
            self.context = Some(context);
            context
        }
        fn axis(&mut self, frame: &Frame) -> usize {
            let triple = |v: P3| format!("({},{},{})", real(v[0]), real(v[1]), real(v[2]));
            let origin = self.add(format!("CARTESIAN_POINT('',{})", triple(frame.origin)));
            let z = self.add(format!("DIRECTION('',{})", triple(frame.z)));
            let x = self.add(format!("DIRECTION('',{})", triple(frame.x)));
            self.add(format!("AXIS2_PLACEMENT_3D('',#{origin},#{z},#{x})"))
        }
        fn bodies(&mut self, id: usize) -> Vec<(usize, bool)> {
            let shells = self.shapes.get(&id).cloned().unwrap_or_default();
            let mut bodies = Vec::new();
            for is_shell in shells {
                let face = self.add("ADVANCED_FACE('',(),$,.T.)".to_string());
                if self.coloured_faces.contains(&id) {
                    let styled = self.style(face, [0.0, 0.0, 1.0], None);
                    self.face_styles.push(styled);
                }
                let shell = self.add(format!("CLOSED_SHELL('',(#{face}))"));
                let body = if is_shell {
                    format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))")
                } else {
                    format!("MANIFOLD_SOLID_BREP('',#{shell})")
                };
                bodies.push((self.add(body), is_shell));
            }
            bodies
        }
        fn face_styles(&mut self) -> Vec<usize> {
            std::mem::take(&mut self.face_styles)
        }
        fn style(&mut self, item: usize, rgb: P3, alpha: Option<f64>) -> usize {
            let usage = self.surface_usage(rgb, alpha);
            let assignment = self.add(format!("PRESENTATION_STYLE_ASSIGNMENT((#{usage}))"));
            self.add(format!("STYLED_ITEM('',(#{assignment}),#{item})"))
        }
        fn surface_usage(&mut self, rgb: P3, alpha: Option<f64>) -> usize {
            let colour = self.add(format!("COLOUR_RGB('',{},{},{})", real(rgb[0]), real(rgb[1]), real(rgb[2])));
            let side = self.add(format!("SURFACE_SIDE_STYLE('{}',(#{colour}))", alpha.map_or("opaque".into(), real)));
            self.add(format!("SURFACE_STYLE_USAGE(.BOTH.,#{side})"))
        }
        fn layer(&mut self, name: &str, item: usize) {
            self.layers.push((name.to_string(), item));
        }
        fn material(&mut self, id: usize, definition_shape: usize) {
            self.materials.push((id, definition_shape));
        }
    }

    /// Attributes of the entities: in a simple instance, and of the entity itself in a
    /// complex one (`None` where it is not written so).
    const ATTRIBUTES: &[(&str, Option<usize>, Option<usize>)] = &[
        ("ADVANCED_BREP_SHAPE_REPRESENTATION", Some(3), None),
        ("ADVANCED_FACE", Some(4), None),
        ("AXIS2_PLACEMENT_3D", Some(4), None),
        ("CARTESIAN_POINT", Some(2), None),
        ("CLOSED_SHELL", Some(2), None),
        ("COLOUR_RGB", Some(4), None),
        ("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION", Some(2), None),
        ("CONVERSION_BASED_UNIT", None, Some(2)),
        ("DERIVED_UNIT", Some(1), None),
        ("DERIVED_UNIT_ELEMENT", Some(2), None),
        ("DIMENSIONAL_EXPONENTS", Some(7), None),
        ("DIRECTION", Some(2), None),
        ("GEOMETRIC_REPRESENTATION_CONTEXT", None, Some(1)),
        ("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT", None, Some(1)),
        ("GLOBAL_UNIT_ASSIGNED_CONTEXT", None, Some(1)),
        ("ITEM_DEFINED_TRANSFORMATION", Some(4), None),
        ("LENGTH_MEASURE_WITH_UNIT", Some(2), None),
        ("LENGTH_UNIT", None, Some(0)),
        ("MANIFOLD_SOLID_BREP", Some(2), None),
        ("MEASURE_REPRESENTATION_ITEM", Some(3), None),
        ("MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION", Some(3), None),
        ("NAMED_UNIT", None, Some(1)),
        ("NEXT_ASSEMBLY_USAGE_OCCURRENCE", Some(6), None),
        ("OVER_RIDING_STYLED_ITEM", Some(4), None),
        ("PLANE_ANGLE_UNIT", None, Some(0)),
        ("PRESENTATION_STYLE_ASSIGNMENT", Some(1), None),
        ("PRESENTATION_STYLE_BY_CONTEXT", Some(2), None),
        ("PRODUCT", Some(4), None),
        ("PRODUCT_DEFINITION", Some(4), None),
        ("PRODUCT_DEFINITION_FORMATION", Some(3), None),
        ("PRODUCT_DEFINITION_SHAPE", Some(3), None),
        ("PRODUCT_RELATED_PRODUCT_CATEGORY", Some(3), None),
        ("PROPERTY_DEFINITION", Some(3), None),
        ("PROPERTY_DEFINITION_REPRESENTATION", Some(2), None),
        ("REPRESENTATION", Some(3), None),
        ("REPRESENTATION_CONTEXT", None, Some(2)),
        ("REPRESENTATION_RELATIONSHIP", None, Some(4)),
        ("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION", None, Some(1)),
        ("SHAPE_DEFINITION_REPRESENTATION", Some(2), None),
        ("SHAPE_REPRESENTATION", Some(3), None),
        ("SHAPE_REPRESENTATION_RELATIONSHIP", None, Some(0)),
        ("SHELL_BASED_SURFACE_MODEL", Some(2), None),
        ("SI_UNIT", None, Some(2)),
        ("SOLID_ANGLE_UNIT", None, Some(0)),
        ("STYLED_ITEM", Some(3), None),
        ("SURFACE_SIDE_STYLE", Some(2), None),
        ("SURFACE_STYLE_USAGE", Some(2), None),
        ("UNCERTAINTY_MEASURE_WITH_UNIT", Some(4), None),
    ];

    /// The instances written, checked for syntax, attribute counts and references.
    struct File(Vec<Vec<Record>>);

    impl File {
        fn read(lines: &[String]) -> File {
            let file = File(lines.iter().map(|line| parse(line)).collect());
            for records in &file.0 {
                for (name, values) in records {
                    let entity = ATTRIBUTES.iter().find(|a| a.0 == name).unwrap_or_else(|| panic!("unknown {name}"));
                    let count = if records.len() == 1 { entity.1 } else { entity.2 };
                    assert_eq!(Some(values.len()), count, "attributes of {name}");
                    values.iter().for_each(|value| file.check(value));
                }
            }
            file
        }

        fn check(&self, value: &Value) {
            match value {
                Value::Reference(n) => assert!((1..=self.0.len()).contains(n), "dangling #{n}"),
                Value::List(values) | Value::Typed(_, values) => values.iter().for_each(|v| self.check(v)),
                _ => {}
            }
        }

        /// The numbers of the instances with a record of the type.
        fn all(&self, name: &str) -> Vec<usize> {
            (1..=self.0.len()).filter(|&n| self.0[n - 1].iter().any(|r| r.0 == name)).collect()
        }

        fn one(&self, name: &str) -> usize {
            let all = self.all(name);
            assert_eq!(all.len(), 1, "number of {name}");
            all[0]
        }

        fn values(&self, n: usize, name: &str) -> &[Value] {
            &self.0[n - 1].iter().find(|r| r.0 == name).unwrap_or_else(|| panic!("#{n} is no {name}")).1
        }

        fn list(&self, n: usize, name: &str, i: usize) -> Vec<usize> {
            let Value::List(values) = &self.values(n, name)[i] else { panic!("no list") };
            values.iter().map(reference).collect()
        }

        /// Instances of the type whose `i`-th value refers to `to`.
        fn referring(&self, name: &str, i: usize, to: usize) -> Vec<usize> {
            self.all(name).into_iter().filter(|&n| self.values(n, name)[i] == Value::Reference(to)).collect()
        }
    }

    fn reference(value: &Value) -> usize {
        let Value::Reference(n) = value else { panic!("no reference: {value:?}") };
        *n
    }

    fn text(value: &str) -> Value {
        Value::Str(value.to_string())
    }

    fn node(id: usize, name: &str) -> ProductNode {
        ProductNode {
            id,
            name: name.to_string(),
            definition: None,
            has_shape: false,
            color: None,
            alpha: None,
            layer: None,
            has_material: false,
            validation: Validation::default(),
            placement: WORLD,
            occurrence_validation: Validation::default(),
            occurrence_color: None,
            children: Vec::new(),
        }
    }

    fn write(mock: &mut Mock, root: &ProductNode) -> (File, usize, usize) {
        // Stand-ins for the application's contexts.
        let product_context = mock.add("DIRECTION('',(1.,0.,0.))".to_string());
        let definition_context = mock.add("DIRECTION('',(1.,0.,0.))".to_string());
        let (definition, representation) = product(mock, root, product_context, definition_context);
        (File::read(&mock.lines), definition, representation)
    }

    #[test]
    fn reals() {
        for (value, written) in [(1.0, "1.0"), (0.0, "0."), (-0.0, "0."), (1e-7, "1.E-7"), (25.4, "25.4"), (-1.5e300, "-1.5E300")] {
            assert_eq!(real(value), written);
        }
    }

    #[test]
    fn context_in_si_units() {
        for (prefix, expected) in [(Some(".MILLI."), Value::Enumeration("MILLI".into())), (None, Value::Unset)] {
            let mut lines = Vec::new();
            let context = geometric_context(
                &mut |line| {
                    lines.push(line);
                    lines.len()
                },
                &Unit::Si(prefix),
            );
            let file = File::read(&lines);
            assert_eq!(file.values(context.length, "SI_UNIT"), [expected, Value::Enumeration("METRE".into())]);
            assert_eq!(file.values(context.context, "GEOMETRIC_REPRESENTATION_CONTEXT"), [Value::Integer(3)]);
            let units = file.list(context.context, "GLOBAL_UNIT_ASSIGNED_CONTEXT", 0);
            assert_eq!(units, [context.length, file.one("PLANE_ANGLE_UNIT"), file.one("SOLID_ANGLE_UNIT")]);
            let uncertainty = file.list(context.context, "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT", 0)[0];
            let values = file.values(uncertainty, "UNCERTAINTY_MEASURE_WITH_UNIT");
            assert_eq!(values[0], Value::Typed("LENGTH_MEASURE".into(), vec![Value::Real(1e-7)]));
            assert_eq!(values[1], Value::Reference(context.length));
        }
    }

    #[test]
    fn context_in_inches() {
        let mut lines = Vec::new();
        let context = geometric_context(
            &mut |line| {
                lines.push(line);
                lines.len()
            },
            &Unit::Converted { name: "INCH", millimetres: 25.4 },
        );
        let file = File::read(&lines);
        let unit = file.values(context.length, "CONVERSION_BASED_UNIT");
        assert_eq!(unit[0], text("INCH"));
        let factor = file.values(reference(&unit[1]), "LENGTH_MEASURE_WITH_UNIT");
        assert_eq!(factor[0], Value::Typed("LENGTH_MEASURE".into(), vec![Value::Real(25.4)]));
        assert_eq!(file.values(reference(&factor[1]), "SI_UNIT")[0], Value::Enumeration("MILLI".into()));
        file.values(reference(&file.values(context.length, "NAMED_UNIT")[0]), "DIMENSIONAL_EXPONENTS");
    }

    #[test]
    fn nothing_to_validate() {
        let mut count = 0;
        let mut add = |_: String| {
            count += 1;
            count
        };
        validation(&mut add, &Validation::default(), 1, Context { context: 2, length: 3 });
        assert_eq!(count, 0);
    }

    #[test]
    fn product_with_a_shape() {
        let mut mock = Mock::default();
        mock.shapes.insert(5, vec![false, false]);
        mock.coloured_faces.insert(5);
        let mut root = node(5, "Bob's part");
        root.has_shape = true;
        root.color = Some([1.0, 0.0, 0.0]);
        root.layer = Some("walls".to_string());
        root.has_material = true;
        root.validation = Validation { centroid: Some([1.0, 2.0, 3.0]), volume: Some(6.0), area: Some(22.0) };
        let (file, definition, representation) = write(&mut mock, &root);

        let formation = reference(&file.values(definition, "PRODUCT_DEFINITION")[2]);
        assert_eq!(file.values(definition, "PRODUCT_DEFINITION")[0], text("design"));
        let product = reference(&file.values(formation, "PRODUCT_DEFINITION_FORMATION")[2]);
        assert_eq!(file.values(product, "PRODUCT")[1], text("Bob's part"));
        let category = file.one("PRODUCT_RELATED_PRODUCT_CATEGORY");
        assert_eq!(file.values(category, "PRODUCT_RELATED_PRODUCT_CATEGORY")[0], text("part"));
        assert_eq!(file.list(category, "PRODUCT_RELATED_PRODUCT_CATEGORY", 2), [product]);

        let shape = file.one("PRODUCT_DEFINITION_SHAPE");
        assert_eq!(file.values(shape, "PRODUCT_DEFINITION_SHAPE")[2], Value::Reference(definition));
        let related = file.values(file.one("SHAPE_DEFINITION_REPRESENTATION"), "SHAPE_DEFINITION_REPRESENTATION");
        assert_eq!(related, [Value::Reference(shape), Value::Reference(representation)]);
        assert_eq!(mock.materials, [(5, shape)]);

        let bodies = file.all("MANIFOLD_SOLID_BREP");
        let items = file.list(representation, "ADVANCED_BREP_SHAPE_REPRESENTATION", 1);
        assert_eq!(items[0], file.one("AXIS2_PLACEMENT_3D"));
        assert_eq!(items[1..], bodies);
        assert_eq!(mock.layers, [("walls".to_string(), bodies[0]), ("walls".to_string(), bodies[1])]);

        // Two bodies and a face of each.
        let presentation = file.one("MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION");
        let mut styled = file.list(presentation, "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION", 1);
        styled.sort();
        assert_eq!(styled, file.all("STYLED_ITEM"));
        assert_eq!(styled.len(), 4);

        check_validation(&file, shape, &root.validation);
    }

    /// Reads the validation properties of the definition shape back.
    fn check_validation(file: &File, of: usize, expected: &Validation) {
        let context = Value::Reference(file.one("GEOMETRIC_REPRESENTATION_CONTEXT"));
        let mut found = Validation::default();
        for property in file.referring("PROPERTY_DEFINITION", 2, of) {
            let Value::Str(name) = &file.values(property, "PROPERTY_DEFINITION")[0] else { panic!("no name") };
            assert!(name.to_lowercase().contains("validation"));
            let relations = file.referring("PROPERTY_DEFINITION_REPRESENTATION", 0, property);
            assert_eq!(relations.len(), 1);
            let representation = reference(&file.values(relations[0], "PROPERTY_DEFINITION_REPRESENTATION")[1]);
            assert_eq!(file.values(representation, "REPRESENTATION")[2], context);
            let item = file.list(representation, "REPRESENTATION", 1)[0];
            let (kind, values) = &file.0[item - 1][0];
            if kind == "CARTESIAN_POINT" {
                let Value::List(c) = &values[1] else { panic!("no coordinates") };
                let c: Vec<f64> = c.iter().map(number).collect();
                found.centroid = Some([c[0], c[1], c[2]]);
                continue;
            }
            assert_eq!(kind, "MEASURE_REPRESENTATION_ITEM");
            let Value::Typed(measure, value) = &values[1] else { panic!("no measure") };
            let element = file.list(reference(&values[2]), "DERIVED_UNIT", 0)[0];
            let power = number(&file.values(element, "DERIVED_UNIT_ELEMENT")[1]);
            if measure == "VOLUME_MEASURE" {
                assert_eq!(power, 3.0);
                found.volume = Some(number(&value[0]));
            } else {
                assert_eq!((measure.as_str(), power), ("AREA_MEASURE", 2.0));
                found.area = Some(number(&value[0]));
            }
        }
        assert_eq!(&found, expected);
    }

    fn number(value: &Value) -> f64 {
        let Value::Real(x) = value else { panic!("no real: {value:?}") };
        *x
    }

    #[test]
    fn product_with_shell_bodies() {
        let mut mock = Mock::default();
        mock.shapes.insert(1, vec![false, true]);
        let mut root = node(1, "skin");
        root.has_shape = true;
        let (file, _, representation) = write(&mut mock, &root);
        let items = file.list(representation, "SHAPE_REPRESENTATION", 1);
        assert_eq!(items[1..], [file.one("MANIFOLD_SOLID_BREP"), file.one("SHELL_BASED_SURFACE_MODEL")]);
        assert!(file.all("ADVANCED_BREP_SHAPE_REPRESENTATION").is_empty());
        assert!(file.all("MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION").is_empty());
    }

    fn bolt(id: usize, x: f64) -> ProductNode {
        let mut bolt = node(id, "bolt");
        bolt.definition = Some(77);
        bolt.has_shape = true;
        bolt.placement.origin = [x, 0.0, 0.0];
        bolt
    }

    /// Root → (sub → (bolt, bolt), bolt).
    fn assembly() -> (Mock, ProductNode) {
        let mut mock = Mock::default();
        for id in [3, 4, 5] {
            mock.shapes.insert(id, vec![false]);
        }
        let mut sub = node(2, "sub");
        sub.children = vec![bolt(3, 10.0), bolt(4, 20.0)];
        let mut root = node(1, "root");
        root.children = vec![sub, bolt(5, 30.0)];
        (mock, root)
    }

    #[test]
    fn assembly_of_two_levels() {
        let (mut mock, root) = assembly();
        let (file, root_definition, root_representation) = write(&mut mock, &root);
        assert_eq!(file.all("PRODUCT").len(), 3);
        let bolt_representation = file.one("ADVANCED_BREP_SHAPE_REPRESENTATION");
        file.one("MANIFOLD_SOLID_BREP");

        let usages = file.all("NEXT_ASSEMBLY_USAGE_OCCURRENCE");
        assert_eq!(usages.len(), 4);
        let in_root = file.referring("NEXT_ASSEMBLY_USAGE_OCCURRENCE", 3, root_definition);
        let labels: Vec<_> = in_root.iter().map(|&n| file.values(n, "NEXT_ASSEMBLY_USAGE_OCCURRENCE")[..2].to_vec()).collect();
        assert_eq!(labels, [[text("1"), text("sub")], [text("2"), text("bolt")]]);

        // The bolt in the root: its axis is the third item, and the relation leads there.
        let shape = file.referring("PRODUCT_DEFINITION_SHAPE", 2, in_root[1])[0];
        let tie = file.referring("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION", 1, shape)[0];
        let relation = reference(&file.values(tie, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")[0]);
        let related = file.values(relation, "REPRESENTATION_RELATIONSHIP");
        assert_eq!(related[2..], [Value::Reference(bolt_representation), Value::Reference(root_representation)]);
        let transformation = reference(&file.values(relation, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")[0]);
        let axes = &file.values(transformation, "ITEM_DEFINED_TRANSFORMATION")[2..];
        let from = file.list(bolt_representation, "ADVANCED_BREP_SHAPE_REPRESENTATION", 1)[0];
        let to = file.list(root_representation, "SHAPE_REPRESENTATION", 1)[2];
        assert_eq!(axes, [Value::Reference(from), Value::Reference(to)]);
        let origin = reference(&file.values(to, "AXIS2_PLACEMENT_3D")[1]);
        let Value::List(origin) = &file.values(origin, "CARTESIAN_POINT")[1] else { panic!("no coordinates") };
        assert_eq!(number(&origin[0]), 30.0);
    }

    #[test]
    fn products_without_a_key_are_written_each() {
        let (mut mock, mut root) = assembly();
        root.children[1].definition = None;
        let (file, ..) = write(&mut mock, &root);
        assert_eq!(file.all("PRODUCT").len(), 4);
        let mut ids: Vec<_> = file.all("PRODUCT").iter().map(|&n| format!("{:?}", file.values(n, "PRODUCT")[0])).collect();
        ids.sort();
        ids.dedup();
        assert_eq!(ids.len(), 4);
    }

    #[test]
    fn roots_share_products() {
        let mut mock = Mock::default();
        for id in [2, 4] {
            mock.shapes.insert(id, vec![false]);
        }
        // Two different roots of one name, each with the bolt; then the bolt as a root.
        let mut first = node(1, "root");
        first.children = vec![bolt(2, 10.0)];
        let mut second = node(3, "root");
        second.children = vec![bolt(4, 20.0)];
        let context = mock.add("DIRECTION('',(1.,0.,0.))".to_string());
        let pairs = products(&mut mock, &[first, second, bolt(5, 0.0)], context, context);
        let file = File::read(&mock.lines);

        assert_eq!(pairs.len(), 3);
        assert_eq!(file.all("PRODUCT").len(), 3);
        file.one("MANIFOLD_SOLID_BREP");
        let bolt_pair = pairs[2];
        assert_eq!(bolt_pair.1, file.one("ADVANCED_BREP_SHAPE_REPRESENTATION"));
        for &(definition, representation) in &pairs[..2] {
            let usages = file.referring("NEXT_ASSEMBLY_USAGE_OCCURRENCE", 3, definition);
            assert_eq!(usages.len(), 1);
            assert_eq!(file.values(usages[0], "NEXT_ASSEMBLY_USAGE_OCCURRENCE")[4], Value::Reference(bolt_pair.0));
            let shape = file.referring("PRODUCT_DEFINITION_SHAPE", 2, definition)[0];
            let tie = file.referring("SHAPE_DEFINITION_REPRESENTATION", 0, shape)[0];
            assert_eq!(file.values(tie, "SHAPE_DEFINITION_REPRESENTATION")[1], Value::Reference(representation));
        }
        let labels: Vec<_> = file.all("PRODUCT").iter().map(|&n| file.values(n, "PRODUCT")[..2].to_vec()).collect();
        assert_eq!(labels, [[text("root"), text("root")], [text("bolt"), text("bolt")], [text("root (2)"), text("root")]]);

        assert!(products(&mut mock, &[], context, context).is_empty());
    }

    #[test]
    fn occurrence_with_colour_and_validation() {
        // With and without a colour of the product's own.
        for own in [Some([0.0, 1.0, 0.0]), None] {
            let (mut mock, mut root) = assembly();
            root.children[0].children[0].color = own;
            let expected = Validation { volume: Some(1e-9), ..Validation::default() };
            root.children[1].occurrence_color = Some([1.0, 0.0, 0.0, 0.5]);
            root.children[1].occurrence_validation = expected.clone();
            let (file, root_definition, _) = write(&mut mock, &root);

            let usage = file.referring("NEXT_ASSEMBLY_USAGE_OCCURRENCE", 3, root_definition)[1];
            let shape = file.referring("PRODUCT_DEFINITION_SHAPE", 2, usage)[0];
            check_validation(&file, shape, &expected);

            let over = file.one("OVER_RIDING_STYLED_ITEM");
            let values = file.values(over, "OVER_RIDING_STYLED_ITEM");
            let body = file.one("MANIFOLD_SOLID_BREP");
            assert_eq!(values[2], Value::Reference(body));
            assert_eq!(values[3], Value::Reference(file.one("STYLED_ITEM")));
            let style = file.list(over, "OVER_RIDING_STYLED_ITEM", 1)[0];
            let representation = reference(&file.values(style, "PRESENTATION_STYLE_BY_CONTEXT")[1]);
            let tie = file.referring("SHAPE_DEFINITION_REPRESENTATION", 0, shape)[0];
            assert_eq!(file.values(tie, "SHAPE_DEFINITION_REPRESENTATION")[1], Value::Reference(representation));
            let presentations = file.all("MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION");
            assert_eq!(presentations.len(), if own.is_some() { 2 } else { 1 });
            let last = presentations[presentations.len() - 1];
            assert_eq!(file.list(last, "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION", 1), [over]);
        }
    }

    #[test]
    fn output_is_repeatable() {
        let lines = || {
            let (mut mock, root) = assembly();
            write(&mut mock, &root);
            mock.lines
        };
        assert_eq!(lines(), lines());
    }

    #[test]
    fn marks_merge_by_key() {
        let named = |name: &str| Mark { name: Some(name.to_string()), ..Mark::default() };
        let red = Mark { color: Some([1.0, 0.0, 0.0, 1.0]), layer: Some("a".to_string()), ..Mark::default() };
        let (wholes, parts) = merged_marks(&[
            (MarkTarget::Whole(1), named("first")),
            (MarkTarget::Parts(vec![1, 2]), named("face")),
            (MarkTarget::Whole(1), red.clone()),
            (MarkTarget::Whole(1), named("second")),
            (MarkTarget::Parts(vec![2]), red.clone()),
        ]);
        assert_eq!(wholes, HashMap::from([(1, Mark { name: Some("second".to_string()), ..red.clone() })]));
        assert_eq!(parts, HashMap::from([(1, named("face")), (2, Mark { name: Some("face".to_string()), ..red })]));
    }
}
