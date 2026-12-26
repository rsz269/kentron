//! The colour a STEP presentation style gives (ISO 10303-46 entities as AP214 uses them).

use super::{Entities, Value};

type Rgb = [f64; 3];

/// The entities an attribute refers to: itself a reference, or a list of them.
fn references(value: Option<&Value>) -> Vec<usize> {
    let one = |v: &Value| match v {
        Value::Reference(id) => Some(*id),
        _ => None,
    };
    match value {
        Some(Value::List(items)) => items.iter().filter_map(one).collect(),
        Some(v) => one(v).into_iter().collect(),
        None => Vec::new(),
    }
}

/// A number brought into [0, 1].
fn share(value: &Value) -> Option<f64> {
    let x = match value {
        Value::Real(x) => *x,
        Value::Integer(i) => *i as f64,
        _ => return None,
    };
    if x.is_finite() {
        Some(x.clamp(0.0, 1.0))
    } else {
        None
    }
}

struct Reader<'a> {
    entities: &'a dyn Entities,
}

impl<'a> Reader<'a> {
    /// What attribute `index` of the part `type_name` of entity `id` refers to.
    fn targets(&self, id: usize, type_name: &str, index: usize) -> Vec<usize> {
        match self.entities.record(id, type_name) {
            Some(attributes) => references(attributes.get(index)),
            None => Vec::new(),
        }
    }

    /// The first colour among those attribute `index` of that part refers to.
    fn colour_at(&self, id: usize, type_name: &str, index: usize) -> Option<Rgb> {
        self.targets(id, type_name, index).into_iter().find_map(|c| self.colour(c))
    }

    fn colour(&self, id: usize) -> Option<Rgb> {
        if let Some(attributes) = self.entities.record(id, "COLOUR_RGB") {
            // Red, green, blue come last, whether or not the name is listed before them (in
            // a complex entity it belongs to another part).
            let n = attributes.len();
            if n < 3 {
                return None;
            }
            return Some([share(&attributes[n - 3])?, share(&attributes[n - 2])?, share(&attributes[n - 1])?]);
        }
        let own = self.entities.record(id, "DRAUGHTING_PRE_DEFINED_COLOUR")?;
        let name = match own.into_iter().next() {
            Some(v) => v,
            // In a complex entity the name is the supertype's part.
            None => self.entities.record(id, "PRE_DEFINED_ITEM")?.into_iter().next()?,
        };
        match name {
            Value::String(name) => named(&name),
            _ => None,
        }
    }

    fn curve(&self, id: usize) -> Option<Rgb> {
        // Name, font, width, colour.
        self.colour_at(id, "CURVE_STYLE", 3)
    }

    fn surface(&self, usage: usize) -> Option<[f64; 4]> {
        // Side, style; then name, elements.
        let elements: Vec<usize> = self
            .targets(usage, "SURFACE_STYLE_USAGE", 1)
            .into_iter()
            .flat_map(|side| self.targets(side, "SURFACE_SIDE_STYLE", 1))
            .collect();

        let (mut fill, mut rendered, mut boundary) = (None, None, None);
        let mut transparency = None;
        for e in elements {
            fill = fill.or_else(|| self.fill(e));
            rendered = rendered.or_else(|| {
                // Method, colour (then the properties).
                self.colour_at(e, "SURFACE_STYLE_RENDERING", 1)
                    .or_else(|| self.colour_at(e, "SURFACE_STYLE_RENDERING_WITH_PROPERTIES", 1))
            });
            transparency = transparency.or_else(|| self.transparency(e));
            boundary = boundary.or_else(|| {
                self.targets(e, "SURFACE_STYLE_BOUNDARY", 0).into_iter().find_map(|c| self.curve(c))
            });
        }
        if let Some([r, g, b]) = rendered.or(fill) {
            return Some([r, g, b, 1.0 - transparency.unwrap_or(0.0)]);
        }
        boundary.map(|[r, g, b]| [r, g, b, 1.0])
    }

    fn fill(&self, element: usize) -> Option<Rgb> {
        self.targets(element, "SURFACE_STYLE_FILL_AREA", 0)
            .into_iter()
            .flat_map(|area| self.targets(area, "FILL_AREA_STYLE", 1))
            .find_map(|style| self.colour_at(style, "FILL_AREA_STYLE_COLOUR", 1))
    }

    fn transparency(&self, element: usize) -> Option<f64> {
        let attributes = self.entities.record(element, "SURFACE_STYLE_RENDERING_WITH_PROPERTIES")?;
        // The properties are the last attribute, alone in a complex entity's part.
        references(attributes.last())
            .into_iter()
            .find_map(|p| self.entities.record(p, "SURFACE_STYLE_TRANSPARENT")?.first().and_then(share))
    }
}

/// The pre-defined colours: the corners of the RGB cube by name.
fn named(name: &str) -> Option<Rgb> {
    let rgb: [u8; 3] = match name.trim().to_ascii_lowercase().as_str() {
        "black" => [0, 0, 0],
        "red" => [1, 0, 0],
        "green" => [0, 1, 0],
        "blue" => [0, 0, 1],
        "yellow" => [1, 1, 0],
        "magenta" => [1, 0, 1],
        "cyan" => [0, 1, 1],
        "white" => [1, 1, 1],
        _ => return None,
    };
    Some(rgb.map(f64::from))
}

pub(crate) fn of_styles(entities: &dyn Entities, assignments: &[Value]) -> Option<[f64; 4]> {
    let reader = Reader { entities };
    for assignment in assignments.iter().flat_map(|a| references(Some(a))) {
        let mut styles = reader.targets(assignment, "PRESENTATION_STYLE_ASSIGNMENT", 0);
        if styles.is_empty() {
            // The subtype for one context, as a simple entity, lists the styles first too.
            styles = reader.targets(assignment, "PRESENTATION_STYLE_BY_CONTEXT", 0);
        }
        for style in styles {
            let found = reader.surface(style).or_else(|| reader.curve(style).map(|[r, g, b]| [r, g, b, 1.0]));
            if found.is_some() {
                return found;
            }
        }
    }
    None
}
