//! Which parts of a STEP assembly have their shape in another file.

use std::collections::{HashMap, HashSet};

/// Read access to the instances of a STEP file.
pub trait StepFile {
    /// Instances of an entity type (upper case), in file order. A complex instance counts under each
    /// type written in it, a simple one only under its own name.
    fn of_type(&self, name: &str) -> Vec<u64>;
    /// The attributes the instance has as that type, inherited ones first; None where it is not of
    /// that type or is missing. There may be fewer than there should be.
    fn attributes(&self, id: u64, name: &str) -> Option<Vec<Value>>;
}

/// An attribute's value.
#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Reference(u64),
    Text(String),
    List(Vec<Value>),
    Typed(String, Box<Value>),
    Other,
}

/// For every PRODUCT_DEFINITION that refers to another file: its instance number and the file's
/// name, in file order of the definitions. Of several files, the one marked as holding the shape
/// is given, else the first with a name.
pub fn external_files(file: &dyn StepFile) -> Vec<(u64, String)> {
    let definitions = file.of_type("PRODUCT_DEFINITION");
    let applied = applied_documents(file, &definitions.iter().copied().collect());
    let documents = Documents::read(file);
    let mut resolved: HashMap<u64, Option<NamedFile>> = HashMap::new();
    let mut found = Vec::new();
    for definition in definitions {
        let Some(assigned) = applied.get(&definition) else { continue };
        let files = assigned.iter().filter_map(|&id| resolved.entry(id).or_insert_with(|| documents.resolve(id)).clone());
        if let Some(chosen) = preferred(files) {
            found.push((definition, chosen.name));
        }
    }
    found
}

#[derive(Clone)]
struct NamedFile {
    name: String,
    holds_shape: bool,
}

/// The first file that holds the shape, else the first.
fn preferred(files: impl Iterator<Item = NamedFile>) -> Option<NamedFile> {
    let mut first = None;
    for file in files {
        if file.holds_shape {
            return Some(file);
        }
        if first.is_none() {
            first = Some(file);
        }
    }
    first
}

/// What the file says about its documents, gathered once.
struct Documents<'a> {
    file: &'a dyn StepFile,
    /// Names given to items by external identification.
    names: HashMap<u64, String>,
    /// Items marked as the external definition of a shape.
    shapes: HashSet<u64>,
    /// The formations that stand for a document managed as a product.
    formations: HashMap<u64, Vec<u64>>,
    /// The documents listed by the definitions of a formation.
    listed: HashMap<u64, Vec<u64>>,
}

impl<'a> Documents<'a> {
    fn read(file: &'a dyn StepFile) -> Self {
        let mut names = HashMap::new();
        for values in all(file, "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT") {
            if let Some(name) = text(values.first()).or_else(|| source_file_name(file, values.get(2))) {
                for item in references(values.get(3)) {
                    names.entry(item).or_insert_with(|| name.clone());
                }
            }
        }

        let represented: HashSet<u64> =
            all(file, "PROPERTY_DEFINITION_REPRESENTATION").filter_map(|values| reference(values.first())).collect();
        let mut shapes = HashSet::new();
        for property in file.of_type("PROPERTY_DEFINITION") {
            if !represented.contains(&property) {
                continue;
            }
            let values = file.attributes(property, "PROPERTY_DEFINITION").unwrap_or_default();
            if text(values.first()).is_some_and(|name| name.eq_ignore_ascii_case("external definition")) {
                shapes.extend(reference(values.get(2)));
            }
        }

        let mut formations: HashMap<u64, Vec<u64>> = HashMap::new();
        for values in all(file, "DOCUMENT_PRODUCT_EQUIVALENCE") {
            if let (Some(document), Some(formation)) = (reference(values.get(2)), reference(values.get(3))) {
                formations.entry(document).or_default().push(formation);
            }
        }

        let mut listed: HashMap<u64, Vec<u64>> = HashMap::new();
        for values in all(file, "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS") {
            if let Some(formation) = reference(values.get(2)) {
                listed.entry(formation).or_default().extend(references(values.get(4)));
            }
        }
        Documents { file, names, shapes, formations, listed }
    }

    /// The file an assigned document stands for: itself, or one of those it manages.
    fn resolve(&self, document: u64) -> Option<NamedFile> {
        if self.is(document, "DOCUMENT_FILE") {
            return self.named_file(document);
        }
        if !self.is(document, "DOCUMENT") {
            return None;
        }
        let formations = self.formations.get(&document)?.iter().filter(|&&id| {
            self.is(id, "PRODUCT_DEFINITION_FORMATION") || self.is(id, "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE")
        });
        let files = formations.filter_map(|id| self.listed.get(id)).flatten();
        preferred(files.filter_map(|&id| self.named_file(id)))
    }

    fn named_file(&self, id: u64) -> Option<NamedFile> {
        let values = self.file.attributes(id, "DOCUMENT_FILE")?;
        let name = self.names.get(&id).cloned().or_else(|| text(values.first()))?;
        Some(NamedFile { name, holds_shape: self.shapes.contains(&id) })
    }

    fn is(&self, id: u64, name: &str) -> bool {
        self.file.attributes(id, name).is_some()
    }
}

/// The documents applied to each product definition, in file order of the references.
fn applied_documents(file: &dyn StepFile, definitions: &HashSet<u64>) -> HashMap<u64, Vec<u64>> {
    let mut applied: HashMap<u64, Vec<u64>> = HashMap::new();
    for values in all(file, "APPLIED_DOCUMENT_REFERENCE") {
        let Some(assigned) = reference(values.first()) else { continue };
        // The items are the only list, also where the source is left out.
        let items = references(values.iter().find(|value| matches!(value, Value::List(_))));
        if definitions.contains(&assigned) {
            // Written the other way round: the documents are among the items.
            applied.entry(assigned).or_default().extend(items);
        } else {
            for item in items.into_iter().filter(|item| definitions.contains(item)) {
                applied.entry(item).or_default().push(assigned);
            }
        }
    }
    applied
}

/// The attributes of all instances of a type.
fn all<'a>(file: &'a dyn StepFile, name: &'a str) -> impl Iterator<Item = Vec<Value>> + 'a {
    file.of_type(name).into_iter().filter_map(move |id| file.attributes(id, name))
}

/// The file name an EXTERNAL_SOURCE holds. A last part without an extension is taken for a folder.
fn source_file_name(file: &dyn StepFile, source: Option<&Value>) -> Option<String> {
    let values = file.attributes(reference(source)?, "EXTERNAL_SOURCE")?;
    let path = text(values.first())?;
    let (stem, extension) = path.rsplit(['/', '\\']).next()?.rsplit_once('.')?;
    let is_file = !stem.is_empty() && stem != "." && !extension.is_empty();
    is_file.then_some(path)
}

/// The value inside any type names wrapped around it.
fn unwrapped(mut value: &Value) -> &Value {
    while let Value::Typed(_, inner) = value {
        value = inner;
    }
    value
}

/// A text that is not blank, without blanks around it.
fn text(value: Option<&Value>) -> Option<String> {
    match unwrapped(value?) {
        Value::Text(text) if !text.trim().is_empty() => Some(text.trim().to_string()),
        _ => None,
    }
}

fn reference(value: Option<&Value>) -> Option<u64> {
    match unwrapped(value?) {
        Value::Reference(id) => Some(*id),
        _ => None,
    }
}

fn references(list: Option<&Value>) -> Vec<u64> {
    match list.map(unwrapped) {
        Some(Value::List(values)) => values.iter().filter_map(|value| reference(Some(value))).collect(),
        _ => Vec::new(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;

    /// Simple instances in file order, and how often a type was searched for.
    #[derive(Default)]
    struct Sample {
        order: Vec<(u64, &'static str)>,
        values: HashMap<u64, (&'static str, Vec<Value>)>,
        searches: Cell<usize>,
    }

    impl Sample {
        fn with(mut self, id: u64, name: &'static str, values: Vec<Value>) -> Self {
            self.add(id, name, values);
            self
        }
        fn add(&mut self, id: u64, name: &'static str, values: Vec<Value>) {
            self.order.push((id, name));
            self.values.insert(id, (name, values));
        }
    }

    impl StepFile for Sample {
        fn of_type(&self, name: &str) -> Vec<u64> {
            self.searches.set(self.searches.get() + 1);
            self.order.iter().filter(|(_, own)| *own == name).map(|(id, _)| *id).collect()
        }
        fn attributes(&self, id: u64, name: &str) -> Option<Vec<Value>> {
            self.values.get(&id).filter(|(own, _)| *own == name).map(|(_, values)| values.clone())
        }
    }

    fn t(text: &str) -> Value {
        Value::Text(text.to_string())
    }
    fn r(id: u64) -> Value {
        Value::Reference(id)
    }
    fn l(ids: &[u64]) -> Value {
        Value::List(ids.iter().map(|&id| r(id)).collect())
    }
    fn definition() -> Vec<Value> {
        vec![t("design"), t(""), r(900), r(901)]
    }
    fn document(id: &str) -> Vec<Value> {
        vec![t(id), t(""), t(""), r(902)]
    }

    /// Definitions 1 and 2, with document 10 applied to 1.
    fn one_reference() -> Sample {
        Sample::default()
            .with(2, "PRODUCT_DEFINITION", definition())
            .with(1, "PRODUCT_DEFINITION", definition())
            .with(20, "APPLIED_DOCUMENT_REFERENCE", vec![r(10), t(""), l(&[1])])
    }

    fn named(names: &[(u64, &str)]) -> Vec<(u64, String)> {
        names.iter().map(|(id, name)| (*id, name.to_string())).collect()
    }

    #[test]
    fn a_file_without_assignment_is_named_by_its_id() {
        let sample = one_reference().with(10, "DOCUMENT_FILE", document("bolt.stp"));
        assert_eq!(external_files(&sample), named(&[(1, "bolt.stp")]));
        let sample = one_reference().with(10, "DOCUMENT_FILE", document(" "));
        assert_eq!(external_files(&sample), named(&[]));
    }

    #[test]
    fn a_reference_applies_to_every_definition_in_file_order() {
        let sample = one_reference()
            .with(10, "DOCUMENT_FILE", document("bolt.stp"))
            .with(21, "APPLIED_DOCUMENT_REFERENCE", vec![r(10), t(""), l(&[1, 77, 2])]);
        assert_eq!(external_files(&sample), named(&[(2, "bolt.stp"), (1, "bolt.stp")]));
    }

    #[test]
    fn the_assignment_gives_the_name() {
        // assigned id, source id, expected name
        let cases = [
            ("bolt.stp", "./parts/", "bolt.stp"),
            ("", "./parts/bolt.stp", "./parts/bolt.stp"),
            ("", "C:\\parts\\bolt.stp", "C:\\parts\\bolt.stp"),
            ("", "bolt.stp", "bolt.stp"),
            ("", "./parts/", "number 7"),
            ("", "../parts", "number 7"),
            ("", "..", "number 7"),
            ("", ".", "number 7"),
            ("", "", "number 7"),
        ];
        for (assigned, source, expected) in cases {
            let wrapped = Value::Typed("IDENTIFIER".to_string(), Box::new(t(source)));
            let sample = one_reference()
                .with(10, "DOCUMENT_FILE", document("number 7"))
                .with(30, "EXTERNAL_SOURCE", vec![wrapped])
                .with(31, "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT", vec![t(assigned), r(903), r(30), l(&[10])])
                .with(32, "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT", vec![t(""), r(903), r(99), l(&[10])]);
            assert_eq!(external_files(&sample), named(&[(1, expected)]), "{assigned:?} {source:?}");
        }
    }

    #[test]
    fn the_other_written_forms_are_read() {
        let forms = [vec![r(10), l(&[1])], vec![r(1), t(""), l(&[10])], vec![r(1), l(&[10])]];
        for form in forms {
            let sample = Sample::default()
                .with(1, "PRODUCT_DEFINITION", definition())
                .with(10, "DOCUMENT_FILE", document("bolt.stp"))
                .with(20, "APPLIED_DOCUMENT_REFERENCE", form);
            assert_eq!(external_files(&sample), named(&[(1, "bolt.stp")]));
        }
    }

    #[test]
    fn a_managed_document_leads_to_its_files() {
        for formation in ["PRODUCT_DEFINITION_FORMATION", "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE"] {
            let sample = one_reference()
                .with(10, "DOCUMENT", document("drawing 7"))
                .with(40, "DOCUMENT_PRODUCT_EQUIVALENCE", vec![t("equivalence"), t(""), r(10), r(41)])
                .with(41, formation, vec![t("A"), t(""), r(904)])
                .with(42, "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS", vec![t(""), t(""), r(41), r(901), l(&[10, 99, 11])])
                .with(11, "DOCUMENT_FILE", document("bolt.stp"));
            assert_eq!(external_files(&sample), named(&[(1, "bolt.stp")]));
        }
    }

    #[test]
    fn the_file_with_the_shape_is_preferred() {
        let two_files = || {
            one_reference()
                .with(10, "DOCUMENT_FILE", document("bolt.pdf"))
                .with(11, "DOCUMENT_FILE", document("bolt.stp"))
                .with(21, "APPLIED_DOCUMENT_REFERENCE", vec![r(11), t(""), l(&[1])])
        };
        assert_eq!(external_files(&two_files()), named(&[(1, "bolt.pdf")]));
        let half_marked = two_files().with(50, "PROPERTY_DEFINITION", vec![t("external definition"), t(""), r(11)]);
        assert_eq!(external_files(&half_marked), named(&[(1, "bolt.pdf")]));
        let marked = half_marked.with(51, "PROPERTY_DEFINITION_REPRESENTATION", vec![r(50), r(905)]);
        assert_eq!(external_files(&marked), named(&[(1, "bolt.stp")]));
        let other_property = two_files()
            .with(50, "PROPERTY_DEFINITION", vec![t("document property"), t(""), r(11)])
            .with(51, "PROPERTY_DEFINITION_REPRESENTATION", vec![r(50), r(905)]);
        assert_eq!(external_files(&other_property), named(&[(1, "bolt.pdf")]));
    }

    #[test]
    fn damaged_files_are_passed_over() {
        let types = [
            "PRODUCT_DEFINITION",
            "APPLIED_DOCUMENT_REFERENCE",
            "DOCUMENT",
            "DOCUMENT_FILE",
            "DOCUMENT_PRODUCT_EQUIVALENCE",
            "PRODUCT_DEFINITION_FORMATION",
            "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS",
            "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT",
            "EXTERNAL_SOURCE",
            "PROPERTY_DEFINITION",
            "PROPERTY_DEFINITION_REPRESENTATION",
        ];
        // Every type with 0 to 5 attributes, all of one kind, referring to themselves and each other.
        let everything: Vec<u64> = (0..12).collect();
        for count in 0..6 {
            for value in [Value::Other, r(0), r(2), r(99), l(&everything), l(&[])] {
                let mut sample = Sample::default();
                for (id, name) in types.iter().enumerate() {
                    sample.add(id as u64, *name, vec![value.clone(); count]);
                }
                assert_eq!(external_files(&sample), named(&[]));
            }
        }
        assert_eq!(external_files(&one_reference()), named(&[]));
    }

    #[test]
    fn many_parts_need_no_more_searches_than_one() {
        let build = |count: u64| {
            let mut sample = Sample::default();
            for i in 0..count {
                sample.add(3 * i, "PRODUCT_DEFINITION", definition());
                sample.add(3 * i + 1, "DOCUMENT_FILE", document(&format!("{i}.stp")));
                sample.add(3 * i + 2, "APPLIED_DOCUMENT_REFERENCE", vec![r(3 * i + 1), t(""), l(&[3 * i])]);
            }
            sample
        };
        let (few, many) = (build(1), build(2000));
        assert_eq!(external_files(&few).len(), 1);
        let found = external_files(&many);
        assert!(found.len() == 2000 && found[1234] == (3702, "1234.stp".to_string()));
        assert_eq!(few.searches.get(), many.searches.get());
    }
}
