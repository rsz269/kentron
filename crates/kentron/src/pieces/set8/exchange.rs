//! For the tests: a strict parser of single instances in exchange-file syntax. It panics,
//! with the text, on anything malformed.

/// A parameter of a STEP instance.
#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Reference(usize),
    Str(String),
    Integer(i64),
    Real(f64),
    Enumeration(String),
    List(Vec<Value>),
    /// A typed value, `NAME(params)`.
    Typed(String, Vec<Value>),
    /// `$`
    Unset,
    /// `*`
    Derived,
}

/// A record: type name and parameters.
pub type Record = (String, Vec<Value>);

struct Cursor<'a> {
    text: &'a str,
    at: usize,
}

impl Cursor<'_> {
    fn peek(&self) -> u8 {
        self.text.as_bytes().get(self.at).copied().unwrap_or(0)
    }

    fn blanks(&mut self) {
        while self.peek() == b' ' {
            self.at += 1;
        }
    }

    fn expect(&mut self, byte: u8) {
        assert_eq!(self.peek() as char, byte as char, "at {} of {}", self.at, self.text);
        self.at += 1;
    }

    fn run(&mut self, accept: fn(u8) -> bool) -> String {
        let start = self.at;
        while accept(self.peek()) {
            self.at += 1;
        }
        assert!(self.at > start, "nothing at {} of {}", start, self.text);
        self.text[start..self.at].to_string()
    }

    fn record(&mut self) -> Record {
        assert!(self.peek().is_ascii_uppercase(), "no keyword at {} of {}", self.at, self.text);
        let name = self.run(|b| b.is_ascii_uppercase() || b.is_ascii_digit() || b == b'_');
        (name, self.list())
    }

    fn list(&mut self) -> Vec<Value> {
        let mut values = Vec::new();
        self.expect(b'(');
        self.blanks();
        if self.peek() != b')' {
            loop {
                values.push(self.value());
                self.blanks();
                if self.peek() != b',' {
                    break;
                }
                self.at += 1;
                self.blanks();
            }
        }
        self.expect(b')');
        values
    }

    fn value(&mut self) -> Value {
        match self.peek() {
            b'#' => {
                self.at += 1;
                Value::Reference(self.run(|b| b.is_ascii_digit()).parse().unwrap())
            }
            b'\'' => Value::Str(self.string()),
            b'.' => {
                self.at += 1;
                let name = self.run(|b| b.is_ascii_uppercase() || b.is_ascii_digit() || b == b'_');
                self.expect(b'.');
                Value::Enumeration(name)
            }
            b'$' => {
                self.at += 1;
                Value::Unset
            }
            b'*' => {
                self.at += 1;
                Value::Derived
            }
            b'(' => Value::List(self.list()),
            b if b.is_ascii_uppercase() => {
                let (name, values) = self.record();
                Value::Typed(name, values)
            }
            _ => self.number(),
        }
    }

    fn string(&mut self) -> String {
        self.expect(b'\'');
        let mut text = String::new();
        loop {
            let rest = &self.text[self.at..];
            let quote = rest.find('\'').expect("unclosed string");
            text.push_str(&rest[..quote]);
            self.at += quote + 1;
            if self.peek() != b'\'' {
                return text;
            }
            text.push('\'');
            self.at += 1;
        }
    }

    fn number(&mut self) -> Value {
        let token = self.run(|b| b.is_ascii_digit() || matches!(b, b'+' | b'-' | b'.' | b'E'));
        match token.split_once('.') {
            Some((whole, _)) => {
                assert!(whole.ends_with(|c: char| c.is_ascii_digit()), "bad real {token}");
                Value::Real(token.parse().unwrap())
            }
            None => Value::Integer(token.parse().unwrap()),
        }
    }
}

/// The records of an instance's right-hand side.
pub fn parse(text: &str) -> Vec<Record> {
    let mut cursor = Cursor { text, at: 0 };
    let mut records = Vec::new();
    if cursor.peek() == b'(' {
        cursor.at += 1;
        cursor.blanks();
        while cursor.peek() != b')' {
            records.push(cursor.record());
            cursor.blanks();
        }
        cursor.at += 1;
        assert!(!records.is_empty(), "empty instance {text}");
    } else {
        records.push(cursor.record());
    }
    assert_eq!(cursor.at, text.len(), "more after the instance: {text}");
    records
}
