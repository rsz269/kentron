//! Card c3: setting lines of text.

/// What text setting needs to know of a font. Glyph 0 is the font's sign for a character it lacks.
pub trait Font {
    fn glyph(&self, c: char) -> u32;
    fn advance(&self, glyph: u32) -> f64;
    fn kerning(&self, left: u32, right: u32) -> f64;
}

/// Vertical measures of a font, positive above the baseline (so the descender is normally negative).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Metrics {
    pub ascender: f64,
    pub descender: f64,
    pub line_gap: f64,
}

/// Which point of each line stands at x = 0.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Across {
    Left,
    Center,
    Right,
}

/// Which height of the whole text stands at y = 0: the first line's ascender, the middle, or the last baseline.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Up {
    Top,
    Center,
    Bottom,
}

/// A glyph and where its origin stands, x to the right and y up.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Placed {
    pub glyph: u32,
    pub x: f64,
    pub y: f64,
}

/// Distance between tab stops, in widths of a space.
const TAB_SPACES: f64 = 8.0;

/// A pen this close before a tab stop, as a fraction of the stop distance, stands on it.
const ON_STOP: f64 = 1e-6;

/// The glyphs of `text` in reading order, with the position of each.
///
/// Every line end divides two lines, so text that ends with one has an empty last line. Tabs go to the next of evenly
/// spaced stops, counted from the start of the line. Blanks count in a line's length wherever they stand. Characters
/// not for display have no effect, and a blank the font lacks takes up room without showing the missing-glyph sign.
/// Font numbers that are not finite count as 0.
pub fn set_text(font: &dyn Font, metrics: Metrics, text: &str, across: Across, up: Up) -> Vec<Placed> {
    let text = text.replace("\r\n", "\n");
    let lines: Vec<&str> = text.split(is_line_end).collect();

    let ascender = finite_or_zero(metrics.ascender);
    let line_distance = ascender - finite_or_zero(metrics.descender) + finite_or_zero(metrics.line_gap);
    let first_baseline = match up {
        Up::Top => -ascender,
        Up::Center => lines.len() as f64 * line_distance / 2.0 - ascender,
        Up::Bottom => (lines.len() - 1) as f64 * line_distance,
    };

    let space = font.glyph(' ');
    let stop_distance = TAB_SPACES * finite_or_zero(font.advance(space));

    let mut placed = Vec::new();
    for (row, line) in lines.iter().enumerate() {
        let y = first_baseline - row as f64 * line_distance;
        let line_start = placed.len();
        let mut pen = 0.0;
        let mut previous = None;
        for c in line.chars() {
            if c == '\t' {
                pen = next_tab_stop(pen, stop_distance);
                previous = None;
                continue;
            }
            if !is_for_display(c) {
                continue;
            }
            let blank = is_blank(c);
            let glyph = match font.glyph(c) {
                0 if blank => space,
                found => found,
            };
            if let Some(left) = previous {
                pen += finite_or_zero(font.kerning(left, glyph));
            }
            if glyph != 0 || !blank {
                placed.push(Placed { glyph, x: pen, y });
            }
            pen += finite_or_zero(font.advance(glyph));
            previous = Some(glyph);
        }

        let origin = match across {
            Across::Left => 0.0,
            Across::Center => pen / 2.0,
            Across::Right => pen,
        };
        for glyph in &mut placed[line_start..] {
            glyph.x -= origin;
        }
    }
    placed
}

fn finite_or_zero(value: f64) -> f64 {
    if value.is_finite() {
        value
    } else {
        0.0
    }
}

/// The first tab stop beyond `pen`; `pen` itself if the font gives no usable distance between stops.
fn next_tab_stop(pen: f64, stop_distance: f64) -> f64 {
    if stop_distance <= 0.0 {
        return pen;
    }
    let stops_passed = (pen / stop_distance + ON_STOP).floor().max(0.0);
    (stops_passed + 1.0) * stop_distance
}

/// Line feed, vertical tab, form feed, carriage return, next line, line separator, paragraph separator.
fn is_line_end(c: char) -> bool {
    matches!(c, '\n' | '\u{0B}' | '\u{0C}' | '\r' | '\u{85}' | '\u{2028}' | '\u{2029}')
}

/// Whether `c` is white space that shows nothing. The Ogham space mark is white space, but is drawn as a stroke.
fn is_blank(c: char) -> bool {
    c.is_whitespace() && c != '\u{1680}'
}

/// False for control characters and for those Unicode lists as Default_Ignorable_Code_Point: joiners, direction marks,
/// soft hyphens, variation selectors and the like.
fn is_for_display(c: char) -> bool {
    let ignorable = matches!(c,
        '\u{AD}' | '\u{34F}' | '\u{61C}' | '\u{115F}'..='\u{1160}' | '\u{17B4}'..='\u{17B5}' | '\u{180B}'..='\u{180F}'
        | '\u{200B}'..='\u{200F}' | '\u{202A}'..='\u{202E}' | '\u{2060}'..='\u{206F}' | '\u{3164}'
        | '\u{FE00}'..='\u{FE0F}' | '\u{FEFF}' | '\u{FFA0}' | '\u{FFF0}'..='\u{FFF8}' | '\u{1BCA0}'..='\u{1BCA3}'
        | '\u{1D173}'..='\u{1D17A}' | '\u{E0000}'..='\u{E0FFF}');
    !c.is_control() && !ignorable
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;

    /// ASCII letters and the space, with uneven widths and kerning. All its numbers are multiples of 1/64, so sums
    /// are exact and tests may compare with `==`.
    struct Uneven;

    impl Font for Uneven {
        fn glyph(&self, c: char) -> u32 {
            if c.is_ascii_alphabetic() || c == ' ' {
                c as u32
            } else {
                0
            }
        }
        fn advance(&self, glyph: u32) -> f64 {
            match glyph {
                0 => 1.0,
                32 => 0.5,
                _ => 0.5 + f64::from(glyph % 8) / 16.0,
            }
        }
        fn kerning(&self, left: u32, right: u32) -> f64 {
            (f64::from((left * 3 + right) % 5) - 2.0) / 64.0
        }
    }

    /// Every character has glyph `glyph` and advance `advance`; every pair has kerning `kerning`.
    struct Same {
        glyph: u32,
        advance: f64,
        kerning: f64,
    }

    impl Font for Same {
        fn glyph(&self, _: char) -> u32 {
            self.glyph
        }
        fn advance(&self, _: u32) -> f64 {
            self.advance
        }
        fn kerning(&self, _: u32, _: u32) -> f64 {
            self.kerning
        }
    }

    /// Line distance 1.5.
    const METRICS: Metrics = Metrics { ascender: 0.75, descender: -0.25, line_gap: 0.5 };

    fn left_top(text: &str) -> Vec<Placed> {
        set_text(&Uneven, METRICS, text, Across::Left, Up::Top)
    }

    fn heights(text: &str, up: Up) -> Vec<f64> {
        set_text(&Uneven, METRICS, text, Across::Left, up).iter().map(|p| p.y).collect()
    }

    #[test]
    fn positions_along_a_line_are_the_sums_of_what_stands_before() {
        let text = " AVAST To the  end ";
        let glyphs: Vec<u32> = text.chars().map(|c| c as u32).collect();
        let advances = |count: usize| glyphs[..count].iter().map(|&g| Uneven.advance(g)).sum::<f64>();
        let kernings = |count: usize| glyphs[..count].windows(2).map(|w| Uneven.kerning(w[0], w[1])).sum::<f64>();
        let length = advances(glyphs.len()) + kernings(glyphs.len());
        for (across, share) in [(Across::Left, 0.0), (Across::Center, 0.5), (Across::Right, 1.0)] {
            let placed = set_text(&Uneven, METRICS, text, across, Up::Bottom);
            assert_eq!(placed.len(), glyphs.len());
            for (i, p) in placed.iter().enumerate() {
                let x = advances(i) + kernings(i + 1) - share * length;
                assert_eq!(*p, Placed { glyph: glyphs[i], x, y: 0.0 });
            }
        }
    }

    #[test]
    fn each_line_is_aligned_by_itself() {
        for across in [Across::Left, Across::Center, Across::Right] {
            let together = set_text(&Uneven, METRICS, "Wide line\nAV\n\nend", across, Up::Top);
            let mut one_by_one = Vec::new();
            for line in ["Wide line", "AV", "", "end"] {
                one_by_one.extend(set_text(&Uneven, METRICS, line, across, Up::Top).iter().map(|p| (p.glyph, p.x)));
            }
            assert_eq!(together.iter().map(|p| (p.glyph, p.x)).collect::<Vec<_>>(), one_by_one);
        }
    }

    #[test]
    fn heights_of_lines() {
        assert_eq!(heights("a\nb\nc", Up::Top), [-0.75, -2.25, -3.75]);
        assert_eq!(heights("a\nb\nc", Up::Bottom), [3.0, 1.5, 0.0]);
        // The block is 4.5 high, so the first ascender stands at 2.25.
        assert_eq!(heights("a\nb\nc", Up::Center), [1.5, 0.0, -1.5]);
        assert_eq!(heights("a", Up::Center), [0.0]);
    }

    #[test]
    fn every_common_line_end_divides_once() {
        for end in ["\n", "\r\n", "\r", "\u{0B}", "\u{0C}", "\u{85}", "\u{2028}", "\u{2029}"] {
            assert_eq!(left_top(&format!("a{end}b{end}{end}c")), left_top("a\nb\n\nc"), "{end:?}");
        }
        assert_eq!(heights("a\r\n\r\nb", Up::Bottom), [3.0, 0.0]);
        assert_eq!(heights("a\n\rb", Up::Bottom), [3.0, 0.0]);
    }

    #[test]
    fn a_line_end_at_the_end_begins_an_empty_line() {
        assert_eq!(heights("a\n", Up::Bottom), [1.5]);
        assert_eq!(heights("\na", Up::Bottom), [0.0]);
        assert!(left_top("").is_empty());
        assert!(left_top("\r\n\n").is_empty());
    }

    #[test]
    fn tabs_line_up_columns() {
        // A space is 0.5 wide, so stops are 4 apart.
        for (text, x) in [("\tb", 4.0), ("a\tb", 4.0), ("abc\tb", 4.0), ("\t\tb", 8.0), ("abcdefg\tb", 8.0)] {
            assert_eq!(left_top(text).last().map(|p| p.x), Some(x), "{text:?}");
        }
    }

    #[test]
    fn rounding_does_not_shift_a_column() {
        // Eight times 0.1, added one by one, falls just short of the first stop.
        let font = Same { glyph: 1, advance: 0.1, kerning: 0.0 };
        let last = |text: &str| set_text(&font, METRICS, text, Across::Left, Up::Top).last().map(|p| p.x);
        assert_eq!(last("aaaaaaaa\tb"), last("\t\tb"));
    }

    #[test]
    fn missing_characters() {
        let shown = left_top("a\u{E9}");
        assert_eq!(shown.iter().map(|p| p.glyph).collect::<Vec<_>>(), ['a' as u32, 0]);
        assert_eq!(left_top("a\u{A0}b"), left_top("a b"));

        let empty_font = Same { glyph: 0, advance: 1.0, kerning: 0.0 };
        let placed = set_text(&empty_font, METRICS, "a b", Across::Left, Up::Bottom);
        assert_eq!(placed, [Placed { glyph: 0, x: 0.0, y: 0.0 }, Placed { glyph: 0, x: 2.0, y: 0.0 }]);
    }

    #[test]
    fn characters_not_for_display_change_nothing() {
        assert_eq!(left_top("\u{FEFF}A\u{200D}V\u{7}\u{AD}a\0"), left_top("AVa"));
    }

    #[test]
    fn any_character_and_any_number_is_accepted() {
        let every_character: String = ('\0'..=char::MAX).collect();
        assert!(!left_top(&every_character).is_empty());

        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let font = Same { glyph: 1, advance: bad, kerning: bad };
            let metrics = Metrics { ascender: bad, descender: bad, line_gap: bad };
            for across in [Across::Left, Across::Center, Across::Right] {
                for up in [Up::Top, Up::Center, Up::Bottom] {
                    let placed = set_text(&font, metrics, "a\tb c\nd", across, up);
                    assert_eq!(placed.len(), 5);
                    assert!(placed.iter().all(|p| p.x == 0.0 && p.y == 0.0));
                }
            }
        }
        for extreme in [f64::MAX, f64::MIN, f64::MIN_POSITIVE, -1.0] {
            let font = Same { glyph: 1, advance: extreme, kerning: extreme };
            assert_eq!(set_text(&font, METRICS, "a\tb c\nd", Across::Center, Up::Center).len(), 5);
        }
    }

    #[test]
    fn the_font_is_asked_in_proportion_to_the_text() {
        struct Counting(Cell<usize>);
        impl Counting {
            fn count(&self) {
                self.0.set(self.0.get() + 1);
            }
        }
        impl Font for Counting {
            fn glyph(&self, c: char) -> u32 {
                self.count();
                Uneven.glyph(c)
            }
            fn advance(&self, glyph: u32) -> f64 {
                self.count();
                Uneven.advance(glyph)
            }
            fn kerning(&self, left: u32, right: u32) -> f64 {
                self.count();
                Uneven.kerning(left, right)
            }
        }
        for text in ["ab c\td\n".repeat(1000), "a".repeat(7000), "\n".repeat(7000)] {
            let font = Counting(Cell::new(0));
            set_text(&font, METRICS, &text, Across::Center, Up::Center);
            assert!(font.0.get() <= 3 * text.len() + 2);
        }
    }
}
