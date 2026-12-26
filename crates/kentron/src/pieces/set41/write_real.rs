use std::fmt::Write;

/// Below 2^53 every whole number is an `f64`, so the shortest digits of a whole `f64` are all its own digits.
const WHOLE_NUMBERS_EXACT_BELOW: f64 = 9_007_199_254_740_992.0;

/// Appends `x` to `out` as a REAL of an ISO 10303-21 (STEP) file, with the fewest digits that read back as exactly `x`.
///
/// At most 25 bytes; no exponent when `x` is from 0.0001 to 100000 in size. Zero and numbers that are not finite give `0.`.
pub fn write_real(out: &mut String, x: f64) {
    if x == 0.0 || !x.is_finite() {
        out.push_str("0.");
        return;
    }
    let size = x.abs();
    // Above 100000 an exponent saves bytes only for a whole number that ends in at least three zeros.
    let plain = size >= 1e-4 && (size <= 1e5 || (size < WHOLE_NUMBERS_EXACT_BELOW && size % 1000.0 != 0.0));

    // Writing to a String cannot fail, so the results are ignored.
    if plain {
        let _ = write!(out, "{x}");
        if x.trunc() == x {
            out.push('.');
        }
    } else {
        let begin = out.len();
        let _ = write!(out, "{x:E}");
        let written = &out[begin..];
        if !written.contains('.') {
            if let Some(exponent) = written.find('E') {
                out.insert(begin + exponent, '.');
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::write_real;

    fn text(x: f64) -> String {
        let mut out = String::new();
        write_real(&mut out, x);
        out
    }

    fn all_digits(s: &str) -> bool {
        s.bytes().all(|b| b.is_ascii_digit())
    }

    /// The form the standard gives for a REAL.
    fn is_step_real(s: &str) -> bool {
        let unsigned = s.strip_prefix(['+', '-']).unwrap_or(s);
        let Some((whole, rest)) = unsigned.split_once('.') else { return false };
        let (fraction, exponent) = match rest.split_once('E') {
            Some((fraction, exponent)) => (fraction, exponent.strip_prefix(['+', '-']).unwrap_or(exponent)),
            None => (rest, "0"),
        };
        !whole.is_empty() && all_digits(whole) && all_digits(fraction) && !exponent.is_empty() && all_digits(exponent)
    }

    fn significant_digits(s: &str) -> usize {
        let mantissa = s.split('E').next().unwrap_or("");
        let digits: String = mantissa.chars().filter(char::is_ascii_digit).collect();
        digits.trim_matches('0').len()
    }

    /// Everything the card asks of a finite number other than zero.
    fn check(x: f64) {
        let s = text(x);
        assert!(is_step_real(&s), "{x:e} gave {s}");
        assert!(s.len() <= 25, "{x:e} gave {s}");
        assert_eq!(s.parse::<f64>().map(f64::to_bits), Ok(x.to_bits()), "{x:e} gave {s}");
        if (1e-4..=1e5).contains(&x.abs()) {
            assert!(!s.contains('E'), "{x:e} gave {s}");
        }
        // The nearest number with one digit less must not read back as x.
        let digits = significant_digits(&s);
        assert!((1..=17).contains(&digits), "{x:e} gave {s}");
        if digits > 1 {
            let fewer = format!("{:.*e}", digits - 2, x);
            assert_ne!(fewer.parse::<f64>(), Ok(x), "{s} has a digit too many");
        }
    }

    /// Repeatable, evenly spread 64-bit numbers from a linear congruence of full period.
    fn spread_bits(count: usize) -> impl Iterator<Item = u64> {
        let mut state = 2026_u64;
        std::iter::repeat_with(move || {
            // Full period for a modulus 2^64: the factor is 1 more than a multiple of 4, the term is odd.
            state = state.wrapping_mul(5_u64.pow(27)).wrapping_add(2027);
            state ^ (state >> 32)
        })
        .take(count)
    }

    #[test]
    fn known_texts() {
        let cases = [
            (1.0, "1."),
            (-1.0, "-1."),
            (0.5, "0.5"),
            (0.1, "0.1"),
            (-25.4, "-25.4"),
            (0.0001, "0.0001"),
            (-0.0001, "-0.0001"),
            (100000.0, "100000."),
            (-100000.0, "-100000."),
            (0.00001, "1.E-5"),
            (0.0000125, "1.25E-5"),
            (123456.789, "123456.789"),
            (1234567.0, "1234567."),
            (1000000.0, "1.E6"),
            (1e23, "1.E23"),
            (5e-324, "5.E-324"),
        ];
        for (x, expected) in cases {
            assert_eq!(text(x), expected);
        }
    }

    #[test]
    fn zero_and_not_finite_are_zero() {
        for x in [0.0, -0.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let s = text(x);
            assert!(is_step_real(&s));
            assert_eq!(s.parse::<f64>(), Ok(0.0));
        }
    }

    #[test]
    fn earlier_text_stays() {
        let mut out = String::from("é.E(");
        for x in [2.0, 1e-9, f64::NAN, 1.5e300] {
            write_real(&mut out, x);
            out.push(',');
        }
        assert_eq!(out, "é.E(2.,1.E-9,0.,1.5E300,");
    }

    #[test]
    fn any_bit_pattern() {
        for bits in spread_bits(200_000) {
            let x = f64::from_bits(bits);
            if x.is_finite() && x != 0.0 {
                check(x);
            }
        }
    }

    #[test]
    fn usual_sizes() {
        for (i, bits) in spread_bits(100_000).enumerate() {
            let unit = bits as f64 / u64::MAX as f64 + 1e-3;
            let x = unit * 10f64.powi((i % 12) as i32 - 5);
            check(x);
            check(-x);
            check((x * 1000.0).round() / 1000.0 + 0.001);
        }
    }

    #[test]
    fn powers_and_their_neighbours() {
        let tens = (-323..=308).filter_map(|e| format!("1e{e}").parse::<f64>().ok());
        // One bit of the fraction gives the powers below the normal numbers, the exponent field alone all the others.
        let twos = (0..52).map(|bit| 1_u64 << bit).chain((1_u64..2047).map(|field| field << 52)).map(f64::from_bits);
        let limits = [f64::MAX, f64::MIN_POSITIVE, 1e-4, 1e5];
        for x in tens.chain(twos).chain(limits) {
            for bits in [x.to_bits().saturating_sub(1), x.to_bits(), x.to_bits() + 1] {
                let near = f64::from_bits(bits);
                if near.is_finite() && near != 0.0 {
                    check(near);
                    check(-near);
                }
            }
        }
    }

    #[test]
    fn shorter_of_the_two_forms_outside_the_readable_range() {
        let with_point = |s: String| if s.contains('.') { s.len() } else { s.len() + 1 };
        let whole = (0..16).flat_map(|e| [1.0, 12.0, 123.0, 12345.0, 1234567.0].map(|m| m * 10f64.powi(e)));
        let other = spread_bits(20_000).enumerate().map(|(i, bits)| (bits % 1_000_003 + 1) as f64 * 10f64.powi((i % 30) as i32 - 20));
        for x in whole.chain(other) {
            if x < 1e-4 || (x > 1e5 && x < 9e15) {
                let shortest = with_point(format!("{x}")).min(with_point(format!("{x:E}")));
                assert_eq!(text(x).len(), shortest, "{x:e}");
            }
        }
    }
}
