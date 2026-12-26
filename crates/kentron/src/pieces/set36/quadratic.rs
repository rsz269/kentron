/// The discriminant counts as zero up to this part of b²: what a relative error of four ε in each coefficient can make of it.
const TANGENT: f64 = 16.0 * f64::EPSILON;

/// The real roots of a x² + b x + c = 0 in increasing order; one root where the two coincide within rounding.
///
/// Empty where there is none, where every x is a root, and where a coefficient is not finite. Roots too large for an `f64` are left out.
/// "Within rounding" means that changing each coefficient by about four units of relative rounding can make the roots coincide.
pub fn quadratic_roots(a: f64, b: f64, c: f64) -> Vec<f64> {
    if ![a, b, c].iter().all(|x| x.is_finite()) || (a == 0.0 && b == 0.0) {
        return Vec::new();
    }
    let mut roots = if a == 0.0 { vec![-c / b] } else { roots_of_parabola(a, b, c) };
    roots.retain(|x| x.is_finite());
    for x in &mut roots {
        *x += 0.0; // turns −0.0 into 0.0
    }
    roots.sort_by(f64::total_cmp);
    roots.dedup();
    roots
}

fn roots_of_parabola(a: f64, b: f64, c: f64) -> Vec<f64> {
    let (a, a_exp) = split(a);
    let (b, b_exp) = split(b);
    let (c, c_exp) = split(c);
    // In units of 2^unit for b, and of its square for a·c, both are of moderate size and the larger is not small.
    let unit = b_exp.max((a_exp + c_exp + 1).div_euclid(2));
    let b_here = times_power_of_two(b, b_exp - unit);
    let four_a = times_power_of_two(4.0 * a, a_exp + c_exp - 2 * unit);

    // b² − 4ac, with the rounding error of the second product put back.
    let product = four_a * c;
    let product_error = four_a.mul_add(c, -product);
    let discriminant = b_here.mul_add(b_here, -product) - product_error;

    if discriminant.abs() <= TANGENT * b_here * b_here {
        return vec![times_power_of_two(-b / a, b_exp - a_exp - 1)];
    }
    if discriminant < 0.0 {
        return Vec::new();
    }
    // The root in which b and the square root add up; the other follows from the product c/a of the two.
    let sum = b_here + discriminant.sqrt().copysign(b_here);
    let far = times_power_of_two(-sum / a, unit - a_exp - 1);
    let near = times_power_of_two(-c / sum, c_exp - unit + 1);
    vec![far, near]
}

/// (m, e) with x = m · 2^e and 1 ≤ |m| < 2; zero gets an exponent below that of any product of two numbers.
fn split(x: f64) -> (f64, i32) {
    if x == 0.0 {
        return (0.0, -10_000);
    }
    // Numbers below the normal range are first brought into it.
    let (x, lift) = if x.abs() < f64::MIN_POSITIVE { (x * 2f64.powi(64), 64) } else { (x, 0) };
    let exponent_bits = 0x7ff_u64 << 52;
    let exponent = ((x.to_bits() & exponent_bits) >> 52) as i32 - 1023;
    let mantissa = f64::from_bits((x.to_bits() & !exponent_bits) | (1023_u64 << 52));
    (mantissa, exponent - lift)
}

/// x · 2^exponent, also where the power alone is out of range.
fn times_power_of_two(mut x: f64, mut exponent: i32) -> f64 {
    while exponent != 0 {
        let part = exponent.clamp(-1000, 1000);
        x *= 2f64.powi(part);
        exponent -= part;
    }
    x
}
