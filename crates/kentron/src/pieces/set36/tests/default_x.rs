use crate::pieces::set36::{default_x, P3};

fn assert_close(a: P3, b: P3) {
    for i in 0..3 {
        assert!((a[i] - b[i]).abs() < 1e-15, "{a:?} is not {b:?}");
    }
}

#[test]
fn examples_of_the_card() {
    let half = 0.5f64.sqrt();
    assert_close(default_x([0.0, 0.0, 1.0]), [1.0, 0.0, 0.0]);
    assert_close(default_x([0.0, 0.0, -1.0]), [-1.0, 0.0, 0.0]);
    assert_close(default_x([1.0, 0.0, 0.0]), [0.0, 0.0, 1.0]);
    assert_close(default_x([0.0, 1.0, 0.0]), [0.0, 0.0, 1.0]);
    assert_close(default_x([1.0, 1.0, 1.0]), [half, 0.0, -half]);
}

/// The stated properties, checked on every direction of a grid, which is full of ties and signed zeros.
#[test]
fn stated_properties_on_a_grid() {
    let values = [-3.0, -2.0, -1.0, -0.0, 0.0, 1.0, 2.0, 3.0];
    for a in values {
        for b in values {
            for c in values {
                let z: P3 = [a, b, c];
                if z == [0.0; 3] {
                    continue;
                }
                let x = default_x(z);
                assert!((x.iter().map(|q| q * q).sum::<f64>() - 1.0).abs() < 1e-14, "{z:?}");
                assert!((0..3).map(|i| x[i] * z[i]).sum::<f64>().abs() < 1e-14, "{z:?}");
                assert!(x.iter().all(|q| *q != 0.0 || q.is_sign_positive()), "{z:?} gives {x:?}");

                let least = z.iter().fold(f64::INFINITY, |m, q| m.min(q.abs()));
                let zero = [1, 0, 2].into_iter().find(|&i| z[i].abs() == least).unwrap();
                assert_eq!(x[zero], 0.0, "{z:?}");
                let others: Vec<usize> = (0..3).filter(|&i| i != zero).collect();
                let (low, high) = (others[0], others[1]);
                let (larger, other) = if z[high].abs() >= z[low].abs() { (high, low) } else { (low, high) };
                assert_eq!(x[other].signum(), z[larger].signum(), "{z:?}");
                assert!(x[other].abs() >= x[larger].abs(), "{z:?}");
            }
        }
    }
}

#[test]
fn length_of_z_does_not_matter() {
    let z = [0.3, -0.8, 0.5];
    for size in [1e-300, 1e-9, 1e9, 1e300] {
        assert_close(default_x(z.map(|q| q * size)), default_x(z));
    }
}
