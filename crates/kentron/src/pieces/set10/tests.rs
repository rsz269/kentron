use super::*;

fn close(a: f64, b: f64, tolerance: f64) {
    assert!((a - b).abs() <= tolerance, "{a} is not {b} (within {tolerance})");
}

fn close3(a: P3, b: P3, tolerance: f64) {
    assert!(norm(sub(a, b)) <= tolerance, "{a:?} is not {b:?} (within {tolerance})");
}

/// A frame in general position.
fn tilted(origin: P3, left_handed: bool) -> Frame {
    let z = unit([0.3, -0.5, 0.8], 0.0).unwrap();
    let x = unit(cross([0.1, 0.9, 0.2], z), 0.0).unwrap();
    let y = cross(z, x);
    Frame { origin, x, y: if left_handed { scale(y, -1.0) } else { y }, z }
}

fn upright(origin: P3, left_handed: bool) -> Frame {
    let y = if left_handed { [0.0, -1.0, 0.0] } else { [0.0, 1.0, 0.0] };
    Frame { origin, x: [1.0, 0.0, 0.0], y, z: [0.0, 0.0, 1.0] }
}

// ----------------------------------------------------------------------------------- D1

fn cone_and_sphere(origin: P3, left: bool, semi_angle: f64, radius: f64, height: f64, big: f64) -> (Surface, Surface) {
    let frame = tilted(origin, left);
    let center = add(origin, scale(frame.z, height));
    (
        Surface::Sphere { frame: upright(center, false), radius: big },
        Surface::Cone { frame, semi_angle, radius },
    )
}

fn check_circles(sphere: &Surface, cone: &Surface, circles: &[Circle], accuracy: f64) {
    let Surface::Sphere { frame: ball, radius: big } = *sphere else { panic!() };
    let Surface::Cone { frame, semi_angle, radius } = *cone else { panic!() };
    for circle in circles {
        assert_eq!((circle.normal, circle.x), (frame.z, frame.x));
        let rim = add(circle.center, scale(circle.x, circle.radius));
        close(norm(sub(rim, ball.origin)), big, accuracy);
        let from_origin = sub(circle.center, frame.origin);
        let z = dot(from_origin, frame.z);
        close3(from_origin, scale(frame.z, z), accuracy);
        close((radius + z * semi_angle.tan()).abs(), circle.radius, accuracy);
    }
    for pair in circles.windows(2) {
        assert!(dot(sub(pair[1].center, pair[0].center), frame.z) >= 0.0);
    }
}

#[test]
fn d1_two_circles() {
    for left in [false, true] {
        for semi_angle in [0.4, -0.4, 1.2, 1e-4] {
            for (origin, accuracy) in [([0.1, 0.2, -0.3], 1e-13), ([1e6, -2e6, 3e6], 1e-8)] {
                let (sphere, cone) = cone_and_sphere(origin, left, semi_angle, 1.0, 0.5, 2.0);
                let SphereCone::Circles(circles) = sphere_cone(&sphere, &cone, 1e-7) else { panic!() };
                assert_eq!(circles.len(), 2);
                assert!(circles[0] != circles[1]);
                check_circles(&sphere, &cone, &circles, accuracy);
            }
        }
    }
}

#[test]
fn d1_tangent() {
    for left in [false, true] {
        for semi_angle in [0.4_f64, -0.4] {
            for (origin, accuracy) in [([0.1, 0.2, -0.3], 1e-13), ([1e6, -2e6, 3e6], 1e-8)] {
                let big = semi_angle.cos() + 0.5 * semi_angle.sin();
                let (sphere, cone) = cone_and_sphere(origin, left, semi_angle, 1.0, 0.5, big);
                let SphereCone::Circles(circles) = sphere_cone(&sphere, &cone, 1e-7) else { panic!() };
                assert_eq!(circles.len(), 1);
                check_circles(&sphere, &cone, &circles, accuracy);
            }
        }
    }
}

#[test]
fn d1_apex_on_the_sphere() {
    for semi_angle in [0.4_f64, -0.4] {
        let apex_height = -1.0 / semi_angle.tan();
        for height in [apex_height - 2.0, apex_height + 2.0] {
            let (sphere, cone) = cone_and_sphere([0.1, 0.2, -0.3], false, semi_angle, 1.0, height, 2.0);
            let SphereCone::CirclesAndPoints(circles, points) = sphere_cone(&sphere, &cone, 1e-7) else { panic!() };
            assert_eq!((circles.len(), points.len()), (1, 1));
            check_circles(&sphere, &cone, &circles, 1e-12);
            close(circles[0].radius, 4.0 * semi_angle.sin().abs() * semi_angle.cos(), 1e-12);
            let Surface::Cone { frame, .. } = cone else { panic!() };
            close3(points[0], add(frame.origin, scale(frame.z, apex_height)), 1e-12);
        }
    }
}

#[test]
fn d1_empty_and_around_the_apex() {
    let (sphere, cone) = cone_and_sphere([0.0; 3], false, 0.4, 1.0, 0.5, 0.3);
    assert_eq!(sphere_cone(&sphere, &cone, 1e-7), SphereCone::Empty);
    assert_eq!(sphere_cone(&cone, &sphere, 1e-7), SphereCone::Empty);

    for (radius, height) in [(0.0, 0.0), (1.0, -1.0 / 0.4_f64.tan())] {
        let (sphere, cone) = cone_and_sphere([1.0, 2.0, 3.0], true, 0.4, radius, height, 2.0);
        let SphereCone::Circles(circles) = sphere_cone(&sphere, &cone, 1e-7) else { panic!() };
        assert_eq!(circles.len(), 2);
        check_circles(&sphere, &cone, &circles, 1e-12);
        for circle in &circles {
            close(circle.radius, 2.0 * 0.4_f64.sin(), 1e-12);
        }
    }
}

// ----------------------------------------------------------------------------------- D2

fn surface_point(surface: &Surface, u: f64, v: f64) -> P3 {
    let round = |frame: &Frame, rho: f64, z: f64| {
        let radial = add(scale(frame.x, u.cos()), scale(frame.y, u.sin()));
        add(frame.origin, add(scale(radial, rho), scale(frame.z, z)))
    };
    match surface {
        Surface::Plane { frame } => add(frame.origin, add(scale(frame.x, u), scale(frame.y, v))),
        Surface::Cylinder { frame, radius } => round(frame, *radius, v),
        Surface::Cone { frame, semi_angle, radius } => {
            round(frame, radius + v * semi_angle.sin(), v * semi_angle.cos())
        }
        _ => panic!("not needed"),
    }
}

/// The outward normal from difference quotients.
fn outward(surface: &Surface, reversed: bool, u: f64, v: f64) -> P3 {
    let h = 1e-5;
    let du = sub(surface_point(surface, u + h, v), surface_point(surface, u - h, v));
    let dv = sub(surface_point(surface, u, v + h), surface_point(surface, u, v - h));
    let normal = unit(cross(du, dv), 0.0).unwrap();
    if reversed { scale(normal, -1.0) } else { normal }
}

const UP: P3 = [0.0, 0.0, 1.0];

/// The plane x = 1, its frame's z along +x (the y axis turned over if left-handed).
fn wall(left: bool) -> Surface {
    let y = if left { [0.0, 0.0, -1.0] } else { UP };
    Surface::Plane { frame: Frame { origin: [1.0, 0.5, 0.0], x: [0.0, 1.0, 0.0], y, z: [1.0, 0.0, 0.0] } }
}

fn level(height: f64) -> Surface {
    Surface::Plane { frame: upright([5.0, 6.0, height], false) }
}

#[test]
fn d2_walls() {
    for left in [false, true] {
        for reversed in [false, true] {
            for height in [-2.0, 0.0, 3.0] {
                for angle in [-0.3_f64, 0.0, 0.1, 1.2] {
                    let face = wall(left);
                    let before = outward(&face, reversed, 0.0, 0.0);
                    let drafted = drafted_surface(&face, reversed, UP, angle, &level(height)).unwrap();
                    let after = outward(&drafted, reversed, 0.3, -0.2);
                    close3(after, add(scale(before, angle.cos()), scale(UP, angle.sin())), 1e-9);

                    let Surface::Plane { frame } = drafted else { panic!() };
                    // The hinge (x = 1, z = height) stays, and so does the distance to it.
                    for y in [-4.0, 7.0] {
                        close(dot(sub([1.0, y, height], frame.origin), after), 0.0, 1e-8);
                    }
                    close3(frame.origin, [frame.origin[0], 0.5, frame.origin[2]], 1e-14);
                    close(norm(sub(frame.origin, [1.0, 0.5, height])), height.abs(), 1e-13);
                    // Still a frame, of the same hand.
                    let hand = if left { -1.0 } else { 1.0 };
                    close(dot(cross(frame.x, frame.y), frame.z), hand, 1e-14);
                    if angle == 0.0 {
                        close3(frame.origin, [1.0, 0.5, 0.0], 1e-14);
                    }
                }
            }
        }
    }
}

#[test]
fn d2_leaning_planes_and_neutral() {
    // Nothing square to anything: the defining equations still hold.
    let frame = tilted([0.4, -1.0, 2.0], true);
    let face = Surface::Plane { frame };
    let neutral_frame = Frame {
        origin: [1.0, 1.0, 0.7],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 0.8, 0.6],
        z: [0.0, -0.6, 0.8],
    };
    let neutral = Surface::Plane { frame: neutral_frame };
    for reversed in [false, true] {
        for angle in [-0.4_f64, 0.05, 0.6] {
            let drafted = drafted_surface(&face, reversed, UP, angle, &neutral).unwrap();
            let after = outward(&drafted, reversed, 0.0, 0.0);
            close(dot(after, UP), angle.sin(), 1e-9);
            let before = outward(&face, reversed, 0.0, 0.0);
            let hinge = cross(before, neutral_frame.z);
            close(dot(after, hinge), 0.0, 1e-9);
            // A point of the hinge, found within the neutral plane.
            let across = cross(neutral_frame.z, hinge);
            let s = dot(before, sub(frame.origin, neutral_frame.origin)) / dot(before, across);
            let on_hinge = add(neutral_frame.origin, scale(across, s));
            let Surface::Plane { frame: result } = drafted else { panic!() };
            close(dot(sub(on_hinge, result.origin), after), 0.0, 1e-8);
        }
        // Drafting to the slope it already has changes nothing.
        let own = dot(outward(&face, reversed, 0.0, 0.0), UP).asin();
        let Some(Surface::Plane { frame: same }) = drafted_surface(&face, reversed, UP, own, &neutral) else { panic!() };
        close3(same.origin, frame.origin, 1e-8);
        close3(same.z, frame.z, 1e-8);
    }
}

#[test]
fn d2_refusals() {
    let face = wall(false);
    let parallel = Surface::Plane { frame: Frame { origin: [4.0, 0.0, 0.0], ..plane_frame(&face) } };
    assert_eq!(drafted_surface(&face, false, UP, 0.1, &parallel), None);

    // The hinge runs along z.
    let side = Surface::Plane {
        frame: Frame { origin: [0.0; 3], x: UP, y: [1.0, 0.0, 0.0], z: [0.0, 1.0, 0.0] },
    };
    assert_eq!(drafted_surface(&face, false, UP, 0.1, &side), None);
    // A pull 0.3 off the hinge: normals can rise by up to 0.3.
    let pull = [0.3_f64.sin(), 0.0, 0.3_f64.cos()];
    assert_eq!(drafted_surface(&face, false, pull, 0.5, &side), None);
    let drafted = drafted_surface(&face, false, pull, 0.2, &side).unwrap();
    close(dot(outward(&drafted, false, 0.0, 0.0), pull), 0.2_f64.sin(), 1e-9);

    let sphere = Surface::Sphere { frame: upright([0.0; 3], false), radius: 1.0 };
    assert_eq!(drafted_surface(&sphere, false, UP, 0.1, &level(0.0)), None);
    assert_eq!(drafted_surface(&Surface::Other, false, UP, 0.1, &level(0.0)), None);
    assert_eq!(drafted_surface(&face, false, UP, 0.1, &sphere), None);

    // An axis along neither, or only one, of the two directions.
    let cylinder = Surface::Cylinder { frame: tilted([0.0; 3], false), radius: 1.0 };
    assert_eq!(drafted_surface(&cylinder, false, UP, 0.1, &level(0.0)), None);
    let cylinder = Surface::Cylinder { frame: upright([0.0; 3], false), radius: 1.0 };
    assert_eq!(drafted_surface(&cylinder, false, UP, 0.1, &side), None);
}

fn plane_frame(surface: &Surface) -> Frame {
    match surface {
        Surface::Plane { frame } => *frame,
        _ => panic!("not a plane"),
    }
}

#[test]
fn d2_cylinders_and_cones() {
    for left in [false, true] {
        let frame = upright([1.0, 2.0, 3.0], left);
        let inputs = [
            (Surface::Cylinder { frame, radius: 2.0 }, 2.0),
            (Surface::Cone { frame, semi_angle: 0.3, radius: 2.0 }, 2.0 + 1.5 * 0.3_f64.tan()),
            (Surface::Cone { frame, semi_angle: -0.3, radius: 2.0 }, 2.0 - 1.5 * 0.3_f64.tan()),
            // The neutral plane beyond the apex.
            (Surface::Cone { frame, semi_angle: -1.2, radius: 2.0 }, 1.5 * 1.2_f64.tan() - 2.0),
        ];
        for (input, rim) in inputs {
            for reversed in [false, true] {
                for pull in [UP, [0.0, 0.0, -1.0]] {
                    for angle in [-0.2_f64, 0.0, 0.2] {
                        let drafted = drafted_surface(&input, reversed, pull, angle, &level(4.5)).unwrap();
                        let (moved, radius) = match drafted {
                            Surface::Cylinder { frame, radius } => {
                                assert_eq!(angle, 0.0);
                                (frame, radius)
                            }
                            Surface::Cone { frame, radius, .. } => {
                                assert!(angle != 0.0);
                                (frame, radius)
                            }
                            _ => panic!(),
                        };
                        assert_eq!(moved, Frame { origin: [1.0, 2.0, 4.5], ..frame });
                        close(radius, rim, 1e-13);
                        for u in [0.0, 1.0, 4.0] {
                            for v in [-0.5, 0.0, 0.5] {
                                let normal = outward(&drafted, reversed, u, v);
                                close(dot(normal, pull), angle.sin(), 1e-8);
                                // Away from the axis or toward it, as the input's.
                                let away = sub(surface_point(&drafted, u, v), moved.origin);
                                let away = [away[0], away[1], 0.0];
                                let outside = reversed == left;
                                assert_eq!(dot(normal, away) > 0.0, outside);
                            }
                        }
                    }
                }
            }
        }
    }
}
