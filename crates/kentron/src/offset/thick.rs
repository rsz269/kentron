//! Shells thickened into solids: the solid between a face or shell and its offset.

use crate::error::{Error, Result};
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::math::{Point, Vector};
use crate::topo::kernel::child_of;
use crate::topo::{AnyId, EdgeId, FaceId, Kind, Model, Ref, ShellId, TypedId};

use super::Join;

/// The solid between `shape` (a face, a shell or faces) and its offset by `distance` along
/// its faces' normals (against them for a negative distance), joined as `join` says: the
/// faces, their offsets and, along each free edge, a ruled wall between the edge and its
/// offset, sewn. A closed shell thickens into a solid of two shells, the one inside the
/// other a cavity.
pub fn thick_shell(model: &mut Model, shape: Ref, distance: f64, join: Join) -> Result<Ref> {
    let faces = model.occurrences(&shape, Kind::Face)?;
    if faces.is_empty() {
        return Err(Error::InvalidInput("a thick shell of no faces".into()));
    }
    if distance == 0.0 {
        return Err(Error::InvalidInput("a thick shell of no thickness".into()));
    }
    let shell = if shape.kind() == Kind::Shell {
        shape
    } else {
        let children = faces.iter().map(child_of::<FaceId>).collect::<crate::topo::Result<Vec<_>>>()?;
        Ref::to(model.add_shell(&children)?)
    };
    let moved = super::shape::shape(model, shell, distance, join)?;
    // The free edges of each (used by one face only, and not degenerate), with their faces.
    let free = |model: &Model, s: Ref| -> Result<Vec<(Ref, Ref)>> {
        let mut uses: crate::hashing::FastMap<AnyId, (usize, Ref, Ref)> = Default::default();
        for f in model.occurrences(&s, Kind::Face)? {
            for e in model.face_sides(&f)? {
                let entry = uses.entry(e.id).or_insert((0, e, f));
                entry.0 += 1;
            }
        }
        let mut out: Vec<(Ref, Ref)> = Vec::new();
        for (n, e, f) in uses.into_values() {
            let id = EdgeId::from_any(e.id).expect("an edge");
            if n == 1 && !model.edge(id)?.is_degenerate() {
                out.push((e, f));
            }
        }
        out.sort_by_key(|(e, _)| e.id);
        Ok(out)
    };
    let middle = |model: &Model, e: Ref| -> Option<Point> {
        let (c, (a, b)) = model.placed_curve(&e).ok()??;
        Some(c.point(0.5 * (a + b)))
    };
    let normal = |model: &Model, f: Ref, p: Point| -> Option<Vector> {
        let surface = model.placed_surface(&f).ok()?;
        let (u, v, _) = crate::geometry::extrema::nearest_on_surface(p, &surface, None);
        let (_, du, dv) = surface.d1(u, v);
        let n = du.cross(dv);
        let against = model.outward_against_normal(&f).ok()?;
        (n.length() > 1e-300).then(|| n.normalized() * if against { -1.0 } else { 1.0 })
    };
    let mine = free(model, shell)?;
    let theirs: Vec<(Ref, Point)> = free(model, moved)?.into_iter().filter_map(|(e, _)| Some((e, middle(model, e)?))).collect();
    let mut pieces: Vec<Ref> = faces.clone();
    pieces.extend(model.occurrences(&moved, Kind::Face)?);
    // A ruled wall between each free edge and its offset (the offset edge nearest where the
    // edge's middle moves, run the same way).
    for &(e, f) in &mine {
        let (Some(m), Some(n)) = (middle(model, e), middle(model, e).and_then(|m| normal(model, f, m))) else { continue };
        let target = m + n * distance;
        let Some(&(g, _)) = theirs.iter().min_by(|a, b| a.1.distance(target).total_cmp(&b.1.distance(target))) else { continue };
        let ends = |model: &Model, x: Ref| -> Result<(Point, Point)> {
            let (a, b) = model.placed_ends(&Ref { reversed: false, ..x })?;
            Ok((model.placed_point(&a)?, model.placed_point(&b)?))
        };
        let ((a0, a1), (b0, b1)) = (ends(model, e)?, ends(model, g)?);
        let g = Ref { reversed: a0.distance(b0) + a1.distance(b1) > a0.distance(b1) + a1.distance(b0), ..g };
        let we = crate::make::wire(model, &[Ref { reversed: false, ..e }])?;
        let wg = crate::make::wire(model, &[g])?;
        let wall = crate::loft::loft(model, &[we, wg], &crate::loft::LoftOptions { solid: false, ruled: true, ..Default::default() })?.shape;
        pieces.extend(model.occurrences(&wall, Kind::Face)?);
    }
    // (A closed shell, no free edges: it and its offset bound the solid as they are.)
    let shells = if mine.is_empty() {
        let mut shells = vec![shell];
        shells.extend(model.occurrences(&moved, Kind::Shell)?);
        shells
    } else {
        let size = crate::properties::bounding_box(model, moved).size().length().max(crate::properties::bounding_box(model, shell).size().length());
        let sewn = crate::sew::sew(model, &pieces, &crate::sew::SewOptions { tolerance: 1e-6 * size.max(1.0), ..Default::default() })?;
        model.occurrences(&sewn, Kind::Shell)?
    };
    if shells.is_empty() {
        return Err(Error::Failed("a thick shell whose pieces do not sew".into()));
    }
    // The outermost shell (enclosing the most) facing out, the others (cavities) in.
    let volume_of = |model: &mut Model, s: Ref| -> Result<f64> {
        let solid = Ref::to(model.add_solid(&[child_of::<ShellId>(&s)?])?);
        Ok(crate::properties::volume(model, solid).mass)
    };
    let mut volumes = Vec::with_capacity(shells.len());
    for &s in &shells {
        volumes.push(volume_of(model, s)?);
    }
    let outer = (0..shells.len()).max_by(|&a, &b| volumes[a].abs().total_cmp(&volumes[b].abs())).expect("a shell");
    let mut children = Vec::with_capacity(shells.len());
    for (i, &s) in shells.iter().enumerate() {
        let outwards = i == outer;
        children.push(child_of::<ShellId>(&if (volumes[i] > 0.0) == outwards { s } else { s.flipped() })?);
    }
    Ok(Ref::to(model.add_solid(&children)?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primitives::Cuboid;

    /// A box's top face thickened 2 downwards: the slab under it, walled at its edges.
    #[test]
    fn a_square_thickened_into_a_slab() {
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(0.0, 0.0, 0.0), Point::new(10.0, 6.0, 4.0)).build(&mut model).unwrap();
        let top = model
            .occurrences(&block, Kind::Face)
            .unwrap()
            .into_iter()
            .find(|&f| crate::properties::area(&model, f).center_of_mass.z > 3.9)
            .unwrap();
        let thick = thick_shell(&mut model, top, -2.0, Join::Intersection).unwrap();
        assert!(crate::validity::check(&model, thick).is_valid());
        assert_eq!(model.occurrences(&thick, Kind::Face).unwrap().len(), 6);
        let v = crate::properties::volume(&model, thick).mass;
        assert!((v - 120.0).abs() < 1e-9 * 120.0, "{v}");
    }
}
