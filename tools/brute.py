#!/usr/bin/env python3
"""Brute-force references for checking a kernel's results (kentron's or OCCT's).

When kentron and CadQuery disagree, neither is the reference: these compute the answer by
slow, simple means from the operands, so that either result can be judged. All read BRep
files and use OCCT (through OCP, as in CadQuery's environment) only for what is safe to
trust: point classification against a solid's faces and fine meshing. Run with the corpus
venv's Python (it has OCP, numpy and scipy).

Library (import tools/brute.py, or run it):

- `load(path)`, `triangles(shape, deflection)`: a shape and its mesh, face placements
  applied, as an (n, 3, 3) array.
- `Classifier(shape).states(points)`: 'I', 'O' or 'B' for each point.
- `voxelize(shape, lo, hi, h)`: an inside mask on a grid of cubes of side `h`, by the
  parity of crossings along z of a fine mesh (vectorised; millions of voxels in a minute,
  where classifying each takes hours).
- `opening(mask, r, h)`, `closing(mask, r, h)`: the union of balls of radius `r` inside the
  solid (rounding its convex edges, as a fillet does) and its complement's (concave ones).
- `mesh_volume(shape, deflection)`: the volume and area of a fine mesh (thin solids too).
- `monte_carlo_volume(shape, n)`: the volume by random points in the box, with its error.
- `boundary_area(a, b, state, deflection)`: the area of a's boundary lying `state` ('I' or
  'O') with respect to b, from a's mesh (triangles classified at their centroids). The
  area of a union is boundary_area(a, b, 'O') + boundary_area(b, a, 'O'); of an
  intersection, both with 'I'; of a difference a - b, boundary_area(a, b, 'O') +
  boundary_area(b, a, 'I').
- `faces_against(result, operands, op)`: each face of a boolean's result, sampled on a
  lattice of its parameters and classified against the operands: faces where the result
  should not have boundary are flagged (a union's faces inside the other operand, etc.).
- `inside_both(a, b, centre, radius, n)`: points near `centre` inside both solids (do
  shapes said to touch overlap?).
- `polytope_volume(halfspaces)`: the exact volume of {x : A x + b <= 0}.
- `line_volume(inside, solids, box, n, breaks)`: the volume of a solid made of analytic
  primitives (`Cylinder`, `Torus`, `HalfSpace`, `Ball`, `Tube`, each placed anywhere; no
  kernel involved):
  along each line in x the exact length inside (between the points where the lines cross
  the primitives), by the midpoint rule across y and z. `inside` combines the primitives'
  inside masks (a function of their list), so booleans of them, overlap and all, are exact
  along the lines.
- `turned_prism_volume(polygon, z0, z1, rise, theta0, theta1, ...)`: the volume a prism (a
  polygon in xy, z0 <= z <= z1) sweeps turning by theta about the z axis, theta0 to theta1,
  risen by `rise(theta)` (increasing; a screw whose lead may change): no kernel involved, exact
  along each line parallel to the axis (the line meets the prism turned by theta for theta in
  intervals, each holding the prism's heights risen from the interval's start to its end; the
  line holds their union), Gauss-Legendre across the radius between the radii where the
  section's arcs change, the midpoint rule around. Within a radius and heights, if given (a
  rod's cut).
- `turned_prism_held(...)`, `turned_exposed_side(...)`: whether points lie in that solid; the
  area of a side of the prism at the start or end of the motion that no place of it covers.
- `seams(shape, n, smooth)`: how smoothly faces meet across each edge two of them share
  where they meet tangentially (normals within `smooth` radians, 0.01, at the edge's middle), from
  the faces' own surfaces at `n` points along it (each face's point found through its
  pcurve): the most the normals part (tangency, G1), and the most their normal curvatures
  differ across the edge and along it (curvature continuity, G2). Each face's normal and
  curvatures as it faces in the shape.
- `ball_centres(pre, result, r, areas, n)`: for the faces of `result` of the given areas (a
  fillet's), at a grid of points inside each, the distances less `r` from the centre of the
  ball of radius `r` touching the face there to the two nearest faces of `pre`: zero for the
  surface a ball rolling between two faces of `pre` sweeps.
- `wire_offset(wire, distance, n)`: a planar wire's offset with round joins (and ends), as
  the boundary of its points within `distance` (shapely's buffer of the wire sampled `n`
  times an edge): around an open wire, outwards (inwards for a negative distance) from the
  region a closed one bounds. Its length and the number of loops.

CLI:

    brute.py volume SHAPE.brep [N]                 Monte Carlo volume
    brute.py meshed SHAPE.brep [DEFLECTION]        meshed volume and area, finer and finer
    brute.py area union|common|cut A.brep B.brep   boolean's area from the operands' meshes
    brute.py faces union|common|cut R.brep A.brep B.brep   misplaced faces of a result
        (in a union, faces inside an operand or off both; and so on)
    brute.py turned X,Y;X,Y;... Z0 Z1 RISE THETA0 THETA1 [RMAX ZMIN ZMAX]
        turned_prism_volume of the polygon (vertices anticlockwise), RISE a Python expression
        in t (radians), the angles in degrees; with RMAX..ZMAX, also what it cuts from the rod
        r <= RMAX, ZMIN <= z <= ZMAX: the rod's volume less the common part.
    brute.py wire WIRE.brep FRACTION              a wire's offset (round joins) by FRACTION of
        its length (as OCCT's offset tests take it), both ways for a closed wire: length, loops
    brute.py round open|close PRE.brep R.brep... --box=x0,y0,z0,x1,y1,z1 --r=R [--h=H] [--compare=BOX]
        a fillet's rolling-ball reference: the voxels where each result differs from the
        opening (convex edges) or closing (concave) of PRE, the solid before the fillet.
        Only meaningful where every edge compared near is filleted with radius R: limit the
        comparison with --compare=x0,y0,z0,x1,y1,z1 (a box within --box). The box should
        reach R + 2H past it (its sides are a false boundary; voxels within R + H of them
        are not compared).
    brute.py between PRE.brep R.brep... --box=x0,y0,z0,x1,y1,z1 --r=R [--concave=RC] [--h=H]
        the same where convex and concave edges filleted (convex with R, concave with RC,
        R by default) meet, as at a saddle vertex (three of each): no ball rolls everywhere
        there, and the closing then opening of PRE and its opening then closing differ. A
        fillet's corner lies between them: the voxels of each result outside that band.
    brute.py seams SHAPE.brep [N] [--smooth=RAD] [--near=x,y,z,d]
        the smooth edges' tangency and curvature jumps ([`seams`]), edge by edge, worst
        first: those whose faces' normals part by less than RAD (0.01) at their middles;
        only edges within d of x, y, z if given
    brute.py centres PRE.brep R.brep --r=R --faces=A1,A2,... [--n=NU,NV]
        a fillet face's own check: at points of a grid strictly inside each face of R whose
        area is one of A1, A2, ... (to 0.05), the ball of radius R touching the face there
        (its centre at R along the normal, on whichever side puts it nearer R from PRE's
        faces), and its centre's distances to the two nearest faces of PRE, less R: both
        zero where the face is the surface a ball of radius R rolling between those two
        faces sweeps; a third face nearer shows as one more negative.
    brute.py holds PRE.brep R.brep... --box=x0,y0,z0,x1,y1,z1 --r=R [--h=H]
        a fillet whose corners are left to the kernel (as where a round of the edge is
        tighter than the ball, which no ball of radius R rolls round touching both faces):
        whatever it does there, every ball of radius R inside PRE stays inside it. The
        voxels of the opening of PRE each result leaves out, and of each result outside PRE.
"""
import sys

import numpy as np


def load(path):
    from OCP.BRep import BRep_Builder
    from OCP.BRepTools import BRepTools
    from OCP.TopoDS import TopoDS_Shape

    shape = TopoDS_Shape()
    if not BRepTools.Read_s(shape, str(path), BRep_Builder()):
        raise ValueError(f"cannot read {path}")
    return shape


def faces(shape):
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    out, e = [], TopExp_Explorer(shape, TopAbs_FACE)
    while e.More():
        out.append(TopoDS.Face_s(e.Current()))
        e.Next()
    return out


def triangles(shape, deflection=1e-3, angular=0.1):
    """The shape's mesh as an (n, 3, 3) array of triangles, faces' placements applied."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.TopAbs import TopAbs_REVERSED
    from OCP.TopLoc import TopLoc_Location

    BRepMesh_IncrementalMesh(shape, deflection, False, angular, True)
    out = []
    for f in faces(shape):
        loc = TopLoc_Location()
        tri = BRep_Tool.Triangulation_s(f, loc)
        if tri is None:
            raise ValueError("a face was not meshed")
        t = loc.Transformation()
        nodes = [tri.Node(i).Transformed(t) for i in range(1, tri.NbNodes() + 1)]
        p = np.array([[q.X(), q.Y(), q.Z()] for q in nodes])
        idx = np.array([tri.Triangle(k).Get() for k in range(1, tri.NbTriangles() + 1)]) - 1
        # (Wound as the face is used: a reversed face's triangles turned, so that they all
        # face out of a solid.)
        if f.Orientation() == TopAbs_REVERSED:
            idx = idx[:, ::-1]
        out.append(p[idx])
    return np.concatenate(out) if out else np.zeros((0, 3, 3))


def bounding_box(shape):
    from OCP.Bnd import Bnd_Box
    from OCP.BRepBndLib import BRepBndLib

    box = Bnd_Box()
    BRepBndLib.Add_s(shape, box)
    v = box.Get()
    return np.array(v[:3]), np.array(v[3:])


class Classifier:
    """Points against a solid: 'I' inside, 'O' outside, 'B' on its boundary (within tol)."""

    def __init__(self, shape, tol=1e-7):
        from OCP.BRepClass3d import BRepClass3d_SolidClassifier

        self.c, self.tol = BRepClass3d_SolidClassifier(shape), tol

    def state(self, p):
        from OCP.gp import gp_Pnt

        self.c.Perform(gp_Pnt(*map(float, p)), self.tol)
        return "IOB"[int(self.c.State())] if int(self.c.State()) < 3 else "?"

    def states(self, points):
        return [self.state(p) for p in points]


def axes(lo, hi, h):
    """Voxel centres along each axis (nudged off round values, so that rays miss mesh edges)."""
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    n = np.maximum(np.round((hi - lo) / h).astype(int), 1)
    return [lo[i] + (np.arange(n[i]) + 0.5) * h + 1.2345678e-7 * (i + 1) for i in range(3)]


def voxelize(shape, lo, hi, h, deflection=None):
    """Inside mask on the grid `axes(lo, hi, h)`, by ray parity along z through a mesh."""
    tris = triangles(shape, deflection or min(1e-3, 0.05 * h))
    xs, ys, zs = axes(lo, hi, h)
    hits = {}
    for (x0, y0, z0), (x1, y1, z1), (x2, y2, z2) in tris:
        i0, i1 = np.searchsorted(xs, min(x0, x1, x2)), np.searchsorted(xs, max(x0, x1, x2))
        j0, j1 = np.searchsorted(ys, min(y0, y1, y2)), np.searchsorted(ys, max(y0, y1, y2))
        if i0 >= i1 or j0 >= j1:
            continue
        d = (y1 - y2) * (x0 - x2) + (x2 - x1) * (y0 - y2)
        if d == 0:
            continue
        gx, gy = np.meshgrid(xs[i0:i1], ys[j0:j1], indexing="ij")
        a = ((y1 - y2) * (gx - x2) + (x2 - x1) * (gy - y2)) / d
        b = ((y2 - y0) * (gx - x2) + (x0 - x2) * (gy - y2)) / d
        c = 1 - a - b
        m = (a >= 0) & (b >= 0) & (c >= 0)
        z = a * z0 + b * z1 + c * z2
        for ii, jj, zz in zip(*np.nonzero(m), z[m]):
            hits.setdefault((i0 + ii, j0 + jj), []).append(zz)
    mask = np.zeros((len(xs), len(ys), len(zs)), bool)
    for (i, j), found in hits.items():
        found = np.sort(found)
        # (A ray through an edge two triangles share counts it once.)
        found = found[np.concatenate([[True], np.diff(found) > 1e-9])]
        mask[i, j] = np.searchsorted(found, zs) % 2 == 1
    return mask


def opening(mask, r, h):
    """The union of the balls of radius r within the solid: its convex edges rounded."""
    from scipy.ndimage import distance_transform_edt as edt

    centres = edt(mask, sampling=h) >= r
    return edt(~centres, sampling=h) <= r


def closing(mask, r, h):
    """The complement of the union of balls of radius r outside it: concave edges rounded."""
    return ~opening(~mask, r, h)


def mesh_volume(shape, deflection=1e-4):
    """The volume a fine mesh of the shape encloses (signed tetrahedra from the origin), and
    its area; good for thin solids, where random points would hardly ever land inside. The
    mesh lies within `deflection` of the faces: the error is about that times the area."""
    t = triangles(shape, deflection)
    volume = float(np.einsum("ij,ij->i", t[:, 0], np.cross(t[:, 1], t[:, 2])).sum() / 6.0)
    area = float(0.5 * np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1).sum())
    return volume, area


def monte_carlo_volume(shape, n=200_000, seed=1):
    lo, hi = bounding_box(shape)
    lo, hi = lo - 0.01 * (hi - lo), hi + 0.01 * (hi - lo)
    rng = np.random.default_rng(seed)
    c = Classifier(shape)
    inside = sum(c.state(lo + rng.random(3) * (hi - lo)) == "I" for _ in range(n))
    box = float(np.prod(hi - lo))
    f = inside / n
    return box * f, box * np.sqrt(f * (1 - f) / n)


def subdivided(tris, size):
    """Triangles split in four until no edge is longer than `size`."""
    out = []
    while len(tris):
        longest = np.max(np.linalg.norm(tris - np.roll(tris, 1, axis=1), axis=2), axis=1)
        out.append(tris[longest <= size])
        t = tris[longest > size]
        a, b, c = t[:, 0], t[:, 1], t[:, 2]
        ab, bc, ca = (a + b) / 2, (b + c) / 2, (c + a) / 2
        tris = np.concatenate([np.stack(x, axis=1) for x in ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))]) if len(t) else t
    return np.concatenate(out)


def boundary_area(a, b, state, deflection=1e-4, near=None, size=None):
    """Area of a's boundary lying `state` ('I' or 'O') against b, from a's mesh.

    Triangles near b (within its box, or `near`, a box (lo, hi)) are split to edges no
    longer than `size` (by default a five-hundredth of b's box across) and classified at
    their centroids; the others are outside b. The error is about `size` times the length
    of where b crosses a's boundary."""
    tris = triangles(a, deflection)
    blo, bhi = near if near is not None else bounding_box(b)
    size = size or 2e-3 * float(np.linalg.norm(bhi - blo))
    tlo, thi = tris.min(axis=1), tris.max(axis=1)
    hit = np.all(thi >= blo, axis=1) & np.all(tlo <= bhi, axis=1)
    tris = np.concatenate([tris[~hit], subdivided(tris[hit], size)])
    areas = 0.5 * np.linalg.norm(np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0]), axis=1)
    tlo, thi = tris.min(axis=1), tris.max(axis=1)
    candidates = np.all(thi >= blo, axis=1) & np.all(tlo <= bhi, axis=1)
    states = np.full(len(tris), "O")
    c = Classifier(b)
    for k in np.nonzero(candidates)[0]:
        states[k] = c.state(tris[k].mean(axis=0))
    return float(areas[states == state].sum())


def boolean_area(op, a, b, deflection=1e-4):
    if op == "union":
        return boundary_area(a, b, "O", deflection) + boundary_area(b, a, "O", deflection)
    if op == "common":
        return boundary_area(a, b, "I", deflection) + boundary_area(b, a, "I", deflection)
    if op == "cut":
        return boundary_area(a, b, "O", deflection) + boundary_area(b, a, "I", deflection)
    raise ValueError(op)


# Where a boolean's result may have boundary: (state against a, state against b) of its
# faces' points, for each operation.
ALLOWED = {
    "union": {("B", "O"), ("O", "B"), ("B", "B")},
    "common": {("B", "I"), ("I", "B"), ("B", "B")},
    "cut": {("B", "O"), ("I", "B"), ("B", "B")},
}


def faces_against(result, a, b, op, n=8):
    """For each face of `result`: its area, the counts of (state against a, against b) of
    points on an n by n lattice of its parameters within it, and whether a quarter or more
    of them lie where the operation leaves no boundary."""
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.BRepGProp import BRepGProp
    from OCP.BRepTopAdaptor import BRepTopAdaptor_FClass2d
    from OCP.GProp import GProp_GProps
    from OCP.gp import gp_Pnt2d

    ca, cb = Classifier(a, 1e-6), Classifier(b, 1e-6)
    out = []
    for f in faces(result):
        g = GProp_GProps()
        BRepGProp.SurfaceProperties_s(f, g)
        s, fc = BRepAdaptor_Surface(f), BRepTopAdaptor_FClass2d(f, 1e-9)
        u0, u1, v0, v1 = s.FirstUParameter(), s.LastUParameter(), s.FirstVParameter(), s.LastVParameter()
        counts = {}
        for i in range(1, n):
            for j in range(1, n):
                uv = gp_Pnt2d(u0 + (u1 - u0) * i / n, v0 + (v1 - v0) * j / n)
                if int(fc.Perform(uv)) != 0:
                    continue
                p = s.Value(uv.X(), uv.Y())
                key = (ca.state((p.X(), p.Y(), p.Z())), cb.state((p.X(), p.Y(), p.Z())))
                counts[key] = counts.get(key, 0) + 1
        # (Misplaced where a quarter of its points are: a point or two classified off a
        # free-form face, by its tolerance, is not.)
        total = sum(counts.values())
        bad = total > 0 and sum(v for k, v in counts.items() if k not in ALLOWED[op]) >= 0.25 * total
        out.append((g.Mass(), counts, bad))
    return out


def inside_both(a, b, centre, radius, n=2000, seed=1):
    """Random points within `radius` of `centre` inside both solids."""
    rng = np.random.default_rng(seed)
    ca, cb = Classifier(a), Classifier(b)
    found = []
    for _ in range(n):
        d = rng.normal(size=3)
        p = np.asarray(centre) + d / np.linalg.norm(d) * radius * rng.random() ** (1 / 3)
        if ca.state(p) == "I" and cb.state(p) == "I":
            found.append(p)
    return found


def polytope_volume(halfspaces):
    """Exact volume of {x : A x + b <= 0}, rows [A | b] (bounded, with an interior)."""
    from scipy.optimize import linprog
    from scipy.spatial import ConvexHull, HalfspaceIntersection

    hs = np.asarray(halfspaces, float)
    norms = np.linalg.norm(hs[:, :3], axis=1)
    # The Chebyshev centre, an interior point.
    res = linprog([0, 0, 0, -1], A_ub=np.hstack([hs[:, :3], norms[:, None]]), b_ub=-hs[:, 3], bounds=[(None, None)] * 3 + [(0, None)])
    return ConvexHull(HalfspaceIntersection(hs, res.x[:3]).intersections).volume


class Cylinder:
    """A solid cylinder of `radius` about the line through `centre` along y, from y = y0 to
    y = y1 (along x or z with `axis`='x' or 'z': y0 and y1 are then x or z)."""

    def __init__(self, centre, radius, y0=-np.inf, y1=np.inf, axis="y"):
        self.c, self.r, self.y0, self.y1, self.axis = np.asarray(centre, float), radius, min(y0, y1), max(y0, y1), axis

    def _local(self, x, y, z):
        # (The coordinate along the axis, and those across it from the axis.)
        dx, dy, dz = x - self.c[0], y - self.c[1], z - self.c[2]
        return {"y": (y, dx, dz), "x": (x, dy, dz), "z": (z, dx, dy)}[self.axis]

    def inside(self, x, y, z):
        along, p, q = self._local(x, y, z)
        return (p * p + q * q < self.r * self.r) & (along > self.y0) & (along < self.y1)

    def x_crossings(self, y, z):
        if self.axis == "x":
            return [np.full_like(y, self.y0), np.full_like(y, self.y1)]
        q = z - self.c[2] if self.axis == "y" else y - self.c[1]
        w = np.sqrt(np.maximum(self.r * self.r - q * q, 0.0))
        return [self.c[0] - w, self.c[0] + w]


class Torus:
    """A solid torus about the line through `centre` along z: centre circle of radius
    `major`, tube radius `minor`."""

    def __init__(self, centre, major, minor):
        self.c, self.R, self.r = np.asarray(centre, float), major, minor

    def inside(self, x, y, z):
        rho = np.hypot(x - self.c[0], y - self.c[1])
        return (rho - self.R) ** 2 + (z - self.c[2]) ** 2 < self.r * self.r

    def x_crossings(self, y, z):
        dz, dy = z - self.c[2], y - self.c[1]
        w = np.sqrt(np.maximum(self.r * self.r - dz * dz, 0.0))
        inner, outer = (np.sqrt(np.maximum((self.R + s * w) ** 2 - dy * dy, 0.0)) for s in (-1, 1))
        return [self.c[0] + s * d for s in (-1, 1) for d in (inner, outer)]


class HalfSpace:
    """The points p with (p - point) . normal < 0."""

    def __init__(self, point, normal):
        self.p, self.n = np.asarray(point, float), np.asarray(normal, float)

    def inside(self, x, y, z):
        return (x - self.p[0]) * self.n[0] + (y - self.p[1]) * self.n[1] + (z - self.p[2]) * self.n[2] < 0

    def x_crossings(self, y, z):
        if self.n[0] == 0:
            return []
        return [self.p[0] - ((y - self.p[1]) * self.n[1] + (z - self.p[2]) * self.n[2]) / self.n[0]]


class Ball:
    """A solid ball of `radius` about `centre`."""

    def __init__(self, centre, radius):
        self.c, self.r = np.asarray(centre, float), radius

    def inside(self, x, y, z):
        return (x - self.c[0]) ** 2 + (y - self.c[1]) ** 2 + (z - self.c[2]) ** 2 < self.r * self.r

    def x_crossings(self, y, z):
        w = np.sqrt(np.maximum(self.r * self.r - (y - self.c[1]) ** 2 - (z - self.c[2]) ** 2, 0.0))
        return [self.c[0] - w, self.c[0] + w]


class Tube:
    """A solid cylinder of `radius` about the segment from `a` to `b` (any direction), its ends
    flat, square to it."""

    def __init__(self, a, b, radius):
        self.a, self.b, self.r = np.asarray(a, float), np.asarray(b, float), radius
        self.d = self.b - self.a
        self.dd = self.d @ self.d

    def inside(self, x, y, z):
        p = np.stack([x - self.a[0], y - self.a[1], z - self.a[2]])
        s = np.tensordot(self.d, p, axes=1) / self.dd
        q = p - np.multiply.outer(self.d, s)
        return ((q * q).sum(axis=0) < self.r * self.r) & (s > 0) & (s < 1)

    def x_crossings(self, y, z):
        # Along the line (x, y, z) in x: |w - (w.d/dd) d|^2 = r^2 with w = p - a, a quadratic in
        # x; and the ends' planes (p - a).d = 0, (p - b).d = 0. (A cut where there is none is
        # harmless: lengths are counted by the midpoints' masks.)
        d, dd = self.d, self.dd
        wy, wz = y - self.a[1], z - self.a[2]
        # w - (w.d/dd) d = e wx + g: e from w's x part, g from its y and z.
        e = np.array([1.0, 0.0, 0.0]) - d * (d[0] / dd)
        g = np.stack([np.zeros_like(wy), wy, wz]) - np.multiply.outer(d, (d[1] * wy + d[2] * wz) / dd)
        A = e @ e
        B = 2 * np.tensordot(e, g, axes=1)
        C = (g * g).sum(axis=0) - self.r * self.r
        disc = np.maximum(B * B - 4 * A * C, 0.0)
        cuts = []
        if A > 1e-300:
            for sgn in (-1, 1):
                cuts.append(self.a[0] + (-B + sgn * np.sqrt(disc)) / (2 * A))
        if abs(d[0]) > 1e-300:
            for end in (self.a, self.b):
                cuts.append(end[0] - (d[1] * (y - end[1]) + d[2] * (z - end[2])) / d[0])
        return cuts


def line_volume(inside, solids, box, n=(2400, 1200), breaks=((), ())):
    """The volume of the region `inside(masks)` (masks: each of `solids`' inside masks) within
    `box` ((x0, y0, z0), (x1, y1, z1)): along each line in x the exact length inside, by the
    midpoint rule across y and z (`n` lines each way, in stretches between `breaks`, the
    heights in y and in z where the lengths jump: the primitives' flat ends, say)."""
    (x0, y0, z0), (x1, y1, z1) = box

    def nodes(lo, hi, count, cuts):
        b = sorted({lo, hi, *(c for c in cuts if lo < c < hi)})
        out = []
        for a, c in zip(b, b[1:]):
            k = max(4, round(count * (c - a) / (hi - lo)))
            h = (c - a) / k
            out += [(a + h * (i + 0.5), h) for i in range(k)]
        return np.array(out)

    ys, zs = nodes(y0, y1, n[0], breaks[0]), nodes(z0, z1, n[1], breaks[1])
    total = 0.0
    for y, hy in ys:
        z, hz = zs[:, 0], zs[:, 1]
        yy = np.full_like(z, y)
        cuts = [np.full_like(z, x0), np.full_like(z, x1)]
        for s in solids:
            cuts += s.x_crossings(yy, z)
        xs = np.sort(np.clip(np.array(cuts), x0, x1), axis=0)
        mid, length = 0.5 * (xs[1:] + xs[:-1]), xs[1:] - xs[:-1]
        shape = mid.shape
        flat = (mid.ravel(), np.broadcast_to(yy, shape).ravel(), np.broadcast_to(z, shape).ravel())
        mask = inside([s.inside(*flat) for s in solids]).reshape(shape)
        total += float(((length * mask).sum(axis=0) * hz).sum() * hy)
    return total


def section_arcs(polygon, r):
    """The angles a in [-pi, pi] at which (r cos a, r sin a) lies inside the polygon, as intervals
    between the points where the circle of radius r crosses its sides."""
    P = np.asarray(polygon, float)
    cuts = [-np.pi, np.pi]
    for a, b in zip(P, np.roll(P, -1, axis=0)):
        d = b - a
        A, B, C = d @ d, 2 * a @ d, a @ a - r * r
        disc = B * B - 4 * A * C
        if disc < 0:
            continue
        for s in ((-B - np.sqrt(disc)) / (2 * A), (-B + np.sqrt(disc)) / (2 * A)):
            if 0 <= s <= 1:
                q = a + s * d
                cuts.append(np.arctan2(q[1], q[0]))
    cuts = np.sort(cuts)
    out = []
    for lo, hi in zip(cuts, cuts[1:]):
        m = 0.5 * (lo + hi)
        if hi - lo > 1e-15 and _in_polygon(P, r * np.cos(m), r * np.sin(m)):
            if out and abs(out[-1][1] - lo) < 1e-15:
                out[-1][1] = hi
            else:
                out.append([lo, hi])
    return out


def _in_polygon(P, x, y):
    inside = False
    for a, b in zip(P, np.roll(P, -1, axis=0)):
        if (a[1] > y) != (b[1] > y) and x < a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1]):
            inside = not inside
    return inside


def union_length(lo, hi, clip=None):
    """Per row, the length of the union of the intervals [lo, hi] (empty where lo >= hi), within
    `clip` (lo, hi) if given."""
    if clip is not None:
        lo, hi = np.maximum(lo, clip[0]), np.minimum(hi, clip[1])
    empty = ~(hi > lo)
    lo, hi = np.where(empty, -np.inf, lo), np.where(empty, -np.inf, hi)
    o = np.argsort(lo, axis=1)
    lo, hi = np.take_along_axis(lo, o, 1), np.take_along_axis(hi, o, 1)
    total, reach = np.zeros(lo.shape[0]), np.full(lo.shape[0], -np.inf)
    for j in range(lo.shape[1]):
        ok = np.isfinite(hi[:, j])
        start = np.maximum(lo[:, j], reach)
        total += np.where(ok & (hi[:, j] > start), hi[:, j] - np.where(ok, start, 0.0), 0.0)
        reach = np.where(ok, np.maximum(reach, hi[:, j]), reach)
    return total


def _turned_intervals(polygon, r, phi, z0, z1, rise, theta0, theta1):
    """At radius r, for each angle of `phi`, the heights each turn of each of the section's arcs
    holds (lo, hi as (len(phi), m) arrays; empty ones lo = inf, hi = -inf)."""
    los, his = [], []
    kmin = int(np.floor((theta0 - np.pi) / (2 * np.pi))) - 1
    kmax = int(np.ceil((theta1 + 3 * np.pi) / (2 * np.pi))) + 1
    for alo, ahi in section_arcs(polygon, r):
        for k in range(kmin, kmax + 1):
            ta = np.clip(phi - ahi + 2 * np.pi * k, theta0, theta1)
            tb = np.clip(phi - alo + 2 * np.pi * k, theta0, theta1)
            valid = tb > ta
            los.append(np.where(valid, rise(ta) + z0, np.inf))
            his.append(np.where(valid, rise(tb) + z1, -np.inf))
    if not los:
        return np.full((len(phi), 1), np.inf), np.full((len(phi), 1), -np.inf)
    return np.array(los).T, np.array(his).T


def turned_prism_volume(polygon, z0, z1, rise, theta0, theta1, rbreaks=(), nr=64, nphi=20000, rclip=None, zclip=None):
    """The volume the prism (polygon in xy, z0 <= z <= z1) sweeps turning by theta about the z
    axis from theta0 to theta1 (radians) while risen rise(theta) (increasing, vectorised): along
    each line parallel to the axis the union of the heights it holds, exactly; across the radius
    Gauss-Legendre (nr nodes) between `rbreaks`, the radii where the section's arcs change (its
    vertices' and its sides' nearest points'), on r = a + (b - a)(1 - cos pi s)/2 (the arcs' ends
    move as the square root of the distance from a break); around, the midpoint rule (nphi).
    Within r <= rclip and zclip = (lo, hi) if given."""
    rmax = max(np.hypot(*v) for v in polygon)
    rtop = rmax if rclip is None else min(rmax, rclip)
    b = sorted({0.0, rtop, *(c for c in rbreaks if 0 < c < rtop)})
    x, w = np.polynomial.legendre.leggauss(nr)
    phi = (np.arange(nphi) + 0.5) / nphi * 2 * np.pi
    total = 0.0
    for ra, rb in zip(b, b[1:]):
        for xi, wi in zip(x, w):
            s = 0.5 * (xi + 1)
            r = ra + (rb - ra) * 0.5 * (1 - np.cos(np.pi * s))
            dr = (rb - ra) * 0.25 * np.pi * np.sin(np.pi * s) * wi
            lo, hi = _turned_intervals(polygon, r, phi, z0, z1, rise, theta0, theta1)
            total += dr * r * union_length(lo, hi, zclip).mean() * 2 * np.pi
    return total


def turned_prism_held(polygon, z0, z1, rise, theta0, theta1, points):
    """Whether each point lies inside turned_prism_volume's solid (strictly within its line's
    heights)."""
    out = np.zeros(len(points), bool)
    for i, (px, py, pz) in enumerate(points):
        lo, hi = _turned_intervals(polygon, np.hypot(px, py), np.array([np.arctan2(py, px)]), z0, z1, rise, theta0, theta1)
        out[i] = bool(((lo[0] < pz) & (pz < hi[0])).any())
    return out


def turned_exposed_side(polygon, z0, z1, rise, theta0, theta1, theta, a, b, n=8000, offset=1e-9):
    """The area of the prism's side over its polygon's edge a -> b (the outside on its right),
    placed at turn `theta` (the motion's start or end), that no place of the motion covers:
    along each of n lines up the side (midpoint rule across it), just outside it, the side's
    heights less the union of those its line holds, exactly."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = b - a
    out = np.array([d[1], -d[0]]) / np.hypot(*d)
    c, s = np.cos(theta), np.sin(theta)
    side = (rise(theta) + z0, rise(theta) + z1)
    total = 0.0
    for u in (np.arange(n) + 0.5) / n:
        q = a + u * d + offset * out
        x, y = c * q[0] - s * q[1], s * q[0] + c * q[1]
        lo, hi = _turned_intervals(polygon, np.hypot(x, y), np.array([np.arctan2(y, x)]), z0, z1, rise, theta0, theta1)
        both = union_length(np.append(lo, side[0])[None, :], np.append(hi, side[1])[None, :])[0]
        total += both - union_length(lo, hi)[0]
    return np.hypot(*d) * total / n


def wire_points(wire, n=2000):
    """The wire's points in order, `n` along each edge, as 2D coordinates in the plane that
    fits them best; whether it is closed; and the plane (a point and two axes: a 3D point p
    is at (p - point) @ axes.T)."""
    from OCP.BRepAdaptor import BRepAdaptor_Curve
    from OCP.BRepTools import BRepTools_WireExplorer
    from OCP.TopAbs import TopAbs_REVERSED, TopAbs_WIRE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    e = TopExp_Explorer(wire, TopAbs_WIRE)
    w = TopoDS.Wire_s(e.Current())
    pts = []
    it = BRepTools_WireExplorer(w)
    while it.More():
        edge = it.Current()
        c = BRepAdaptor_Curve(edge)
        ts = np.linspace(c.FirstParameter(), c.LastParameter(), n)
        if edge.Orientation() == TopAbs_REVERSED:
            ts = ts[::-1]
        q = [c.Value(t) for t in ts]
        pts.extend([(p.X(), p.Y(), p.Z()) for p in q][0 if not pts else 1:])
        it.Next()
    pts = np.array(pts)
    closed = np.linalg.norm(pts[0] - pts[-1]) < 1e-6 * np.ptp(pts, axis=0).max()
    # The plane: the points' best fit.
    c = pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts - c, full_matrices=False)
    uv = (pts - c) @ vt[:2].T
    return uv, closed, (c, vt[:2])


def wire_offset_loops(wire, distance, n=2000):
    """The loops bounding a planar wire's offset with round joins: each an array of points,
    as 2D coordinates in the plane wire_points gives."""
    from shapely.geometry import LineString, Polygon

    uv, closed, _ = wire_points(wire, n)
    base = Polygon(uv) if closed else LineString(uv)
    if not closed:
        distance = abs(distance)
    region = base.buffer(distance, quad_segs=512)
    polys = list(region.geoms) if hasattr(region, "geoms") else ([region] if not region.is_empty else [])
    return [np.array(r.coords) for p in polys for r in [p.exterior, *p.interiors]]


def wire_offset(wire, distance, n=2000):
    """The length and number of loops of a planar wire's offset with round joins."""
    loops = wire_offset_loops(wire, distance, n)
    return sum(np.linalg.norm(np.diff(loop, axis=0), axis=1).sum() for loop in loops), len(loops)


def _face_frame(face, uv):
    """A face's point, outward normal and principal curvatures with their directions at
    `uv` (curvatures positive where the face bends away from its normal, as a ball's)."""
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.BRepLProp import BRepLProp_SLProps
    from OCP.TopAbs import TopAbs_REVERSED
    from OCP.gp import gp_Dir

    props = BRepLProp_SLProps(BRepAdaptor_Surface(face), uv[0], uv[1], 2, 1e-9)
    if not props.IsNormalDefined():
        return None
    p, n = props.Value(), props.Normal()
    sign = -1.0 if face.Orientation() == TopAbs_REVERSED else 1.0
    normal = sign * np.array([n.X(), n.Y(), n.Z()])
    if not props.IsCurvatureDefined():
        return np.array([p.X(), p.Y(), p.Z()]), normal, None
    d1, d2 = gp_Dir(), gp_Dir()
    props.CurvatureDirections(d1, d2)
    # (OCCT's curvatures are positive bending towards its normal: against the outward one,
    # a ball's are negative.)
    k = (-sign * props.MaxCurvature(), np.array([d1.X(), d1.Y(), d1.Z()]), -sign * props.MinCurvature(), np.array([d2.X(), d2.Y(), d2.Z()]))
    return np.array([p.X(), p.Y(), p.Z()]), normal, k


def _normal_curvature(k, d):
    """The normal curvature in the unit tangent direction `d` from principal curvatures
    and directions (Euler's formula)."""
    k1, e1, k2, e2 = k
    c, s = float(np.dot(d, e1)), float(np.dot(d, e2))
    return (k1 * c * c + k2 * s * s) / max(c * c + s * s, 1e-300)


def seams(shape, n=24, smooth=1e-2, near=None):
    """For each edge two faces of `shape` share and meet tangentially across (their normals
    within `smooth` radians at its middle): (edge index, its middle, the most the faces'
    normals part along it in radians, the most their normal curvatures differ across the
    edge, and along it), worst curvature jump first. Points at `n` parameters strictly
    inside the edge, each face's taken through its pcurve. `near` = (point, distance)
    keeps only edges whose middle lies that near."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepAdaptor import BRepAdaptor_Curve
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
    from OCP.TopExp import TopExp
    from OCP.TopoDS import TopoDS
    from OCP.TopTools import TopTools_IndexedDataMapOfShapeListOfShape

    ancestors = TopTools_IndexedDataMapOfShapeListOfShape()
    TopExp.MapShapesAndAncestors_s(shape, TopAbs_EDGE, TopAbs_FACE, ancestors)
    rows = []
    for i in range(1, ancestors.Extent() + 1):
        edge = TopoDS.Edge_s(ancestors.FindKey(i))
        if BRep_Tool.Degenerated_s(edge):
            continue
        faces = []
        for f in ancestors.FindFromIndex(i):
            if not any(f.IsSame(g) for g in faces):
                faces.append(f)
        if len(faces) != 2:
            continue
        faces = [TopoDS.Face_s(f) for f in faces]
        curve = BRepAdaptor_Curve(edge)
        t0, t1 = curve.FirstParameter(), curve.LastParameter()
        mid = curve.Value(0.5 * (t0 + t1))
        middle = np.array([mid.X(), mid.Y(), mid.Z()])
        if near is not None and np.linalg.norm(middle - np.asarray(near[0])) > near[1]:
            continue

        def frames(t):
            out = []
            for f in faces:
                pc = BRep_Tool.CurveOnSurface_s(edge, f, 0.0, 0.0)
                if pc is None:
                    return None
                uv = pc.Value(t)
                fr = _face_frame(f, (uv.X(), uv.Y()))
                if fr is None:
                    return None
                out.append(fr)
            return out

        at_mid = frames(0.5 * (t0 + t1))
        if at_mid is None or np.dot(at_mid[0][1], at_mid[1][1]) < np.cos(smooth):
            continue
        angle = across = along = 0.0
        for k in range(1, n + 1):
            t = t0 + (t1 - t0) * k / (n + 1)
            fr = frames(t)
            if fr is None:
                continue
            (_, n0, k0), (_, n1, k1) = fr
            angle = max(angle, float(np.arccos(np.clip(np.dot(n0, n1), -1.0, 1.0))))
            if k0 is None or k1 is None:
                continue
            d = curve.DN(t, 1)
            tangent = np.array([d.X(), d.Y(), d.Z()])
            tangent -= np.dot(tangent, n0) * n0
            tangent /= np.linalg.norm(tangent)
            cross = np.cross(n0, tangent)
            along = max(along, abs(_normal_curvature(k0, tangent) - _normal_curvature(k1, tangent)))
            across = max(across, abs(_normal_curvature(k0, cross) - _normal_curvature(k1, cross)))
        rows.append((i, middle, angle, across, along))
    rows.sort(key=lambda r: -max(r[3], r[4]))
    return rows


def ball_centres(pre, result, r, areas, n=(9, 7)):
    """For each face of `result` whose area is within 0.05 of one of `areas`: its area and
    rows (along its second parameter) of, at each point of an `n` grid strictly inside its
    parameter box that lies on the face, the distances less `r` from the centre of the ball
    of radius `r` touching the face there (along its normal, to the side where the centre's
    second nearest face of `pre` is nearer `r`) to the two nearest faces of `pre` (None off
    the face)."""
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
    from OCP.BRepClass import BRepClass_FaceClassifier
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    from OCP.TopAbs import TopAbs_IN
    from OCP.gp import gp_Pnt, gp_Pnt2d

    supports = faces(pre)

    def nearest(c):
        v = BRepBuilderAPI_MakeVertex(gp_Pnt(*c)).Vertex()
        return sorted(BRepExtrema_DistShapeShape(v, f).Value() for f in supports)[:2]

    out = []
    for face in faces(result):
        props = GProp_GProps()
        BRepGProp.SurfaceProperties_s(face, props)
        if not any(abs(props.Mass() - a) < 0.05 for a in areas):
            continue
        s = BRepAdaptor_Surface(face)
        us = np.linspace(s.FirstUParameter(), s.LastUParameter(), n[0] + 2)[1:-1]
        vs = np.linspace(s.FirstVParameter(), s.LastVParameter(), n[1] + 2)[1:-1]
        rows = []
        for v in vs:
            row = []
            for u in us:
                frame = _face_frame(face, (u, v))
                if frame is None or BRepClass_FaceClassifier(face, gp_Pnt2d(u, v), 1e-7).State() != TopAbs_IN:
                    row.append(None)
                    continue
                p, normal, _ = frame
                found = [[d - r for d in nearest(p + side * r * normal)] for side in (1.0, -1.0)]
                row.append(min(found, key=lambda d: abs(d[1])))
            rows.append(row)
        out.append((props.Mass(), rows))
    return out


def _centres(argv):
    args = [a for a in argv if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    n = tuple(int(x) for x in opts.get("n", "9,7").split(","))
    areas = [float(a) for a in opts["faces"].split(",")]
    for area, rows in ball_centres(load(args[0]), load(args[1]), float(opts["r"]), areas, n):
        print(f"face of area {area:.6g}: nearest two faces of PRE from the ball's centre, less R")
        for row in rows:
            print("  " + " ".join("      --      " if d is None else f"{d[0]:+.4f}/{d[1]:+.4f}" for d in row))
        both = [abs(x) for row in rows for d in row if d is not None for x in d]
        second = [abs(d[1]) for row in rows for d in row if d is not None]
        print(f"  the second nearest off R by at most {max(second):.2e} ({len(second)} points), either by {max(both):.2e}")


def _seams(argv):
    args = [a for a in argv if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    near = None
    if "near" in opts:
        x, y, z, d = (float(v) for v in opts["near"].split(","))
        near = ((x, y, z), d)
    rows = seams(load(args[0]), int(args[1]) if len(args) > 1 else 24, float(opts.get("smooth", 1e-2)), near=near)
    for i, middle, angle, across, along in rows:
        m = ", ".join(f"{c:.4g}" for c in middle)
        print(f"edge {i} at ({m}): normals part {angle:.2e} rad; curvature jumps across {across:.3e}, along {along:.3e}")
    if rows:
        print(f"{len(rows)} smooth edges: normals part at most {max(r[2] for r in rows):.2e} rad, curvature jumps at most {max(max(r[3], r[4]) for r in rows):.3e}")


def _round(argv):
    kind, pre, results = argv[0], argv[1], [a for a in argv[2:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    box = np.array([float(x) for x in opts["box"].split(",")])
    r, h = float(opts["r"]), float(opts.get("h", 0.04))
    from scipy.ndimage import distance_transform_edt as edt

    lo, hi = box[:3], box[3:]
    reference = (opening if kind == "open" else closing)(voxelize(load(pre), lo, hi, h), r, h)
    xs, ys, zs = axes(lo, hi, h)
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    # (Away from the box's sides by r and a voxel, and from the reference's boundary by more
    # than a voxel and a half, where voxelization alone differs.)
    m = (X > lo[0] + r + h) & (X < hi[0] - r - h) & (Y > lo[1] + r + h) & (Y < hi[1] - r - h) & (Z > lo[2] + r + h) & (Z < hi[2] - r - h)
    if "compare" in opts:
        c = np.array([float(x) for x in opts["compare"].split(",")])
        m &= (X > c[0]) & (Y > c[1]) & (Z > c[2]) & (X < c[3]) & (Y < c[4]) & (Z < c[5])
    m &= np.where(reference, edt(reference, sampling=h), edt(~reference, sampling=h)) >= 1.5 * h
    print(f"compared {int(m.sum())} voxels of {h}")
    for path in results:
        v = voxelize(load(path), lo, hi, h)
        extra, missing = (v & ~reference & m).sum() * h**3, (~v & reference & m).sum() * h**3
        wrong = (v != reference) & m
        where = ""
        if wrong.any():
            idx = np.argwhere(wrong)
            where = " around " + ", ".join(f"{a[int(k)]:.3f}" for a, k in zip((xs, ys, zs), idx.mean(axis=0)))
        print(f"{path}: wrong {int(wrong.sum())} voxels, material extra {extra:.4g}, missing {missing:.4g}{where}")


def _between(argv):
    pre, results = argv[0], [a for a in argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    box = np.array([float(x) for x in opts["box"].split(",")])
    r, h = float(opts["r"]), float(opts.get("h", 0.04))
    rc = float(opts.get("concave", r))
    from scipy.ndimage import distance_transform_edt as edt

    lo, hi = box[:3], box[3:]
    solid = voxelize(load(pre), lo, hi, h)
    a, b = opening(closing(solid, rc, h), r, h), closing(opening(solid, r, h), rc, h)
    both, either = a & b, a | b
    xs, ys, zs = axes(lo, hi, h)
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    reach = max(r, rc) + h
    m = (X > lo[0] + reach) & (X < hi[0] - reach) & (Y > lo[1] + reach) & (Y < hi[1] - reach) & (Z > lo[2] + reach) & (Z < hi[2] - reach)
    # (Away from both bounds of the band by more than a voxel and a half, where voxelization
    # alone differs.)
    near = lambda s: np.where(s, edt(s, sampling=h), edt(~s, sampling=h)) < 1.5 * h
    m &= ~near(both) & ~near(either)
    print(f"compared {int(m.sum())} voxels of {h}; the band between the two orders {((either & ~both) & m).sum() * h**3:.4g}")
    for path in results:
        v = voxelize(load(path), lo, hi, h)
        extra, missing = (v & ~either & m), (~v & both & m)
        where = ""
        if (extra | missing).any():
            idx = np.argwhere(extra | missing)
            where = " around " + ", ".join(f"{a[int(k)]:.3f}" for a, k in zip((xs, ys, zs), idx.mean(axis=0)))
        print(f"{path}: outside the band: material extra {extra.sum() * h**3:.4g}, missing {missing.sum() * h**3:.4g}{where}")


def _holds(argv):
    pre, results = argv[0], [a for a in argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    box = np.array([float(x) for x in opts["box"].split(",")])
    r, h = float(opts["r"]), float(opts.get("h", 0.04))
    from scipy.ndimage import distance_transform_edt as edt

    lo, hi = box[:3], box[3:]
    solid = voxelize(load(pre), lo, hi, h)
    held = opening(solid, r, h)
    xs, ys, zs = axes(lo, hi, h)
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    m = (X > lo[0] + r + h) & (X < hi[0] - r - h) & (Y > lo[1] + r + h) & (Y < hi[1] - r - h) & (Z > lo[2] + r + h) & (Z < hi[2] - r - h)
    # (Away from the bounds by more than a voxel and a half, where voxelization alone differs.)
    near = lambda s: np.where(s, edt(s, sampling=h), edt(~s, sampling=h)) < 1.5 * h
    m &= ~near(held) & ~near(solid)
    print(f"compared {int(m.sum())} voxels of {h}; between the opening and the solid {((solid & ~held) & m).sum() * h**3:.4g}")
    for path in results:
        v = voxelize(load(path), lo, hi, h)
        missing, extra = (~v & held & m), (v & ~solid & m)
        where = ""
        if (extra | missing).any():
            idx = np.argwhere(extra | missing)
            where = " around " + ", ".join(f"{a[int(k)]:.3f}" for a, k in zip((xs, ys, zs), idx.mean(axis=0)))
        print(f"{path}: the opening's material missing {missing.sum() * h**3:.4g}, outside the solid {extra.sum() * h**3:.4g}{where}")


def main(argv):
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return
    cmd, rest = argv[0], argv[1:]
    if cmd == "meshed":
        for d in (1e-3, 1e-4, float(rest[1]) if len(rest) > 1 else 2e-5):
            v, a = mesh_volume(load(rest[0]), d)
            print(f"deflection {d:g}: volume {v:.6g} area {a:.6g}")
    elif cmd == "volume":
        v, e = monte_carlo_volume(load(rest[0]), int(rest[1]) if len(rest) > 1 else 200_000)
        print(f"volume {v:.6g} ± {e:.2g}")
    elif cmd == "area":
        print(f"area {boolean_area(rest[0], load(rest[1]), load(rest[2])):.6g}")
    elif cmd == "faces":
        op, r, a, b = rest[0], load(rest[1]), load(rest[2]), load(rest[3])
        rows = faces_against(r, a, b, op)
        for i, (area, counts, bad) in enumerate(rows):
            if bad:
                print(f"face {i}: area {area:.5g} states {counts}  <-- misplaced")
        print(f"{sum(b for *_, b in rows)} of {len(rows)} faces misplaced, area {sum(a for a, _, b in rows if b):.5g}")
    elif cmd == "round":
        _round(rest)
    elif cmd == "between":
        _between(rest)
    elif cmd == "holds":
        _holds(rest)
    elif cmd == "turned":
        polygon = [tuple(map(float, v.split(","))) for v in rest[0].split(";")]
        z0, z1 = float(rest[1]), float(rest[2])
        rise = eval("lambda t: " + rest[3], {"np": np, "pi": np.pi})
        t0, t1 = np.radians(float(rest[4])), np.radians(float(rest[5]))
        # (The breaks: the vertices' radii and the sides' nearest points to the axis.)
        breaks = {np.hypot(*v) for v in polygon}
        for a, b in zip(polygon, polygon[1:] + polygon[:1]):
            a, b = np.array(a), np.array(b)
            s = np.clip(-(a @ (b - a)) / ((b - a) @ (b - a)), 0, 1)
            breaks.add(np.hypot(*(a + s * (b - a))))
        for nr, nphi in ((32, 20000), (64, 60000), (96, 120000)):
            v = turned_prism_volume(polygon, z0, z1, rise, t0, t1, breaks, nr, nphi)
            line = f"nodes {nr} x {nphi}: volume {v:.10g}"
            if len(rest) > 6:
                rmax, zlo, zhi = map(float, rest[6:9])
                common = turned_prism_volume(polygon, z0, z1, rise, t0, t1, breaks, nr, nphi, rclip=rmax, zclip=(zlo, zhi))
                line += f", cut from the rod {np.pi * rmax * rmax * (zhi - zlo) - common:.10g}"
            print(line, flush=True)
    elif cmd == "seams":
        _seams(rest)
    elif cmd == "centres":
        _centres(rest)
    elif cmd == "wire":
        from OCP.GProp import GProp_GProps
        from OCP.BRepGProp import BRepGProp

        w = load(rest[0])
        props = GProp_GProps()
        BRepGProp.LinearProperties_s(w, props)
        d = props.Mass() * float(rest[1])
        for sign in ((1, -1) if wire_points(w, 2)[1] else (1,)):
            length, loops = wire_offset(w, sign * d)
            print(f"distance {sign * d:.6g}: length {length:.6g}, {loops} loop(s)")
    else:
        raise SystemExit(f"unknown command {cmd}")


if __name__ == "__main__":
    main(sys.argv[1:])
