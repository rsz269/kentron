"""OCP.BRepProj: a wire projected onto a shape, along a direction or from a point."""

from ._placeholder import fallback as _fallback


class BRepProj_Projection:
    """The wires along which a wire, projected onto a shape along a direction (`gp_Dir`) or
    from a point (`gp_Pnt`, conically), meets it: the section of the shape by the surface the
    wire sweeps, joined into wires. Iterated with `More`, `Current` and `Next`."""

    def __init__(self, wire, shape, along):
        from pykentron import _kentron
        from pykentron._cleanroom import projection
        from pykentron.gp import gp_Dir
        from pykentron.shapes import Compound, Shape, Vertex, _edges_to_wires

        source, target = Shape.cast(wire), Shape.cast(shape)

        class Ops:
            @staticmethod
            def box(s):
                b = (s if isinstance(s, Shape) else Shape.cast(s)).BoundingBox()
                return (b.xmin, b.ymin, b.zmin), (b.xmax, b.ymax, b.zmax)

            @staticmethod
            def vertex_points(s):
                return [v.toTuple() for v in (s if isinstance(s, Shape) else Shape.cast(s)).Vertices()]

            @staticmethod
            def edges(s):
                return (s if isinstance(s, Shape) else Shape.cast(s)).Edges()

            @staticmethod
            def moved(s, offset):
                h = s.wrapped if isinstance(s, Shape) else s
                x, y, z = offset
                return _kentron.transformed(h, [[1.0, 0.0, 0.0, x], [0.0, 1.0, 0.0, y], [0.0, 0.0, 1.0, z]])

            @staticmethod
            def extruded(s, vector):
                h = s.wrapped if isinstance(s, Shape) else s
                return _kentron.extrude(h, tuple(vector))

            @staticmethod
            def scaled(s, centre, factor):
                h = s.wrapped if isinstance(s, Shape) else s
                f = float(factor)
                cx, cy, cz = (c * (1.0 - f) for c in centre)
                return _kentron.transformed(h, [[f, 0.0, 0.0, cx], [0.0, f, 0.0, cy], [0.0, 0.0, f, cz]])

            @staticmethod
            def ruled(a, b):
                ha = a.wrapped if isinstance(a, Shape) else a
                hb = b.wrapped if isinstance(b, Shape) else b
                return _kentron.make_loft([_kentron.make_wire([ha]), _kentron.make_wire([hb])], False, True)

            @staticmethod
            def compound(shapes):
                return _kentron.make_compound([x.wrapped if isinstance(x, Shape) else x for x in shapes])

            @staticmethod
            def distance_to_faces(point):
                faces = target.Faces()
                if not faces:
                    return None
                return Vertex.makeVertex(*point).distance(Compound.makeCompound(faces))

            @staticmethod
            def section(sweep):
                h = sweep.wrapped if isinstance(sweep, Shape) else sweep
                return Shape.cast(_kentron.section(h, target.wrapped)).Edges()

            @staticmethod
            def to_wires(edges):
                if not edges:
                    return []
                return [w.wrapped for w in _edges_to_wires(edges, 1e-6)]

        kind = ("direction", (along.X(), along.Y(), along.Z())) if isinstance(along, gp_Dir) else ("point", (along.X(), along.Y(), along.Z()))
        self._wires = projection(Ops, source, target, kind)
        self._at = 0

    def IsDone(self) -> bool:
        return True

    def Init(self) -> None:
        self._at = 0

    def More(self) -> bool:
        return self._at < len(self._wires)

    def Current(self):
        return self._wires[self._at]

    def Next(self) -> None:
        self._at += 1


__getattr__ = _fallback("BRepProj")
