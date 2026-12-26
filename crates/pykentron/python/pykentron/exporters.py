# Parts of this file are adapted from CadQuery 2.8.0's `occ_impl/exporters/__init__.py` (Copyright (c) CadQuery
# Development Team, Apache-2.0; changed for pykentron). Licence: python/pykentron/cadquery_shim/cadquery/LICENSE.CadQuery.
"""Writing shapes to files (CadQuery's `exporters`): by type or the file's extension."""

from __future__ import annotations

from pathlib import Path
from typing import Optional

from . import _kentron as native
from .shapes import Shape


class ExportTypes:
    STL = "STL"
    STEP = "STEP"
    AMF = "AMF"
    SVG = "SVG"
    TJS = "TJS"
    DXF = "DXF"
    VRML = "VRML"
    VTP = "VTP"
    THREEMF = "3MF"
    BREP = "BREP"
    BIN = "BIN"


def _shape_of(w) -> Shape:
    """The shape of a shape, or a compound of a workplane's stack (pykentron's or
    CadQuery's) or of shapes."""
    from .shapes import Compound

    if isinstance(w, Shape):
        return w
    items = w.vals() if hasattr(w, "vals") else list(w)
    shapes = [o for o in items if isinstance(o, Shape)]
    return shapes[0] if len(shapes) == 1 else Compound.makeCompound(shapes)


def _type_of(fname, exportType) -> str:
    if exportType:
        if exportType.upper() not in vars(ExportTypes).values():
            raise ValueError("Unknown export type")
        return exportType.upper()
    suffix = Path(str(fname)).suffix.lower().lstrip(".")
    # (.binstep: STEP in binary, written as such by the native writer.)
    known = {"step": "STEP", "binstep": "STEP"}
    if suffix in known:
        return known[suffix]
    if suffix.upper() in vars(ExportTypes).values():
        return suffix.upper()
    raise ValueError("Unknown extensions, specify export type explicitly")


# Millimetres per length unit, by CadQuery's names for them.
_MM_PER = {"MM": 1.0, "CM": 10.0, "M": 1e3, "KM": 1e6, "INCH": 25.4, "IN": 25.4, "FT": 304.8, "MI": 1609344.0, "UM": 1e-3, "NM": 1e-6}


def _mm_per(unit: str) -> float:
    try:
        return _MM_PER[unit.upper()]
    except KeyError:
        raise ValueError(f"unknown length unit {unit}") from None


def _in_a_directory(fname: str) -> bool:
    """Whether the directory a file is to be written to exists."""
    return Path(fname).parent.is_dir()


def export(w, fname, exportType: Optional[str] = None, tolerance: float = 0.1, angularTolerance: float = 0.1, unit: str = "MM", outputUnit=None, opt=None, **kwargs) -> None:
    """Writes a shape, or a workplane's shapes, to a file of a type (or the file's
    extension's)."""
    opt = dict(opt or {})
    shape = _shape_of(w)
    kind = _type_of(fname, exportType)
    fname = str(fname)
    # (As CadQuery's writers do, BRep, STEP and STL files in a directory that does not exist
    # are quietly not written.)
    if kind in ("BREP", "BIN", "STEP", "STL") and not _in_a_directory(fname):
        return
    if kind == "BREP":
        shape.exportBrep(fname)
    elif kind == "BIN":
        shape.exportBin(fname)
    elif kind == "STEP":
        # The shape's lengths are in `unit`; the file is written in `outputUnit` (by default
        # the same), declared so.
        out = (outputUnit or unit).upper()
        factor = _mm_per(unit) / _mm_per(out)
        written = shape.scale(factor) if factor != 1.0 else shape
        native.write_step(written.wrapped, fname, Path(fname).stem, unit=out)
    elif kind == "STL":
        ascii = bool(opt.get("ascii", False) or opt.get("ASCII", False) or kwargs.get("ascii", False))
        # (The tolerance relative to each edge's size, as CadQuery's exportStl has it by
        # default.)
        relative = bool(kwargs.get("relative", True))
        native.write_stl(shape.wrapped, fname, tolerance, angularTolerance, ascii, relative)
    elif kind == "SVG":
        from .occ_impl.exporters.svg import getSVG

        with open(fname, "w") as f:
            f.write(getSVG(shape, opt))
    elif kind == "TJS":
        from .occ_impl.exporters.json import JsonMesh

        vertices, triangles = shape.tessellate(tolerance, angularTolerance)
        mesher = JsonMesh()
        for v in vertices:
            mesher.addVertex(v.x, v.y, v.z)
        for t in triangles:
            mesher.addTriangleFace(*t)
        with open(fname, "w") as f:
            f.write(mesher.toJson())
    elif kind == "AMF":
        from .occ_impl.exporters.amf import AmfWriter

        writer = AmfWriter(shape.tessellate(tolerance, angularTolerance))
        with open(fname, "wb") as f:
            writer.writeAmf(f)
    elif kind == "3MF":
        from .occ_impl.exporters.threemf import ThreeMFWriter

        writer = ThreeMFWriter(shape, tolerance, angularTolerance, **opt)
        with open(fname, "wb") as f:
            writer.write3mf(f)
    elif kind == "DXF":
        from .occ_impl.exporters.dxf import exportDXF

        exportDXF(w, fname, **opt)
    elif kind == "VTP":
        # (VTK's XML PolyData: the edges as polylines and the faces as triangles, in one.)
        from .occ_impl.exporters.vtk import _edges, _polydata

        points, lines = _edges(shape, tolerance)
        polys = []
        if shape.Faces():
            face_points, triangles = native.triangulate(shape.wrapped, tolerance, angularTolerance)
            polys = [[len(points) + k for k in t] for t in triangles]
            points = list(points) + list(face_points)
        with open(fname, "w") as f:
            f.write(_polydata(points, lines, polys))
    elif kind == "VRML":
        # (VRML 2.0: the shape's mesh as one indexed face set.)
        points, triangles = native.triangulate(shape.wrapped, tolerance, angularTolerance) if shape.Faces() else ([], [])
        lines = ["#VRML V2.0 utf8", "", "Shape {", "  appearance Appearance { material Material { diffuseColor 0.8 0.8 0.8 } }", "  geometry IndexedFaceSet {", "    solid FALSE", "    coord Coordinate { point ["]
        lines.extend(f"      {p[0]:.9g} {p[1]:.9g} {p[2]:.9g}," for p in points)
        lines.extend(["    ] }", "    coordIndex ["])
        lines.extend(f"      {t[0]}, {t[1]}, {t[2]}, -1," for t in triangles)
        lines.extend(["    ]", "  }", "}"])
        with open(fname, "w") as f:
            f.write("\n".join(lines) + "\n")
    else:
        raise NotImplementedError(f"exporting {kind} files")


def export_assembly(assembly, path, exportType: Optional[str] = None, tolerance: float = 0.1, angularTolerance: float = 0.1) -> None:
    if (exportType or Path(str(path)).suffix.lstrip(".")).upper() in ("GLTF", "GLB"):
        from .occ_impl.exporters.assembly import exportGLTF

        exportGLTF(assembly, str(path), None, tolerance, angularTolerance)
        return
    kind = _type_of(path, exportType)
    if kind == "STEP":
        native.write_step_assembly(str(path), [assembly._step_tree()])
    elif kind in ("BREP", "STL"):
        export(assembly.toCompound(), path, kind, tolerance, angularTolerance)
    else:
        raise NotImplementedError(f"exporting assemblies to {kind} files")
