"""Planar sections along +X, shaft along +Z. CAD dimensions in mm."""

from math import cos, pi, radians, sin

import cadquery as cq
import numpy as np
from xfoil_c import XFoil

from .foil import shape


def section_wire(radius, row, foil):
    if "xx" in row:
        foil = shape(row["xx"], row["camber"], row.get("gap_ratio"))
    angle = radians(row["pitch_deg"])
    c = row["chord_mm"]
    u = (foil.x - 0.5) * c
    v = foil.y * c
    y = -u * cos(angle) - v * sin(angle)
    z = -u * sin(angle) + v * cos(angle)
    points = [cq.Vector(radius, a, b) for a, b in zip(y, z)]
    nose = int(np.argmin(foil.x))
    edges = [
        cq.Edge.makeSpline(points[: nose + 1]),
        cq.Edge.makeSpline(points[nose:]),
        cq.Edge.makeLine(points[-1], points[0]),
    ]
    wire = cq.Wire.assembleEdges(edges)
    row.update(area_mm2=cq.Face.makeFromWires(wire).Area(), perimeter_mm=wire.Length())
    return wire


def build(d, profile, rows):
    foil = None
    if profile:
        xf = XFoil()
        xf.print = False
        xf.naca(profile)
        xf.repanel()
        foil = xf.airfoil
    root = d.hub_mm / 2
    tip = d.diameter_mm / 2
    t = d.taper
    envelope = (d.hub_length_mm or t.length_mm) / 2
    # Bury the complete root section inside the hub for a boolean union.
    start = section_wire(0, rows[0], foil).BoundingBox()
    width = max(abs(start.ymin), abs(start.ymax))
    if width >= root or max(abs(start.zmin), abs(start.zmax)) >= envelope:
        raise ValueError("Root section too large for hub")
    inset = (root**2 - width**2) ** 0.5 - 0.25
    if inset <= t.max_diameter_mm / 2:
        raise ValueError("Insufficient clearance between root and bore")
    wires = [section_wire(inset, rows[0], foil)]
    for row in rows:
        wire = section_wire(row["radius_mm"], row, foil)
        box = wire.BoundingBox()
        if (
            np.arctan2(max(abs(box.ymin), abs(box.ymax)), row["radius_mm"])
            >= pi / d.blades
        ):
            raise ValueError("Blade exceeds its angular sector")
        wires.append(wire)
    wires.append(section_wire(tip + 1, rows[-1], foil))
    blank = cq.Solid.makeLoft(wires)

    def cylinder(r):
        return cq.Solid.makeCylinder(r, 2 * d.diameter_mm, (0, 0, -d.diameter_mm))

    blade = blank.intersect(cylinder(tip)).cut(cylinder(root))
    hub = cq.Solid.makeCylinder(root, 2 * envelope, (0, 0, -envelope))
    body = hub
    for i in range(d.blades):
        body = body.fuse(blade.rotate((0, 0, 0), (0, 0, 1), 360 * i / d.blades))
    return blade, body.cut(bore_solid(d))


def bore_solid(d, offset=0):
    """Expand the taper and both lands by a constant radial distance."""
    t = d.taper
    half = t.length_mm / 2
    envelope = (d.hub_length_mm or t.length_mm) / 2
    bore = cq.Solid.makeCone(
        t.max_diameter_mm / 2 + offset, t.small_mm / 2 + offset, 2 * half, (0, 0, -half)
    )
    if envelope > half:
        for z, diameter in [(-envelope, t.max_diameter_mm), (half, t.small_mm)]:
            bore = bore.fuse(
                cq.Solid.makeCylinder(diameter / 2 + offset, envelope - half, (0, 0, z))
            )
    return bore


def export_checked(shape, path):
    if len(shape.Solids()) != 1 or not shape.isValid() or shape.Volume() <= 0:
        raise ValueError(f"Invalid solid for {path}")
    shape.exportStep(str(path))
    check = cq.importers.importStep(str(path))
    if (
        check.solids().size() != 1
        or not check.val().isValid()
        or not np.isclose(check.val().Volume(), shape.Volume(), rtol=1e-4)
    ):
        raise ValueError(f"Failed STEP round trip for {path}")
