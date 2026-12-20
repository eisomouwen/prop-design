"""Planar sections along +X, shaft along +Z. CAD dimensions in mm."""

from math import cos, pi, radians, sin

import cadquery as cq
import numpy as np
from xfoil_c import XFoil

from .foil import shape


def coordinates(row, foil):
    if "xx" in row:
        foil = shape(row["xx"], row["camber"], row.get("gap_ratio"))
    angle = radians(row["pitch_deg"])
    c = row["chord_mm"]
    u = (foil.x - 0.5) * c
    v = foil.y * c
    y = -u * cos(angle) - v * sin(angle)
    z = -u * sin(angle) + v * cos(angle)
    return np.column_stack((y, z))


def surface(net):
    """Clamped cubic control net with a linear option for the trailing edge."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    from OCP.Geom import Geom_BSplineSurface
    from OCP.gp import gp_Pnt
    from OCP.TColgp import TColgp_Array2OfPnt
    from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal

    def axis(n):
        degree = min(3, n - 1)
        size = n - degree + 1
        knots = TColStd_Array1OfReal(1, size)
        mult = TColStd_Array1OfInteger(1, size)
        for k in range(1, size + 1):
            knots.SetValue(k, float(k - 1))
            mult.SetValue(k, degree + 1 if k in (1, size) else 1)
        return knots, mult, degree

    nu, nv = net.shape[:2]
    poles = TColgp_Array2OfPnt(1, nu, 1, nv)
    for i, j in np.ndindex(nu, nv):
        poles.SetValue(i + 1, j + 1, gp_Pnt(*net[i, j]))
    u, mu, du = axis(nu)
    v, mv, dv = axis(nv)
    spline = Geom_BSplineSurface(poles, u, v, mu, mv, du, dv)
    return cq.Face(BRepBuilderAPI_MakeFace(spline, 1e-7).Face())


def control_net(d, rows, foil=None):
    root, tip = d.flow_mm / 2, d.diameter_mm / 2
    r = np.array([row["radius_mm"] for row in rows])
    sections = np.array([coordinates(row, foil) for row in rows])
    # Extrapolate the last slope instead of flattening the last half panel.
    end = sections[-1] + (sections[-1] - sections[-2]) * (tip + 1 - r[-1]) / (
        r[-1] - r[-2]
    )
    # Preserve positive trailing-edge gap and a non-collapsed tip.
    if np.ptp(end[:, 0]) < 0.45 * np.ptp(sections[-1, :, 0]):
        end = sections[-1]
    width = np.max(abs(sections[0, :, 0]))
    if width >= root:
        raise ValueError("Blade root exceeds hub diameter")
    # Carry the inner foil unchanged through the dry region. The extra
    # stations keep the covered section constant without scaling its height.
    inset = np.sqrt(root**2 - width**2) - 0.25
    r = np.r_[0.0, inset * 0.5, inset * 0.85, inset, r, tip + 1]
    sections = np.concatenate(([sections[0]] * 4, sections, [end]))
    for i, row in enumerate(rows, 4):
        if np.arctan2(np.max(abs(sections[i, :, 0])), r[i]) >= pi / d.blades:
            raise ValueError("Blade exceeds its angular sector")
    return np.concatenate(
        (np.broadcast_to(r[:, None, None], sections.shape[:2] + (1,)), sections), axis=2
    )


def build_blade(d, profile, rows):
    foil = None
    if profile:
        xf = XFoil()
        xf.print = False
        xf.naca(profile)
        xf.repanel()
        foil = xf.airfoil
    root, tip = d.flow_mm / 2, d.diameter_mm / 2
    net = control_net(d, rows, foil)
    skin = surface(net)
    back = surface(net[:, [0, -1]])
    faces = [skin, back]
    for x in net[[0, -1], 0, 0]:
        edges = [
            e
            for face in (skin, back)
            for e in face.Edges()
            if abs(e.Center().x - x) < 1e-6
        ]
        faces.append(cq.Face.makeFromWires(cq.Wire.assembleEdges(edges)))
    blank = cq.Solid.makeSolid(cq.Shell.makeShell(faces))
    if blank.Volume() < 0:
        blank = cq.Solid(blank.wrapped.Reversed())
    if not blank.isValid():
        raise ValueError("Invalid blade surface")
    # Sample the actual CAD surface for laminate development.
    for row in rows:
        section = section_points(skin, row["radius_mm"])
        y, z = section[:, 1:].T
        row.update(
            area_mm2=abs(y @ np.roll(z, 1) - z @ np.roll(y, 1)) / 2,
            upper_arc_mm=np.linalg.norm(
                np.diff(section[: len(section) // 2 + 1], axis=0), axis=1
            ).sum(),
            perimeter_mm=np.linalg.norm(np.diff(section, axis=0), axis=1).sum()
            + np.linalg.norm(section[-1] - section[0]),
        )

    def cylinder(r):
        return cq.Solid.makeCylinder(r, 2 * d.diameter_mm, (0, 0, -d.diameter_mm))

    extended = blank.intersect(cylinder(tip))
    return extended.cut(cylinder(root)), extended


def root_bounds(d, blade):
    # End of the covered constant-section continuation, at the cap edge.
    contact = [
        f.BoundingBox()
        for f in blade.Faces()
        if f.geomType() == "CYLINDER" and f.BoundingBox().xmax <= d.flow_mm / 2 + 1e-4
    ]
    if not contact:
        raise ValueError("Cannot locate blade attachment on the hub")
    return min(b.zmin for b in contact), max(b.zmax for b in contact)


def assemble(d, blade, extended, data):
    lo, hi = root_bounds(d, blade)
    envelope = d.taper.length_mm / 2
    if max(-lo, hi) > envelope + 1e-6:
        raise ValueError(
            f"Hub too short: inner foil spans {hi - lo:.3f} mm (Z {lo:.3f} to {hi:.3f} mm), hub spans {2 * envelope:.3f} mm. No axial scaling applied."
        )
    if data["carbon_large_mm"] >= d.flow_mm:
        raise ValueError("Carbon hub exceeds the cap diameter")
    hub = bore_solid(d, data["radial_build_mm"] + data["ud_radial_mm"])
    blade = extended.cut(hub)
    if len(blade.Solids()) != 1 or blade.BoundingBox().xmin < 1e-5:
        raise ValueError("Inner foil extends beyond the available carbon hub")
    body = hub
    for i in range(d.blades):
        body = body.fuse(blade.rotate((0, 0, 0), (0, 0, 1), 360 * i / d.blades))
    if d.root_fillet_mm:
        nominal = body
        body = blend_roots(d, blade, data)
        added = accurate_volume(body) - accurate_volume(nominal)
        if added <= 0:
            raise ValueError("Root blend did not add material")
        data["fillet_mm3"] = added
    return blade, body.cut(bore_solid(d))


def accurate_volume(solid):
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps

    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(solid.wrapped, props, 1e-6)
    return props.Mass()


def blend_roots(d, blade, data):
    # Allow the rolling ball to travel beyond the end faces before trimming.
    radius = d.root_fillet_mm
    large, small = data["carbon_large_mm"] / 2, data["carbon_small_mm"] / 2
    length = d.taper.length_mm
    extra = 5 * radius
    delta = (large - small) * extra / length
    if large + extra >= d.flow_mm / 2:
        raise ValueError("Insufficient covered span for root blend")
    body = cq.Solid.makeCone(
        large + delta, small - delta, length + 2 * extra, (0, 0, -length / 2 - extra)
    ).rotate((0, 0, 0), (0, 0, 1), 180 / d.blades)
    for i in range(d.blades):
        body = body.fuse(blade.rotate((0, 0, 0), (0, 0, 1), 360 * i / d.blades))
    body = body.Solids()[0]
    cone = next(f for f in body.Faces() if f.geomType() == "CONE")
    edges = [e for e in cone.Edges() if e.geomType() == "BSPLINE"]
    body = body.fillet(radius, edges)
    for sign in (-1, 1):
        body = body.cut(
            cq.Solid.makeCylinder(
                large + extra, extra + 1, (0, 0, sign * length / 2), (0, 0, sign)
            )
        )
    return body


def bore_solid(d, offset=0):
    """Single cone over the full hub length, with no cylindrical lands."""
    t = d.taper
    return cq.Solid.makeCone(
        t.max_diameter_mm / 2 + offset,
        t.small_mm / 2 + offset,
        t.length_mm,
        (0, 0, -t.length_mm / 2),
    )


def section_points(face, x):
    from OCP.BRep import BRep_Tool
    from scipy.optimize import brentq

    spline = BRep_Tool.Surface_s(face.wrapped)
    u0, u1, v0, v1 = spline.Bounds()
    u = brentq(lambda p: spline.Value(p, v0).X() - x, u0, u1)
    return np.array([spline.Value(u, v).Coord() for v in np.linspace(v0, v1, 321)])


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
