"""Two opposed blades along X, tool opening along Y, mandrel along Z."""

import cadquery as cq
import numpy as np

from .geometry import bore_solid, section_points, surface


def partition(blade, L, H, W, L_start):
    skin = max(blade.Faces(), key=lambda f: f.Area())
    stations = []
    for x in np.linspace(L_start, L - 8, 36):
        pts = section_points(skin, x)
        low, high = pts[np.argmin(pts[:, 2])], pts[np.argmax(pts[:, 2])]
        stations.append(
            np.array(
                [[x, low[1], -W], low, high, [x, high[1], W], [x, H, W], [x, H, -W]]
            )
        )
    stations.append(stations[-1].copy())
    stations[-1][:, 0] = L + 1
    right = np.array(stations)
    left = right[::-1].copy()
    left[:, :, :2] *= -1
    left[:, 4:, 1] = H
    net = np.concatenate((left, right))
    faces = [surface(net[:, [i - 1, i]]) for i in range(6)]
    for row in net[[0, -1]]:
        faces.append(
            cq.Face.makeFromWires(cq.Wire.makePolygon(row.tolist(), close=True))
        )
    solid = cq.Solid.makeSolid(cq.Shell.makeShell(faces))
    return cq.Solid(solid.wrapped.Reversed()) if solid.Volume() < 0 else solid


def build(d, blade, prop):
    t = d.taper
    a = t.length_mm / 2
    b = prop.BoundingBox()
    L = d.diameter_mm / 2 + 8
    H = np.ceil(max(abs(b.ymin), b.ymax)) + 6
    W = np.ceil(max(a, abs(b.zmin), b.zmax)) + 6
    plug = bore_solid(d).fuse(
        cq.Solid.makeCylinder(t.max_diameter_mm / 2 + 1, W - a, (0, 0, -W)),
        cq.Solid.makeCylinder(t.small_mm / 2, W - a, (0, 0, a)),
    )
    stock = cq.Solid.makeBox(2 * L, 2 * H, 2 * W, (-L, -H, -W))
    part = partition(blade, L, H + 2, W + 2, min(10, t.small_mm / 2))

    cavity = stock.cut(prop.fuse(plug))

    # Two opposed blades and the parting surface share half-turn symmetry.
    # Rotate the same cavity half to avoid independently trimmed mating edges.
    top = cavity.intersect(part)
    if len(top.Solids()) != 1 or top.Center().y <= 0:
        raise ValueError("Invalid upper mold cavity")
    bottom = top.rotate((0, 0, 0), (0, 0, 1), 180)
    return [prop, top, bottom, plug], stock.Volume()


def export_mold(d, blade, prop, path):
    if d.blades != 2:
        raise ValueError("Mold requires two opposed blades")
    parts, volume = build(d, blade, prop)
    names = ("Propeller", "Top mold", "Bottom mold", "Hub plug")
    assembly = cq.Assembly(name="Propeller and tooling")
    for name, p, color in zip(
        names,
        parts,
        [(0.12, 0.15, 0.4), (0.85, 0.77, 0.58), (0.94, 0.88, 0.73), (0.65, 0.67, 0.7)],
        strict=True,
    ):
        if len(p.Solids()) != 1 or not p.isValid() or p.Volume() <= 0:
            raise ValueError(f"Invalid {name}")
        assembly.add(p, name=name, color=cq.Color(*color))
    assembly.export(str(path))
    check = cq.importers.importStep(str(path)).solids().vals()
    if (
        len(check) != 4
        or not all(p.isValid() for p in check)
        or not np.allclose(
            sorted(p.Volume() for p in parts),
            sorted(p.Volume() for p in check),
            rtol=1e-4,
        )
        or not np.isclose(sum(p.Volume() for p in check), volume, rtol=5e-4)
    ):
        raise ValueError("Mold STEP round trip or volume check failed")
