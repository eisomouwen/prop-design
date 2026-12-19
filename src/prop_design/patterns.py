"""Net two-path UD charge and approximate developed twill blanks, all in mm."""

from math import acos, ceil, pi, sqrt

import numpy as np
from reportlab.lib.units import mm
from reportlab.pdfgen.canvas import Canvas
from scipy.integrate import trapezoid
from scipy.interpolate import PchipInterpolator

from .geometry import section_points

INK = "#142B40"
TEAL = "#007C80"


def develop(d, blade):
    """Intersect the untrimmed skin with radial cylinders and unwrap each strip."""
    root, tip = d.hub_mm / 2, d.diameter_mm / 2
    face = max(blade.Faces(), key=lambda f: f.Area())
    radii = np.linspace(root, tip, 121)
    # Underlying surface extends beyond both trim cylinders.
    x = np.linspace(face._geomAdaptor().Value(0, 0).X(), tip, 201)
    points = np.array([section_points(face, s) for s in x])
    rr = np.hypot(points[:, :, 0], points[:, :, 1])
    if np.any(np.diff(rr, axis=0) <= 0) or rr[0].max() > root + 1e-5:
        raise ValueError("Non-monotone radial surface or incomplete root")
    strips = np.array(
        [
            [np.interp(radii, r, coord) for coord in p.T]
            for r, p in zip(rr.T, points.transpose(1, 0, 2))
        ]
    ).transpose(2, 0, 1)
    lengths = np.linalg.norm(np.diff(strips, axis=1), axis=2)
    mid = lengths.shape[1] // 2
    nose = strips[:, mid]
    span = np.r_[0, np.cumsum(np.linalg.norm(np.diff(nose, axis=0), axis=1))]
    # Extra stock for spanwise stretch away from the nose.
    stretch = np.linalg.norm(np.diff(strips, axis=0), axis=2).sum(axis=0).max()
    span *= stretch / span[-1]
    upper = lengths[:, :mid].sum(axis=1)
    lower = lengths[:, mid:].sum(axis=1)
    # A straight seam down the back of the hub between the roots.
    root_line = strips[0]
    opening = np.column_stack(
        (root * np.arctan2(root_line[:, 1], root_line[:, 0]), root_line[:, 2])
    )
    return span, upper, lower, opening


def charge(d, rows, blade, skin, ud, data):
    """Two symmetric tangent / arc / tangent routes around the winding."""
    root = d.hub_mm / 2
    t = d.taper
    inner = t.max_diameter_mm / 2 + data["radial_build_mm"]
    route = (inner + root - skin) / 2
    half = sqrt(root**2 - route**2) + route * (pi / 2 - acos(route / root))
    s = np.linspace(0, d.diameter_mm / 2 - root, 241)
    radii = np.array([row["radius_mm"] for row in rows])
    areas = np.array([row["area_mm2"] - row["perimeter_mm"] * skin for row in rows])
    if min(areas) <= 0:
        raise ValueError("No room for UD at this skin thickness")
    a = PchipInterpolator(radii, areas)(np.clip(s + root, *radii[[0, -1]]))
    # One half of the section in each ply. Normalize to the actual blade volume.
    exposed = sum(
        f.Area()
        for f in blade.Faces()
        if f.geomType() != "CYLINDER" or f.BoundingBox().xmin > root
    )
    net = blade.Volume() - skin * exposed
    width = a * net / (2 * ud * trapezoid(a, s))
    if net <= 0:
        raise ValueError("No blade stock remaining")
    for row in rows:
        row["ud_width_each_mm"] = np.interp(row["radius_mm"] - root, s, width)
    hub_area = data["ud_m2"] * 1e6 / 2 - net / ud
    # Match the blade width at both tangent endpoints with a smooth ramp.
    h = np.linspace(0, half, 161)
    fade = np.clip((half - h) / (0.32 * half), 0, 1)
    fade = fade**2 * (3 - 2 * fade)
    center = width[0] + (hub_area / 2 - width[0] * half) / trapezoid(fade, h)
    if center <= 0:
        raise ValueError("Hub route has insufficient stock")
    q = np.r_[h[:-1], half + s]
    w = np.r_[width[0] + (center - width[0]) * fade[:-1], width]
    x = np.r_[-q[:0:-1], q]
    y = np.r_[w[:0:-1], w] / 2
    data.update(
        ud_plies=2,
        ud_length_mm=2 * q[-1],
        ud_max_width_mm=float(w.max()),
        hub_path_radius_mm=route,
        hub_path_length_mm=2 * half,
        ud_each_m2=trapezoid(2 * y, x) / 1e6,
    )
    return x, y, half


def label(c, x, y, text, size=9, bold=False):
    c.setFont("Helvetica-Bold" if bold else "Helvetica", size / mm)
    c.drawString(x, y, text)


def outline(c, points, close=True):
    path = c.beginPath()
    path.moveTo(*points[0])
    for xy in points[1:]:
        path.lineTo(*xy)
    if close:
        path.close()
    c.drawPath(path)


def page(c, w, h, title, sub):
    c.setPageSize((w * mm, h * mm))
    c.scale(mm, mm)
    c.setFillColor(INK)
    c.setStrokeColor(INK)
    c.setLineWidth(0.25)
    label(c, 12, h - 11, title, 13, True)
    label(c, 12, h - 17, sub, 8)
    c.line(12, 10, 112, 10)
    for x in (12, 112):
        c.line(x, 8, x, 12)
    label(c, 116, 9, "100 mm   /   Print at 100%   /   No scaling", 8, True)


def guide(c):
    c.setStrokeColor(TEAL)
    c.setFillColor(TEAL)
    c.setDash(2, 1)
    c.setLineWidth(0.18)


def surface_pdf(folder, d, blade):
    s, up, lo, opening = develop(d, blade)
    c = Canvas(str(folder / "surface-ply.pdf"))
    c.setTitle("Twill surface ply | full scale")
    pad = 5
    x = np.r_[-pad, s, s[-1] + pad]
    y1 = np.pad(up, 1, mode="edge") + pad
    y2 = -np.pad(lo, 1, mode="edge") - pad
    w = max(297, s[-1] + 70)
    h = max(210, max(y1) - min(y2) + 84)
    page(
        c,
        w,
        h,
        "01    Blade skin   /   Cut one per blade",
        f"{d.layup.twill_g_m2:g} gsm twill   /   Solid cut line includes 5 mm trim   /   Dashed lines are references",
    )
    c.translate((w - s[-1]) / 2, (h - max(y1) - min(y2)) / 2)
    outline(c, list(zip(x, y1)) + list(zip(x[::-1], y2[::-1])))
    guide(c)
    outline(c, list(zip(s, up)) + list(zip(s[::-1], -lo[::-1])))
    c.line(0, 0, s[-1], 0)
    label(c, 2, 2, "Leading edge", 8, True)
    label(c, -21, 0, "ROOT", 8, True)
    label(c, s[-1] + 8, 0, "TIP", 8, True)
    mid = s[-1] / 2
    c.line(mid - 10, -10, mid + 10, 10)
    c.line(mid - 10, 10, mid + 10, -10)
    label(c, mid + 12, -8, "45 deg twill", 8)
    c.resetTransforms()
    c.scale(mm, mm)
    label(
        c,
        12,
        23,
        "Dry fit first. Fold over the nose and trim at the trailing edge, tip and hub. Drape and shear are approximate.",
        9,
    )
    c.showPage()
    t = d.taper
    r = d.hub_mm / 2
    w = max(297, 2 * pi * r + 42, 4 * r + 60)
    h = max(210, t.length_mm + 2 * r + 110)
    page(
        c,
        w,
        h,
        "02    Hub skin   /   Barrel and two ends",
        "Solid outlines are net shapes. Dashed openings show root positions. Slit and trim to fit on the mould.",
    )
    cx = w / 2
    cy = h - 45 - t.length_mm / 2
    c.rect(cx - pi * r, cy - t.length_mm / 2, 2 * pi * r, t.length_mm)
    for i in range(d.blades):
        c.saveState()
        guide(c)
        outline(c, opening + [cx + 2 * pi * r * ((i + 0.5) / d.blades - 0.5), cy])
        c.restoreState()
    label(
        c,
        cx - pi * r,
        cy + t.length_mm / 2 + 4,
        "Cut 1   /   Align weave at 45 deg to long edge",
        9,
        True,
    )
    for i, diam in enumerate([t.max_diameter_mm, t.small_mm]):
        center = cx + (2 * i - 1) * (r + 14)
        z = cy - t.length_mm / 2 - r - 25
        for radius in [r, diam / 2]:
            c.circle(center, z, radius)
        label(c, center - r, z - r - 6, f"Cut 1   /   Bore {diam:.2f} mm", 8, True)
    c.showPage()
    c.save()


def ud_pdf(folder, x, y, half, d):
    # Rotate the long cross-fibre direction onto the page width.
    points = list(zip(y, x)) + list(zip(-y[::-1], x[::-1]))

    def draw(c):
        outline(c, points)
        guide(c)
        for q in (-half, 0, half):
            a = np.interp(q, x, y)
            c.line(-a, q, a, q)
        for k in (-1, 1):
            c.line(0, 0, 0, k * (x[-1] - 5))
            for j in (-1, 1):
                c.line(0, k * (x[-1] - 5), 3 * j, k * (x[-1] - 10))
        label(c, 4, 8, "Fibre direction", 9, True)
        label(c, 4, -8, "Hub centre", 9)

    w, h = 2 * max(y) + 42, 2 * max(x) + 60
    c = Canvas(str(folder / "ud-plies.pdf"))
    c.setTitle("Two continuous UD plies | full scale")
    for name in ("A   /   +Y side", "B   /   -Y side"):
        page(
            c,
            max(w, 297),
            h,
            "UD " + name + f"   /   Cut one   /   {d.layup.tow_length_m:g} m winding",
            f"{d.layup.ud_g_m2:g} gsm   /   {2 * max(x):.1f} mm along fibres   /   {2 * max(y):.1f} mm across   /   Dashed lines mark hub entry, centre and exit",
        )
        c.translate(max(w, 297) / 2, h / 2)
        draw(c)
        c.showPage()
    c.save()
    c = Canvas(str(folder / "ud-a4.pdf"))
    c.setTitle("UD template | A4 tiles | cut twice")
    nx, ny = ceil((2 * max(y) + 4) / 260), ceil((2 * max(x) + 4) / 150)
    for j in range(ny):
        for i in range(nx):
            page(
                c,
                297,
                210,
                f"UD    /    Row {j + 1} of {ny}    /    Column {i + 1} of {nx}    /    Cut twice    /    {d.layup.tow_length_m:g} m winding",
                "Join matching crosses. Keep fibres vertical. Use one continuous ply on each side of the wrap. Dashed lines are guides.",
            )
            c.saveState()
            c.translate(148.5, 102)
            path = c.beginPath()
            path.rect(-135, -80, 270, 160)
            c.clipPath(path, stroke=0)
            c.translate(((nx - 1) / 2 - i) * 260, (j - (ny - 1) / 2) * 150)
            draw(c)
            c.restoreState()
            for px in (18.5, 278.5):
                for py in (27, 177):
                    c.line(px - 3, py, px + 3, py)
                    c.line(px, py - 3, px, py + 3)
            c.showPage()
    c.save()
