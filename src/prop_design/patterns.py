"""Net two-path UD charge and approximate developed twill blanks, all in mm."""

from math import acos, pi, sqrt

import numpy as np
from reportlab.lib.units import mm
from reportlab.pdfgen.canvas import Canvas
from scipy.integrate import trapezoid
from scipy.interpolate import PchipInterpolator

from .geometry import section_points

INK = "#142B40"
TEAL = "#007C80"


def upper_mesh(d, blade):
    """Intersect the untrimmed skin with radial cylinders and unwrap each strip."""
    root, tip = d.flow_mm / 2, d.diameter_mm / 2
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
    # First half of the profile runs from upper trailing edge to nose.
    return strips[:, : strips.shape[1] // 2 + 1]


def upper_area(d, blade):
    mesh = upper_mesh(d, blade)
    a = mesh[:-1, :-1]
    b = mesh[1:, :-1]
    c = mesh[1:, 1:]
    e = mesh[:-1, 1:]
    return np.linalg.norm(np.cross(c - a, e - b), axis=2).sum() / 2


def develop(d, blade):
    # Avoid skinny triangles at the clustered cosine-spaced endpoints.
    grid = []
    for strip in upper_mesh(d, blade)[::2]:
        distance = np.r_[0, np.cumsum(np.linalg.norm(np.diff(strip, axis=0), axis=1))]
        grid.append(
            np.column_stack(
                [
                    np.interp(np.linspace(0, distance[-1], 41), distance, v)
                    for v in strip.T
                ]
            )
        )
    return flatten(np.array(grid))


def flatten(mesh):
    """As-rigid-as-possible development of the open blade skin."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import factorized

    n, m, _ = mesh.shape
    index = np.arange(n * m).reshape(n, m)
    a = index[:-1, :-1].ravel()
    triangles = np.vstack(
        [np.column_stack((a, a + m, a + 1)), np.column_stack((a + m + 1, a + 1, a + m))]
    )
    xyz = mesh.reshape(-1, 3)[triangles]
    u, v = xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]
    length = np.linalg.norm(u, axis=1)
    # Intrinsic triangle coordinates, encoded as complex numbers.
    x = np.sum(u * v, axis=1) / length
    y = np.linalg.norm(np.cross(u, v), axis=1) / length
    local = np.column_stack((np.zeros(len(u)), length, x + 1j * y))
    edges = np.roll(local, -1, axis=1) - local
    weights = (length * y)[:, None] / np.maximum(abs(edges) ** 2, 1e-12)
    start = triangles.ravel()
    end = np.roll(triangles, -1, axis=1).ravel()
    idx = np.arange(len(start))
    diff = coo_matrix(
        (
            np.tile([-1.0, 1.0], len(idx)),
            (idx.repeat(2), np.column_stack((start, end)).ravel()),
        ),
        shape=(len(idx), n * m),
    ).tocsr()[:, 1:]
    rhs = diff.T.multiply(weights.ravel()).tocsr()
    solve = factorized((rhs @ diff).tocsc())
    # The second triangle starts at the opposite corner of each quad.
    rotations = np.repeat(np.array([1, -1], complex), len(a))
    for _ in range(60):
        b = rhs @ (edges * rotations[:, None]).ravel()
        z = solve(b.real) + 1j * solve(b.imag)
        actual = (diff @ z).reshape(edges.shape)
        cross = np.sum(weights * actual * edges.conj(), axis=1)
        rotations = cross / np.maximum(abs(cross), 1e-12)
    if np.any((actual[:, 0].conj() * actual[:, 1]).imag <= 0):
        raise ValueError("Surface development folded over itself")
    sheet = np.r_[0, z].reshape(n, m)
    axis = sheet[-1, m // 2] - sheet[0, m // 2]
    sheet *= axis.conjugate() / abs(axis)
    sheet -= complex(
        (sheet.real.max() + sheet.real.min()) / 2,
        (sheet.imag.max() + sheet.imag.min()) / 2,
    )
    return np.stack((sheet.real, sheet.imag), axis=-1)


def charge(d, rows, blade, skin, ud, data):
    """Two symmetric tangent / arc / tangent routes around the winding."""
    root = d.flow_mm / 2
    t = d.taper
    inner = t.max_diameter_mm / 2 + data["radial_build_mm"]
    route = inner + data["ud_radial_mm"] / 2
    if route >= root:
        raise ValueError("UD path is outside the flow diameter")
    half = sqrt(root**2 - route**2) + route * (pi / 2 - acos(route / root))
    s = np.linspace(0, d.diameter_mm / 2 - root, 241)
    radii = np.array([row["radius_mm"] for row in rows])
    areas = np.array([row["area_mm2"] - row["upper_arc_mm"] * skin for row in rows])
    if min(areas) <= 0:
        raise ValueError("No room for UD at this skin thickness")
    a = PchipInterpolator(radii, areas)(np.clip(s + root, *radii[[0, -1]]))
    # One half of the section in each ply. Normalize to the actual blade volume.
    exposed = data["twill_m2"] * 1e6 / d.blades
    net = blade.Volume() - skin * exposed
    width = a * net / (2 * ud * trapezoid(a, s))
    if net <= 0:
        raise ValueError("No blade stock remaining")
    for row in rows:
        row["ud_width_each_mm"] = np.interp(row["radius_mm"] - root, s, width)
    if "ud_m2" not in data:
        data["ud_m2"] = 2 * (net + 2 * half * data["ud_each_section_mm2"]) / ud / 1e6
        data["estimate_only"] = True
    data["ud_dry_g"] = data["ud_m2"] * d.layup.ud_g_m2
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


def a4_layout(width, height):
    if width <= 277 and height <= 166:
        return False
    if height <= 277 and width <= 166:
        return True
    raise ValueError(
        f"Pattern {width:.1f} x {height:.1f} mm exceeds A4 at 1:1 (277 x 166 mm drawing area)."
    )


def surface_pdf(folder, d, blade, review=False):
    mesh = develop(d, blade)
    boundary = np.concatenate(
        (mesh[:, 0], mesh[-1, 1:], mesh[-2::-1, -1], mesh[0, -2:0:-1])
    )
    turn = a4_layout(*np.ptp(boundary, axis=0))
    c = Canvas(str(folder / "surface-ply.pdf"))
    c.setTitle("Blade surface | 1:1 development")
    page(
        c,
        297,
        210,
        "Blade skin    /    " + ("FIT REVIEW ONLY" if review else "Cut one per blade"),
        f"{d.layup.twill_g_m2:g} gsm twill   /   Upper face only   /   No trim allowance   /   Leading edge at top   /   Lower face UD only",
    )
    c.translate(148.5, 102)
    if turn:
        c.rotate(90)
    outline(c, boundary)
    guide(c)
    nose = mesh[:, mesh.shape[1] // 2]
    for sign in (-1, 1):
        c.line(-9, -9 * sign, 9, 9 * sign)
    label(c, 11, 5, "45 deg", 8)
    label(c, nose[0, 0] + 2, nose[0, 1] + 2, "ROOT", 8, True)
    label(c, nose[-1, 0] - 9, nose[-1, 1] + 2, "TIP", 8, True)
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

    turn = a4_layout(2 * max(y), 2 * max(x))
    w, h = 297, 210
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
        if turn:
            c.rotate(90)
        draw(c)
        c.showPage()
    c.save()
