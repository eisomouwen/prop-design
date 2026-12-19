"""Distributed loads and profile screening after Wytse de Vries."""

import numpy as np
from scipy.interpolate import CubicSpline


def forces(lift, angle, drag_ratio=0.02):
    drag = abs(lift) * drag_ratio
    return (
        lift * np.cos(angle) - drag * np.sin(angle),
        lift * np.sin(angle) + drag * np.cos(angle),
    )


def bending(r, fa, ft, angle):
    """Match the original midpoint sums and local frame. Inputs m, N/m, rad."""
    mid = (r[1:] + r[:-1]) / 2
    dr = np.diff(r)
    axial, tangent, phi = CubicSpline(r, [fa, ft, angle], axis=1)(mid)

    def integrate(load):
        return np.cumsum((load * dr)[::-1])[::-1]

    va, vt = integrate(axial), integrate(tangent)
    ma, mt = 1000 * integrate(va), 1000 * integrate(vt)
    c, s = np.cos(phi), np.sin(phi)
    fields = {
        "Va": va,
        "Vt": vt,
        "Ma": ma,
        "Mt": mt,
        "Vx": va * s - vt * c,
        "Vy": va * c + vt * s,
        "Mx": ma * c + mt * s,
        "My": ma * s - mt * c,
    }
    result = {}
    for key, values in fields.items():
        result[key] = CubicSpline(mid, values)(r)
        result[key][-1] = 0
    return result


def distribution(d, line):
    r = np.linspace(d.flow_mm / 2000, d.diameter_mm / 2000, 200)
    fa, ft = forces(line["lift"], line["angle"])
    speed, lift, angle, fa, ft = CubicSpline(
        line["r"], [line["speed"], line["lift"], line["angle"], fa, ft], axis=1
    )(r)
    return dict(
        r=r,
        speed=speed,
        lift=lift,
        angle=angle,
        fa=fa,
        ft=ft,
        **bending(r, fa, ft, angle),
    )


def read_database(path):
    names = ("Re", "XX", "M", "CL", "CD", "CP_min", "kx", "ky")
    with open(path, encoding="utf-8-sig") as f:
        header = f.readline().strip().split(",")
        db = np.loadtxt(
            f, delimiter=",", usecols=[header.index(k) for k in names], ndmin=2
        ).T
    db = dict(zip(names, db))
    if (
        not len(db["Re"])
        or any(not np.isfinite(db[k]).all() for k in names)
        or any(np.any(db[k] <= 0) for k in ("Re", "XX", "CD", "kx", "ky"))
    ):
        raise ValueError("Invalid database values")
    return {k: db[k].copy() for k in names}


def stresses(chord_mm, xx, kx, ky, mx, my):
    """Section moduli from unit-chord inertias, moments in N mm."""
    return mx * 0.5 * xx * kx / chord_mm**3, my * 0.6 * ky / chord_mm**3


def select(d, db, loads):
    """Average up to ten feasible rows by L/D. Explicitly mark empty sets."""
    r = loads["r"]
    start = r[0] / r[-1] + 0.05
    upper = np.interp(
        r / r[-1], [start, max(0.5, start + 0.001)], [d.root_chord_mm, d.max_chord_mm]
    )
    ratio = db["CL"] / db["CD"]
    result = {
        k: np.full(len(r), np.nan) for k in (*db, "chord", "tension_x", "tension_y")
    }
    count = np.zeros(len(r), dtype=int)
    for i, v in enumerate(loads["speed"]):
        chord = db["Re"] * d.viscosity_m2_s / v
        mm = 1000 * chord
        sx, sy = stresses(
            mm, db["XX"], db["kx"], db["ky"], loads["Mx"][i], loads["My"][i]
        )
        q = 0.5 * d.rho * v * v
        lift = q * chord * db["CL"]
        target = abs(loads["lift"][i])
        indices = np.flatnonzero(
            (db["CP_min"] > -d.pressure_margin_pa / q)
            & (abs(sx) < d.stress_x_mpa)
            & (abs(sy) < d.stress_y_mpa)
            & (mm > d.min_chord_mm)
            & (mm < upper[i])
            & (mm * db["XX"] > d.min_thickness_mm)
            & (lift > 0.9 * target)
            & (lift < 1.1 * target)
        )
        count[i] = indices.size
        if indices.size:
            top = indices[np.argsort(-ratio[indices], kind="stable")[:10]]
            for k, values in dict(db, chord=chord, tension_x=sx, tension_y=sy).items():
                result[k][i] = values[top].mean()
    return dict(count=count, **result)
