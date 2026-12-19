"""Single-point OpenProp to variable-section blade pipeline."""

from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d

from .foil import analyze, inertia, shape
from .openprop import solve
from .profiles import bending, distribution, forces, read_database, select, stresses


def optimize(d, database=None):
    line = solve(d)
    loads = distribution(d, line)
    opt = select(
        d, read_database(database or Path(__file__).with_name("grid.csv")), loads
    )
    missing = np.flatnonzero(opt["count"] == 0)
    if missing.size:
        raise ValueError(
            f"No feasible profiles at {missing.size} stations, first radius {loads['r'][missing[0]] * 1000:.2f} mm"
        )
    r0 = loads["r"]
    dr = (r0[-1] - r0[0]) / d.stations
    r = r0[0] + (np.arange(d.stations) + 0.5) * dr

    def smooth(k):
        return np.interp(r, r0, gaussian_filter1d(opt[k], 5, mode="nearest"))

    chord = smooth("chord")
    xx = smooth("XX") * d.thickness_factor
    camber = smooth("M")
    v, lift, angle = [np.interp(r, r0, loads[k]) for k in ("speed", "lift", "angle")]
    cl = lift / (0.5 * d.rho * v * v * chord)
    re = v * chord / d.viscosity_m2_s
    foils = [shape(t, m) for t, m in zip(xx, camber)]
    alpha, cd, cp = np.array([analyze(f, n, c) for f, n, c in zip(foils, re, cl)]).T
    kx, ky = np.array([inertia(f) for f in foils]).T
    fa, ft = forces(lift, angle, cd / cl)
    # Integrate final drag on the dense grid and resolve bending in the
    # actual pitched section frame, including the root and free tip.
    drag = np.interp(r0, r, cd / cl)
    axial, tangent = forces(loads["lift"], loads["angle"], drag)
    mech = bending(
        r0, axial, tangent, loads["angle"] + np.radians(np.interp(r0, r, alpha))
    )
    mm = chord * 1000
    sx, sy = stresses(
        *(np.interp(r0, r, x) for x in (mm, xx, kx, ky)), mech["Mx"], mech["My"]
    )
    peak_x, peak_y = float(max(abs(sx))), float(max(abs(sy)))
    if peak_x >= d.stress_x_mpa or peak_y >= d.stress_y_mpa:
        raise ValueError(
            f"Final bending limit exceeded: X={peak_x:.2f}, Y={peak_y:.2f} MPa"
        )
    if min(mm * xx) <= d.min_thickness_mm:
        raise ValueError("Final geometry violates minimum thickness")
    thrust = fa * dr * d.blades
    torque = ft * dr * r * d.blades
    power = torque.sum() * np.pi * d.rpm / 30
    suction = -cp * 0.5 * d.rho * v**2
    best = {
        "method": "OpenProp",
        "iterations": line["iterations"],
        "residual": line["residual"],
        "thrust_n": thrust.sum(),
        "torque_nm": torque.sum(),
        "power_w": power,
        "efficiency": thrust.sum() * d.speed_m_s / power,
        "peak_suction_pa": suction.max(),
        "cavitation_risk": bool(suction.max() >= d.pressure_margin_pa),
        "max_abs_x_mpa": peak_x,
        "max_abs_y_mpa": peak_y,
    }
    rows = []
    for i, rad in enumerate(r):
        rows.append(
            {
                "radius_mm": rad * 1000,
                "chord_mm": mm[i],
                "xx": xx[i],
                "camber": camber[i],
                "pitch_deg": np.degrees(angle[i]) + alpha[i],
                "alpha_deg": alpha[i],
                "reynolds": re[i],
                "cl": cl[i],
                "cd": cd[i],
                "cp_min": cp[i],
                "thrust_n": thrust[i],
                "torque_nm": torque[i],
                "suction_pa": suction[i],
            }
        )
    audit = dict(radius_mm=r0 * 1000, **opt, **mech, final_x_mpa=sx, final_y_mpa=sy)
    return best, rows, audit, line
