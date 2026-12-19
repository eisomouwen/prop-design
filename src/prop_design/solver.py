"""Inverse blade-element design with prescribed annular thrust."""

from math import acos, atan2, degrees, exp, hypot, isfinite, pi, sin, sqrt

from xfoil_c import XFoil, XFoilError

from .config import Design


def loading(d: Design):
    """Midpoint quadrature. Reduce disk loading near the axis and blade ends."""
    root, tip = d.flow_mm / 2000, d.diameter_mm / 2000
    dr = (tip - root) / d.stations
    omega = d.rpm * pi / 30
    v = d.speed_m_s
    disk_speed = (
        v + sqrt(v * v + 2 * d.thrust_n / (d.rho * pi * (tip**2 - root**2)))
    ) / 2
    rings = []
    for i in range(d.stations):
        r = root + (i + 0.5) * dr
        phi = atan2(disk_speed, omega * r)
        loss = 1
        for distance in (tip - r, r - root):
            loss *= 2 / pi * acos(exp(-d.blades * distance / (2 * r * sin(phi))))
        weight = r * loss / (1 + (disk_speed / (omega * r)) ** 2)
        rings.append((r, loss, weight))
    norm = sum(w for _, _, w in rings)
    for r, loss, w in rings:
        thrust = d.thrust_n * w / norm
        induced = (sqrt(v * v + thrust / (pi * r * dr * d.rho * loss)) - v) / 2
        yield r, dr, thrust, induced


def section(d, ring, xf, cl):
    r, dr, thrust, induced = ring
    axial = d.speed_m_s + induced
    wheel = d.rpm * pi * r / 30
    swirl = 0
    drag_ratio = 0.02
    # Match angular momentum, section drag and chord-dependent Reynolds number.
    for _ in range(20):
        tangential = wheel - swirl
        normal = tangential - axial * drag_ratio
        if normal <= 0:
            raise ValueError("Nonpositive axial force coefficient")
        speed = hypot(axial, tangential)
        chord = 2 * thrust / (d.blades * dr * d.rho * speed * cl * normal)
        re = speed * chord / d.viscosity_m2_s
        xf.Re = re
        alpha, cd, _, cp, *_ = xf.cl(cl)
        if not all(map(isfinite, (alpha, cd, cp))) or cd <= 0:
            raise ValueError(f"XFOIL failed at r={r * 1000:.1f} mm")
        ratio = (axial + tangential * cd / cl) / (tangential - axial * cd / cl)
        if abs(swirl - induced * ratio) < 1e-4 and abs(cd / cl - drag_ratio) < 1e-5:
            break
        swirl = induced * ratio
        drag_ratio = cd / cl
    else:
        raise ValueError("Swirl iteration failed")
    return {
        "radius_mm": r * 1000,
        "chord_mm": chord * 1000,
        "pitch_deg": degrees(atan2(axial, tangential)) + alpha,
        "alpha_deg": alpha,
        "reynolds": re,
        "cd": cd,
        "cp_min": cp,
        "thrust_n": thrust,
        "torque_nm": thrust * r * ratio,
        "suction_pa": -cp * 0.5 * d.rho * speed**2,
    }


def optimize(d: Design):
    rings = list(loading(d))
    candidates = []
    best = None
    for profile in d.profiles:
        for cl in d.lift_coefficients:
            case = {"naca": profile, "cl": cl}
            candidates.append(case)
            try:
                xf = XFoil()
                xf.print = False
                xf.naca(profile)
                xf.repanel()
                xf.max_iter = 150
                rows = [section(d, ring, xf, cl) for ring in rings]
            except (ValueError, XFoilError) as exc:
                case["failure"] = str(exc)
                continue
            torque = sum(row["torque_nm"] for row in rows)
            power = torque * d.rpm * pi / 30
            peak = max(row["suction_pa"] for row in rows)
            case.update(
                peak_suction_pa=peak, cavitation_risk=peak >= d.pressure_margin_pa
            )
            case.update(
                torque_nm=torque,
                power_w=power,
                efficiency=d.speed_m_s * d.thrust_n / power,
            )
            if best is None or power < best[0]["power_w"]:
                best = case, rows
    if best is None:
        raise ValueError(f"No converged design: {candidates}")
    return *best, candidates
