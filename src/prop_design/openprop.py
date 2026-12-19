"""Epps propeller lifting line, following Wytse de Vries's OpenProp port.
Distances, speeds and circulation are scaled by R, Vs and 2 pi R Vs.
"""

import numpy as np


def influence(z, pitch, rc, rv):
    """Wrench helical filaments at panel edges, including hub images."""
    r = rc[:, None]
    lead = (pitch * rc)[None, :]

    def filament(edge):
        y = r / lead
        t = edge / lead
        a, b = np.hypot(1, y), np.hypot(1, t)
        # Rationalize sqrt(1+x^2)-1 and work in log space.
        log_u = z * (np.log(y / t * (b + 1) / (a + 1)) + a - b)
        inner = r < edge
        with np.errstate(over="ignore"):
            f = 1 / np.expm1(abs(log_u))
        correction = (
            ((9 * t * t + 2) / b**3 + (3 * y * y - 2) / a**3) * np.log1p(f) / (24 * z)
        )
        term = z / (2 * r) * np.sqrt(b / a) * (np.where(inner, -f, f) - correction)
        return np.array(
            [
                np.where(inner, z / (2 * lead), 0) - y * term,
                np.where(inner, 0, z / (2 * r)) + term,
            ]
        )

    def pair(edge):
        return filament(edge) - filament(rv[0] ** 2 / edge)

    return pair(rv[1:]) - pair(rv[:-1])


def solve(d, *, axial=1.0, swirl=0.0, cd=0.0096, chord_ratio=0.1, torque_nm=None):
    """Solve the constrained circulation system, updating the wake each pass."""
    n, z = d.panels, d.blades
    radius = d.diameter_mm / 2000
    hub = d.flow_mm / d.diameter_mm
    rv = hub + (1 - hub) * np.arange(n + 1) / (n + 0.25)
    rc = (rv[1:] + rv[:-1]) / 2
    dr = np.diff(rv)
    v = d.speed_m_s
    wheel = np.pi * d.rpm * radius / (30 * v) * rc + swirl
    scale = 0.5 * d.rho * v * v * np.pi * radius**2
    ct = d.thrust_n / scale if torque_nm is None else 0
    ua = np.full(n, (np.sqrt(1 + ct) - 1) / 2)
    ut = g = np.zeros(n)
    multiplier = -1.0
    system = np.zeros((n + 1, n + 1))
    rhs = np.empty(n + 1)
    system[:-1, -1] = wheel * dr
    rhs[:-1] = -axial * rc * dr
    for iteration in range(1, 42):
        a, b = axial + ua, wheel + ut
        ha, ht = influence(z, a / b, rc, rv)
        half = dr[:, None] * (rc[:, None] * ha + multiplier * ht)
        system[:-1, :-1] = half + half.T
        drag = cd * np.hypot(a, b) * chord_ratio * dr / (2 * np.pi)
        if torque_nm is None:
            system[-1, :-1] = b * dr
            rhs[-1] = (
                ct / (4 * z)
                + drag @ a
                + z / 8 * (np.log(1 / d.hub_vortex_ratio) + 3) * g[0] ** 2
            )
        else:
            system[-1, :-1] = a * rc * dr
            rhs[-1] = torque_nm / (scale * radius * 4 * z) - drag @ (b * rc)
        solution = np.linalg.solve(system, rhs)
        previous = g
        g, multiplier = solution[:-1], solution[-1]
        ua, ut = ha @ g, ht @ g
        residual = np.max(abs(g - previous) / np.maximum(abs(g), 1e-14))
        if residual <= 1e-4:
            speed = np.hypot(axial + ua, wheel + ut) * v
            return {
                "r": rc * radius,
                "dr": dr * radius,
                "G": g,
                "ua": ua * v,
                "ut": ut * v,
                "speed": speed,
                "lift": d.rho * speed * g * 2 * np.pi * v * radius,
                "angle": np.arctan2(axial + ua, wheel + ut),
                "iterations": iteration,
                "residual": float(residual),
            }
    raise ValueError("OpenProp circulation did not converge")
