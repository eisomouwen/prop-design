"""Continuous NACA four-digit family with camber peak at 40% chord."""

import numpy as np
from xfoil_c import XFoil
from xfoil_c.model import Airfoil


def shape(xx, m, gap=None):
    x = (1 - np.cos(np.linspace(0, np.pi, 81))) / 2
    t = (
        5
        * xx
        * (
            0.2969 * np.sqrt(x)
            - 0.126 * x
            - 0.3516 * x**2
            + 0.2843 * x**3
            - 0.1015 * x**4
        )
    )
    if gap is not None:
        # Blend the requested normalized full gap over the aft chord.
        t += (gap / 2 - t[-1]) * x * np.exp(-(1 - x) * (1 / 0.6 - 1))
    coeff = m / np.where(x < 0.4, 0.4, 0.6) ** 2
    camber = m - coeff * (x - 0.4) ** 2
    theta = np.arctan(2 * coeff * (0.4 - x))
    dx, dy = t * np.sin(theta), t * np.cos(theta)
    return Airfoil(
        np.r_[(x - dx)[::-1], (x + dx)[1:]],
        np.r_[(camber + dy)[::-1], (camber - dy)[1:]],
    )


def inertia(foil):
    """Reciprocal centroidal moments from polygon integrals for unit chord."""
    x, y = foil.x, foil.y
    u, v = np.roll(x, -1), np.roll(y, -1)
    cross = x * v - y * u
    area = cross.sum() / 2

    def reciprocal(a, b):
        center = cross @ (a + b) / (6 * area)
        return 1 / (cross @ (a * a + a * b + b * b) / 12 - area * center**2)

    return reciprocal(y, v), reciprocal(x, u)


def analyze(foil, re, cl):
    for panels in (160, 180, 140, 200):
        result = _polar(foil, re, cl, panels)
        if result is not None:
            return result
    raise ValueError(f"Unconverged XFOIL at Re={re:.0f}, CL={cl:.3f}")


def _polar(foil, re, cl, panels):
    xf = XFoil()
    xf.print = False
    xf.airfoil = foil
    xf.repanel(n_nodes=panels)
    xf.n_crit = 3
    xf.max_iter = 200
    xf.Re = re
    alpha, cd, _, cp, *_ = xf.cl(cl)
    if not np.isfinite([alpha, cd, cp]).all() or cd <= 0:
        return None
    return alpha, cd, cp
