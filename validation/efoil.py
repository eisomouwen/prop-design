"""Replay BLADE_140624's unwrapped control sections with the notebook quadrature."""

import sys

import cadquery as cq
import numpy as np
from OCP.BRep import BRep_Tool
from scipy.interpolate import CubicSpline
from xfoil_c.model import Airfoil

from prop_design.config import Design
from prop_design.foil import analyze
from prop_design.openprop import solve
from prop_design.profiles import distribution, forces


def unwrap(path):
    shell = cq.importers.importStep(str(path)).val()
    if not shell.isValid() or len(shell.Faces()) != 2:
        raise ValueError("Expected the two surfaces of BLADE_140624")
    sides = []
    for face in shell.Faces():
        surface = BRep_Tool.Surface_s(face.wrapped)
        if (surface.NbUPoles(), surface.NbVPoles()) != (40, 82):
            raise ValueError("Unexpected control net")
        points = np.array(
            [[surface.Pole(i, j).Coord() for j in range(1, 83)] for i in range(1, 41)]
        )
        x, y, z = points.transpose(2, 0, 1)
        radius = np.hypot(y, z)
        sides.append(radius * np.arctan2(z, y) + 1j * x)
    # The outer rows precede the root blend. Extrapolate their uniform spacing.
    hub = radius[-1].mean() - 39 * (radius[-1] - radius[-2]).mean()
    a, b = sides
    chord = a[:, -1] - a[:, 0]
    lower, upper = [
        np.conj((v - a[:, 0, None]) / chord[:, None]) for v in (a, b[:, ::-1])
    ]
    # Remove the shared trailing-edge midpoint on both sides.
    foils = []
    for lo, hi in zip(lower, upper, strict=True):
        points = np.r_[hi[-2:0:-1], lo[:-1]]
        foils.append(Airfoil(points.real, points.imag))
    return hub, radius[-1].mean(), chord, foils


def replay(path):
    d = Design.read("examples/efoil.toml")
    hub, tip, chord, foils = unwrap(path)
    np.testing.assert_allclose(
        [hub, tip], [d.flow_diameter_mm / 2, d.diameter_mm / 2], atol=1e-6
    )
    loads = distribution(d, solve(d))
    r = np.linspace(hub, tip, len(chord)) / 1000
    lift, v, angle = [
        CubicSpline(loads["r"], loads[k])(r) for k in ("lift", "speed", "angle")
    ]
    cl = np.round(lift / (0.5 * d.rho * v * v * abs(chord) * 0.001), 2)
    re = np.round(v * abs(chord) * 0.001 / d.viscosity_m2_s, -1)
    alpha, cd, cp = np.array(
        [analyze(f, n, c) for f, n, c in zip(foils, re, cl, strict=True)]
    ).T
    pitch_error = np.degrees(angle) + alpha - (180 + np.angle(chord, deg=True))
    fa, ft = forces(lift, angle, cd / cl)
    weight = d.blades * np.ptp(r) / len(r)
    thrust, torque = weight * fa.sum(), weight * (ft @ r)
    power = torque * d.rpm * np.pi / 30
    output = thrust * d.speed_m_s
    actual = np.array([thrust, torque, power, output, 100 * output / power])
    original = np.array([123.300628, 3.331577, 1200.153841, 986.405024, 82.189882])
    print("Peak suction (Pa)", max(-cp * 0.5 * d.rho * v**2))
    print("Maximum pitch difference (deg)", max(abs(pitch_error)))
    print("Rows: thrust N, torque Nm, input W, output W, efficiency %")
    print("Columns: screenshot, replay, difference")
    print(np.column_stack((original, actual, actual - original)))
    np.testing.assert_allclose(actual, original, rtol=0.001)


if __name__ == "__main__":
    replay(sys.argv[1])
