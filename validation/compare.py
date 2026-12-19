"""Compare the independent port to arrays produced by original.py."""

import sys
from dataclasses import replace

import numpy as np

from prop_design.config import Design
from prop_design.openprop import solve
from prop_design.profiles import distribution, forces, read_database, select


def compare(reference, database):
    d = replace(Design.read("examples/reference.toml"), flow_diameter_mm=55)
    line = solve(d)
    loads = distribution(d, line)
    opt = select(d, read_database(database), loads)
    fa, ft = forces(line["lift"], line["angle"])
    result = {**loads, **line, **opt, "fa": fa, "ft": ft}
    result["torque_G"] = solve(d, torque_nm=22.0)["G"]
    with np.load(reference) as expected:
        for key in expected.files:
            old, new = expected[key], result[key]
            if key in (
                "Va",
                "Vt",
                "Ma",
                "Mt",
                "Mx",
                "My",
                "Vx",
                "Vy",
                "tension_x",
                "tension_y",
            ):
                assert new[-1] == 0
                print(f"{key} original tip: {old[-1]:.6g}, corrected tip: 0")
                old, new = old[:-1], new[:-1]
            print(key, "max absolute error", np.max(abs(old - new)))
            np.testing.assert_allclose(new, old, rtol=1e-8, atol=1e-8)


if __name__ == "__main__":
    compare(*sys.argv[1:])
