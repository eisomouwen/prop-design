"""Run only with the trusted original checkout on PYTHONPATH and pandas 2.1."""

import ast
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import propellor.tools
from propellor.lift_line import Fa_and_Ft, openprop

# Load the functions verbatim, omitting unused plotting and NURBS imports.
root = Path(propellor.__file__).parent
tree = ast.parse((root / "profile/__init__.py").read_text())
tree.body = [node for node in tree.body if isinstance(node, ast.FunctionDef)]
functions = globals().copy()
exec(compile(tree, "profile", "exec"), functions)  # noqa: S102 - trusted local reference only
n = 70
ones = np.ones(n)
p = {
    "Propeller_flag": 1,
    "TorqueSpec_flag": 0,
    "ITER": 40,
    "N": 1750,
    "Vs": 8,
    "Z": 2,
    "D": 0.26,
    "Dhub": 0.055,
    "Mp": n,
    "rho": 1000,
    "viscosity": 1.268e-6,
    "Rhv": 0.5,
    "XCD": 0.0096 * ones,
    "XCoD": 0.1 * ones,
    "Xt0oD": 0.3 * ones,
    "skew0": 0 * ones,
    "rake0": 0 * ones,
    "VA": ones,
    "VT": 0 * ones,
    "thrust": 410,
    "torque": -10,
    "max_tension": 75,
    "min_thickness": 0.00001,
}
p.update({"LL-Linear_flag": 1, "LL-Newton_flag": 0})
s = openprop.epps_postprocess(openprop.epps_optimizer(p), p)
fa, ft = Fa_and_Ft(s["lift"], s["pitch"], 50)
r = np.linspace(0.0275, 0.13, 200)
df = propellor.tools.translate_DataFrame(
    pd.DataFrame(
        {"Fa": fa, "Ft": ft, "pitch": s["pitch"], "lift": s["lift"], "V": s["V"]},
        index=s["r"],
    ),
    pd.DataFrame(index=r),
)
m = functions["shear_force_and_bending_moment"](df.Fa, df.Ft, df.pitch, df.index)
db = pd.read_csv(root.parent / "test_naca4_database.csv", index_col=0)
opt = functions["localprofile"](
    p,
    db,
    *[
        list(x)
        for x in (
            df.V,
            df.lift,
            -100000 / (500 * df.V**2),
            m.Mx,
            m.My,
            functions["max_chord"](0.04, 0.08, r),
            0.005 * np.ones_like(r),
        )
    ],
)
torque_case = openprop.epps_optimizer({**p, "TorqueSpec_flag": 1, "torque": 22.0})
np.savez(
    sys.argv[1],
    torque_G=torque_case["G"],
    G=s["G"],
    ua=s["Ua"],
    ut=s["Ut"],
    speed=s["V"],
    angle=s["pitch"],
    lift=s["lift"],
    fa=fa,
    ft=ft,
    **{k: m[k].values for k in ["Va", "Vt", "Mx", "My", "Ma", "Mt", "Vx", "Vy"]},
    **{
        k: opt[k].values
        for k in ["chord", "XX", "M", "CL", "CD", "tension_x", "tension_y"]
    },
)
