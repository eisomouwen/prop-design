from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from prop_design.config import Design
from prop_design.design import optimize
from prop_design.openprop import solve
from prop_design.profiles import distribution, select

D = Design.read(Path(__file__).parents[1] / "examples/reference.toml")


def test_original_circulation_and_bending():
    line = solve(D)
    assert line["iterations"] == 6
    np.testing.assert_allclose(
        line["G"][[0, 35, 68]],
        [0.021634921364145285, 0.02775854271101551, 0.008618461374927494],
        rtol=1e-10,
    )
    np.testing.assert_allclose(
        line["ua"][[0, 35, 68]],
        [0.1871357391192158, 0.8574083883097476, 1.0591639903234766],
        rtol=1e-9,
    )
    loads = distribution(D, line)
    np.testing.assert_allclose(
        loads["Mx"][[0, 100, -2]],
        [12001.550701706945, 3404.509114629331, 0.31676573936022984],
    )
    np.testing.assert_allclose(
        loads["My"][[0, 100, -2]],
        [7369.997636151357, 387.8437505941752, -0.006066186502781391],
    )
    for key in ["Va", "Vt", "Vx", "Vy", "Ma", "Mt", "Mx", "My"]:
        assert loads[key][-1] == 0


@pytest.mark.parametrize("axis", ["x", "y"])
@pytest.mark.parametrize("sign", [-1, 1])
def test_each_bending_constraint(axis, sign):
    v = 10
    chord = 0.03
    loads = {
        "r": np.array([0.03, 0.13]),
        "speed": np.full(2, v),
        "lift": np.full(2, 750),
        "Mx": np.full(2, sign * 1000),
        "My": np.full(2, sign * 1000),
    }
    db = {
        k: np.array([value])
        for k, value in {
            "Re": chord * v / D.viscosity_m2_s,
            "XX": 0.12,
            "M": 0.02,
            "CL": 0.5,
            "CD": 0.01,
            "CP_min": -0.8,
            "kx": 10000,
            "ky": 200,
        }.items()
    }
    assert (select(D, db, loads)["count"] == 1).all()
    tight = replace(D, **{f"stress_{axis}_mpa": 1})
    assert (select(tight, db, loads)["count"] == 0).all()


def test_public_database():
    best, rows, audit, _ = optimize(D)
    assert best["max_abs_x_mpa"] < D.stress_x_mpa
    assert best["max_abs_y_mpa"] < D.stress_y_mpa
    assert min(audit["count"]) > 0
    assert np.ptp([row["xx"] for row in rows]) > 0.05
    assert np.ptp([row["camber"] for row in rows]) > 0
    with pytest.raises(ValueError, match="No feasible"):
        optimize(replace(D, stress_y_mpa=0.001))


def test_variable_section_step(tmp_path):
    from prop_design.cli import run

    result = run(D, tmp_path)
    assert result["selected"]["method"] == "OpenProp"
    data = result["reinforcement"]
    assert data["ud_plies"] == 2
    assert data["ud_each_m2"] * 2 == pytest.approx(data["ud_m2"])
    assert data["ud_length_mm"] > D.diameter_mm
    for name in ("surface-ply.pdf", "ud-plies.pdf", "ud-a4.pdf"):
        assert (tmp_path / name).read_bytes().startswith(b"%PDF")
    assert result["propeller_mm3"] > D.blades * result["blade_mm3"]
    assert len((tmp_path / "profiles.csv").read_text().splitlines()) == 201
    assert len((tmp_path / "circulation.csv").read_text().splitlines()) == D.panels + 1


def test_wrap_volume_and_limits():
    from math import pi

    from prop_design.laminate import wrap_dimensions

    skin, ud = D.layup.thicknesses
    assert ud == pytest.approx(0.185185185)
    assert skin == ud
    data = wrap_dimensions(D, skin)
    assert data["tow_dry_g"] == 8
    b = data["radial_build_mm"]
    mean = (26.5 + D.taper.small_mm) / 4
    assert pi * 26 * b * (2 * mean + b) == pytest.approx(8000 / (1.8 * 0.6))
    with pytest.raises(ValueError, match="no radial space"):
        wrap_dimensions(replace(D, layup=replace(D.layup, tow_length_m=500)), skin)


def test_full_length_taper():
    from prop_design.geometry import bore_solid

    bore = bore_solid(D)
    assert sorted(f.geomType() for f in bore.Faces()) == ["CONE", "PLANE", "PLANE"]
    assert bore.BoundingBox().zlen == pytest.approx(26)
    assert D.taper.small_mm == pytest.approx(23.501699)
    with pytest.raises(ValueError, match="must match"):
        replace(D, hub_length_mm=44)
