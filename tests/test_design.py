from dataclasses import replace
from math import pi
from pathlib import Path

import ezdxf
import pytest

from prop_design.cli import run
from prop_design.config import Design, Taper
from prop_design.solver import loading

D = Design.read(Path(__file__).parents[1] / "examples/reference.toml")


def test_thrust():
    rings = list(loading(D))
    assert len(rings) == D.stations
    assert sum(r[2] for r in rings) == pytest.approx(D.thrust_n)
    assert all(r[3] > 0 for r in rings)


@pytest.mark.parametrize(
    "change", [{"rpm": 0}, {"blades": 1}, {"hub_mm": 30}, {"taper": Taper(30, 40, 30)}]
)
def test_bad_input(change):
    with pytest.raises(ValueError):
        replace(D, **change)


def test_step_and_stock(tmp_path):
    d = replace(D, hub_length_mm=30, profiles=["4412"], lift_coefficients=[0.8])
    result = run(d, tmp_path, (0.2, 0.15), preliminary=True)
    assert result["bore_small_mm"] == pytest.approx(26.54, abs=0.01)
    assert 0 < result["selected"]["efficiency"] < 1
    assert result["selected"]["cavitation_risk"]
    r, R = result["bore_small_mm"] / 2, 15
    hub = pi * 30 * ((d.hub_mm / 2) ** 2 - (R * R + R * r + r * r) / 3)
    assert result["propeller_mm3"] == pytest.approx(
        hub + d.blades * result["blade_mm3"], rel=0.001
    )
    assert ezdxf.readfile(tmp_path / "ud-blade.dxf").modelspace()[0].closed


def test_reject_unconverged_station(monkeypatch):
    from prop_design import solver

    def fail(*args):
        raise ValueError("unconverged")

    monkeypatch.setattr(solver, "section", fail)
    with pytest.raises(ValueError, match="No converged design"):
        solver.optimize(D)


def test_stock_area(tmp_path):
    from prop_design.laminate import blade_pattern

    rows = [{"radius_mm": 35, "area_mm2": 18, "perimeter_mm": 40}]
    blade_pattern(D, rows, 0.2, 0.1, tmp_path / "stock.dxf")
    assert rows[0]["ud_width_mm"] == pytest.approx(100)
    with pytest.raises(ValueError, match="No room"):
        blade_pattern(D, rows, 0.5, 0.1, tmp_path / "invalid.dxf")
