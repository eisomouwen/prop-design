from dataclasses import replace
from pathlib import Path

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
    "change",
    [
        {"rpm": 0},
        {"blades": 1},
        {"flow_diameter_mm": 26.5},
        {"taper": Taper(30, 40, 30)},
    ],
)
def test_bad_input(change):
    with pytest.raises(ValueError):
        replace(D, **change)


def test_step_and_stock(tmp_path):
    d = replace(D, profiles=["4412"], lift_coefficients=[0.8], layup=None)
    result = run(d, tmp_path, preliminary=True)
    assert result["bore_small_mm"] == pytest.approx(23.65574)
    assert result["propeller_mm3"] > 0
    assert {p.name for p in tmp_path.glob("*.step")} == {"blade.step", "propeller.step"}


def test_reject_unconverged_station(monkeypatch):
    from prop_design import solver

    def fail(*args):
        raise ValueError("unconverged")

    monkeypatch.setattr(solver, "section", fail)
    with pytest.raises(ValueError, match="No converged design"):
        solver.optimize(D)


def test_no_tiling():
    from prop_design.patterns import a4_layout

    assert a4_layout(100, 200)
    assert not a4_layout(220, 100)
    with pytest.raises(ValueError, match="exceeds A4"):
        a4_layout(832, 269)
