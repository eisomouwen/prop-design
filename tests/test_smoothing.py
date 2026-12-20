from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from prop_design.config import Design
from prop_design.foil import shape
from prop_design.smoothing import smooth_profile


def test_wytse_spline():
    r = np.linspace(0.01871917885363, 0.08, 200)
    y = np.sin(r * 45) * 0.01 + 0.026 + 0.001 * np.cos(r * 456)
    # Values from the original smooth_data and geomdl Bspline helpers.
    chord = smooth_profile(r, y, "chord", "wytse")
    xx = smooth_profile(r, y, "XX", "wytse")
    np.testing.assert_allclose(
        chord[[0, 99, -1]], [0.03264077, 0.0321732, 0.02], atol=5e-9
    )
    np.testing.assert_allclose(
        xx[[0, 99, -1]], [0.03264077, 0.03166226, 0.02202543], atol=5e-9
    )
    assert not np.allclose(chord, smooth_profile(r, y, "chord", "gaussian"))


def test_validation_inputs():
    d = Design.read(Path(__file__).parents[1] / "examples/efoil.toml")
    assert d.smoothing == "wytse"
    foil = shape(0.12, 0.02, d.trailing_gap_mm / 25)
    assert np.linalg.norm(foil.coords[0] - foil.coords[-1]) * 25 == pytest.approx(0.5)
    with pytest.raises(ValueError, match="smoothing"):
        replace(d, smoothing="other")


def test_efoil_layup():
    d = Design.read(Path(__file__).parents[1] / "examples/efoil.toml")
    assert d.taper.match_root
    assert d.layup.thicknesses == pytest.approx((2 / 9, 0.23))
    assert d.layup.fibre_volume_fraction == 0.5


def test_fillet_allowance(monkeypatch):
    from prop_design import patterns
    from prop_design.laminate import reinforcement

    d = Design.read(Path(__file__).parents[1] / "examples/efoil.toml")
    assert d.root_fillet_mm == 0.6
    with pytest.raises(ValueError, match="fillet"):
        replace(d, root_fillet_mm=-1)
    monkeypatch.setattr(patterns, "upper_area", lambda d, blade: 100)
    base = {"wrap_mm3": 50}
    rounded = dict(base, fillet_mm3=8)
    reinforcement(d, None, 1000, *d.layup.thicknesses, base)
    reinforcement(d, None, 1008, *d.layup.thicknesses, rounded)
    assert rounded["twill_m2"] == base["twill_m2"]
    assert rounded["fillet_ud_each_mm2"] == pytest.approx(4 / 0.23)
    assert rounded["ud_m2"] - base["ud_m2"] == pytest.approx(8 / 0.23e6)
