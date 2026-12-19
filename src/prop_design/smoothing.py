"""Profile smoothing on the 200-point selection grid. Lengths in metres."""

import numpy as np
from scipy.interpolate import BSpline
from scipy.ndimage import gaussian_filter1d


def smooth_profile(r, values, field, method):
    if method == "gaussian":
        return gaussian_filter1d(values, 5, mode="nearest")
    if method != "wytse":
        raise ValueError("Unknown smoothing method")
    from statsmodels.nonparametric.smoothers_lowess import lowess

    filtered = lowess(values, r, frac=0.09, delta=0.000005, return_sorted=False)
    x = np.linspace(r[0], r[-1], 5)
    y = np.interp(x, r, filtered)
    y[-1] = filtered[-10]
    points = np.column_stack((x, y))
    if field == "chord":
        points = np.vstack((points, [r[-1], 0.020]))
    # Open uniform degree-four spline. Knot refinement leaves its locus unchanged.
    knots = np.r_[np.zeros(4), np.linspace(0, 1, len(points) - 3), np.ones(4)]
    curve = BSpline(knots, points, 4)(np.linspace(0, 1, 99))
    return np.interp(r, curve[:, 0], curve[:, 1])
