"""Regenerate the public example database with xfoil-c."""

import csv
from concurrent.futures import ProcessPoolExecutor
from itertools import product

from xfoil_c import XFoilError

from prop_design.foil import _polar, inertia, shape


def generate(pair):
    xx, m = pair
    foil = shape(xx, m)
    kx, ky = inertia(foil)
    result = []
    grid = product(
        range(150000, 800001, 50000),
        [0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7, 0.8],
    )
    if xx >= 0.18:
        grid = list(grid) + list(product([275000, 285000], [0.7, 0.75, 0.8]))
    for re, cl in grid:
        try:
            polar = _polar(foil, re, cl, 160)
            if polar is None:
                continue
            _, cd, cp = polar
        except (ValueError, XFoilError):
            continue
        result.append(
            [re, xx, m, cl, round(cd, 7), round(cp, 6), round(kx, 5), round(ky, 5)]
        )
    return result


if __name__ == "__main__":
    pairs = product(
        [0.04, 0.05, 0.06, 0.08, 0.10, 0.12, 0.15, 0.18, 0.21, 0.24, 0.26],
        [0.01, 0.02, 0.03],
    )
    with (
        ProcessPoolExecutor(max_workers=6) as pool,
        open("src/prop_design/grid.csv", "w") as stream,
    ):
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["Re", "XX", "M", "CL", "CD", "CP_min", "kx", "ky"])
        for batch in pool.map(generate, pairs):
            writer.writerows(batch)
            stream.flush()
