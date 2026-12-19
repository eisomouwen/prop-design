"""Volume-equivalent flat stock for one blade, excluding the hub."""

from math import isfinite

import ezdxf


def blade_pattern(d, rows, skin, ud, path):
    if not all(isfinite(x) and x > 0 for x in (skin, ud)):
        raise ValueError("Both cured thicknesses must be positive")
    edge = []
    for row in rows:
        # First-order thin-skin area in each transverse slice.
        area = row["area_mm2"] - skin * row["perimeter_mm"]
        if area <= 0:
            raise ValueError("No room for UD at this skin thickness")
        row["ud_width_mm"] = area / ud
        edge.append((row["radius_mm"] - d.hub_mm / 2, area / (2 * ud)))
    edge = [(0, edge[0][1]), *edge, ((d.diameter_mm - d.hub_mm) / 2, edge[-1][1])]
    doc = ezdxf.new(units=ezdxf.units.MM)
    doc.modelspace().add_lwpolyline(
        edge + [(x, -y) for x, y in reversed(edge)], close=True
    )
    doc.saveas(path)
