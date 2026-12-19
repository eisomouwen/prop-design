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


def wrap_dimensions(d, skin):
    """Uniform radial build along the taper and equal straight end lands."""
    from math import pi, sqrt

    layup = d.layup
    length = d.hub_length_mm or d.taper.length_mm
    mass = layup.tow_length_m * layup.tow_tex / 1000
    volume = 1000 * mass / (layup.density_g_cm3 * layup.fibre_volume_fraction)
    mean = (d.taper.max_diameter_mm + d.taper.small_mm) / 4
    build = sqrt(mean**2 + volume / (pi * length)) - mean
    clearance = (d.hub_mm - d.taper.max_diameter_mm) / 2 - build - skin
    if clearance <= 0:
        raise ValueError("Hoop wrap leaves no radial space for blade UD")
    return {
        "tow_dry_g": mass,
        "wrap_mm3": volume,
        "radial_build_mm": build,
        "min_ud_radial_space_mm": clearance,
    }


def reinforcement(d, prop, skin, ud, folder):
    """Partition the finished solid into hoop stock and remaining layup."""
    from math import isclose, pi

    from .geometry import bore_solid, export_checked

    data = wrap_dimensions(d, skin)
    inner = bore_solid(d)
    outer = bore_solid(d, data["radial_build_mm"])
    wrap = outer.cut(inner)
    remainder = prop.cut(outer)
    if not isclose(wrap.Volume(), data["wrap_mm3"], rel_tol=1e-6) or not isclose(
        prop.Volume(), remainder.Volume() + wrap.Volume(), rel_tol=1e-4
    ):
        raise ValueError("Hub wrap volume check failed")
    export_checked(wrap, folder / "hub-wrap.step")
    export_checked(remainder, folder / "ud-and-skin.step")
    # Assume a continuous external skin, including end faces but no bore lining.
    t = d.taper
    wall = inner.Area() - pi * (t.max_diameter_mm**2 + t.small_mm**2) / 4
    skin_area = prop.Area() - wall
    ud_area = (remainder.Volume() - skin_area * skin) / ud
    if ud_area <= 0:
        raise ValueError("No space for UD after subtracting twill and wrap")
    data.update(
        twill_m2=skin_area / 1e6,
        ud_m2=ud_area / 1e6,
        ud_dry_g=ud_area * d.layup.ud_g_m2 / 1e6,
        twill_dry_g=skin_area * d.layup.twill_g_m2 / 1e6,
    )
    return data
