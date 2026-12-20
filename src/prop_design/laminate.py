"""Estimate the carbon ring from the actual winding and inner UD section."""

from math import pi, sqrt


def wrap_dimensions(d):
    t = d.taper
    layup = d.layup
    mean = (t.max_diameter_mm + t.small_mm) / 4
    mass = layup.tow_length_m * layup.tow_tex / 1000 if layup else 0
    volume = (
        1000 * mass / (layup.density_g_cm3 * layup.fibre_volume_fraction)
        if layup
        else 0
    )
    build = sqrt(mean**2 + volume / (pi * t.length_mm)) - mean
    return {
        "tow_dry_g": mass,
        "wrap_mm3": volume,
        "radial_build_mm": build,
        "nominal_turns": layup.tow_length_m * 1000 / (2 * pi * (mean + build / 2))
        if layup
        else 0,
    }


def carbon_ring(d, blade, skin):
    import numpy as np

    from .geometry import section_points

    # The two tip-to-tip paths split the net root section equally. On
    # either flank of the cone, each bundle fills the axial contact length.
    data = wrap_dimensions(d)
    face = max(blade.Faces(), key=lambda f: f.Area())
    section = section_points(face, d.flow_mm / 2)
    y, z = section[:, 1:].T
    upper_arc = np.linalg.norm(
        np.diff(section[: len(section) // 2 + 1], axis=0), axis=1
    ).sum()
    area = abs(y @ np.roll(z, 1) - z @ np.roll(y, 1)) / 2
    net = area - upper_arc * skin
    if net <= 0:
        raise ValueError("No space for UD at blade root")
    radial = net / (2 * d.taper.length_mm)
    addition = 2 * (data["radial_build_mm"] + radial)
    data.update(
        inner_foil_mm2=area,
        ud_each_section_mm2=net / 2,
        ud_radial_mm=radial,
        carbon_large_mm=d.taper.max_diameter_mm + addition,
        carbon_small_mm=d.taper.small_mm + addition,
    )
    return data


def reinforcement(d, blade, propeller_mm3, skin, ud, data):
    # Total charge includes the covered span. For a failed fit estimate
    # stock only, using the two tangent paths and no fabricated assembly.
    from .patterns import upper_area

    skin_area = d.blades * upper_area(d, blade)
    data.update(
        twill_m2=skin_area / 1e6, twill_dry_g=skin_area * d.layup.twill_g_m2 / 1e6
    )
    if propeller_mm3 is not None:
        # The blend lies under the cap, entirely in the two UD charges.
        if "fillet_mm3" in data:
            data["fillet_ud_each_mm2"] = data["fillet_mm3"] / (2 * ud)
        data["ud_m2"] = (propeller_mm3 - data["wrap_mm3"] - skin_area * skin) / ud / 1e6
