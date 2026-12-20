import math
import tomllib
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Taper:
    overhang_mm: float = 3.0
    half_angle_deg: float = 3.3
    length_mm: float = 26
    match_root: bool = False
    shaft_length_mm: float = 26

    @property
    def max_diameter_mm(self):
        # Shaft drawing: diameter 27 at z=0, taper ends at z=26.
        start = self.shaft_length_mm + self.overhang_mm - self.length_mm
        return 27.0 - 2 * start * math.tan(math.radians(self.half_angle_deg))

    @property
    def small_mm(self):
        return self.max_diameter_mm - 2 * self.length_mm * math.tan(
            math.radians(self.half_angle_deg)
        )


@dataclass(frozen=True)
class Layup:
    tow_length_m: float = 1.0
    tow_tex: float = 800
    fibre_volume_fraction: float = 0.60
    density_g_cm3: float = 1.80
    ud_cured_mm: float | None = None
    ud_g_m2: float = 200
    twill_g_m2: float = 200

    def __post_init__(self):
        if not 0 < self.fibre_volume_fraction < 1 or any(
            not 0 < x < math.inf for x in vars(self).values() if x is not None
        ):
            raise ValueError("Check layup inputs and fibre volume fraction")

    @property
    def thicknesses(self):
        scale = 1000 * self.density_g_cm3 * self.fibre_volume_fraction
        return self.twill_g_m2 / scale, self.ud_cured_mm or self.ud_g_m2 / scale


@dataclass(frozen=True)
class Design:
    speed_m_s: float
    thrust_n: float
    rpm: float
    blades: int
    diameter_mm: float
    flow_diameter_mm: float
    stations: int
    rho: float
    viscosity_m2_s: float
    profiles: tuple[str, ...] = ("2412", "4412", "4415")
    lift_coefficients: tuple[float, ...] = (0.6, 0.8)
    pressure_margin_pa: float = 100000
    trailing_gap_mm: float | None = None
    smoothing: str = "gaussian"
    thickness_factor: float = 1.5
    panels: int = 70
    hub_vortex_ratio: float = 0.5
    stress_x_mpa: float = 75
    stress_y_mpa: float = 75
    min_thickness_mm: float = 0.01
    root_chord_mm: float = 40
    max_chord_mm: float = 80
    min_chord_mm: float = 5
    layup: Layup | None = None
    taper: Taper = Taper()
    include_mold: bool = False
    root_fillet_mm: float = 0.0

    @property
    def flow_mm(self):
        return self.flow_diameter_mm

    @classmethod
    def read(cls, path):
        data = tomllib.loads(Path(path).read_text())
        if "layup" in data:
            data["layup"] = Layup(**data["layup"])
        return cls(taper=Taper(**data.pop("taper", {})), **data)

    def __post_init__(self):
        if not math.isfinite(self.root_fillet_mm) or self.root_fillet_mm < 0:
            raise ValueError("Invalid root fillet radius")
        t = self.taper
        if (
            self.trailing_gap_mm is not None
            and not 0 < self.trailing_gap_mm < self.min_chord_mm
        ):
            raise ValueError("Invalid trailing gap")
        if self.smoothing not in ("gaussian", "wytse"):
            raise ValueError("smoothing must be gaussian or wytse")
        if not (0 <= t.overhang_mm < t.length_mm <= t.shaft_length_mm + t.overhang_mm):
            raise ValueError(
                "Taper must start on the shaft and leave positive engagement"
            )
        if (
            type(self.panels) != int
            or self.panels < 5
            or not 0 < self.hub_vortex_ratio <= 1
            or not 0 < self.min_chord_mm <= self.root_chord_mm <= self.max_chord_mm
        ):
            raise ValueError("Invalid panel count, vortex radius or chord limits")
        if not (
            0 < t.half_angle_deg < 90
            and 0 < t.small_mm < t.max_diameter_mm < self.flow_mm < self.diameter_mm
        ):
            raise ValueError("Invalid taper or hub clearance")
        if (
            type(self.blades) != int
            or self.blades < 2
            or type(self.stations) != int
            or self.stations < 5
        ):
            raise ValueError("Specify at least two blades and five stations")
        if (
            not self.profiles
            or not self.lift_coefficients
            or any(
                len(p) != 4
                or not p.isascii()
                or not p.isdigit()
                or int(p[2:]) == 0
                or (p[0] != "0" and p[1] == "0")
                for p in self.profiles
            )
        ):
            raise ValueError("Provide four-digit NACA profiles and lift coefficients")
        for value in (
            self.pressure_margin_pa,
            self.thickness_factor,
            self.stress_x_mpa,
            self.stress_y_mpa,
            self.min_thickness_mm,
            self.max_chord_mm,
            self.speed_m_s,
            self.thrust_n,
            self.rpm,
            self.rho,
            self.viscosity_m2_s,
            self.diameter_mm,
            t.length_mm,
            *self.lift_coefficients,
        ):
            if not math.isfinite(value) or value <= 0:
                raise ValueError("Positive finite inputs required")
