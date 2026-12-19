import math
import tomllib
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Taper:
    max_diameter_mm: float = 30
    half_angle_deg: float = 3.3
    length_mm: float = 30

    @property
    def small_mm(self):
        return self.max_diameter_mm - 2 * self.length_mm * math.tan(
            math.radians(self.half_angle_deg)
        )


@dataclass(frozen=True)
class Design:
    speed_m_s: float
    thrust_n: float
    rpm: float
    blades: int
    diameter_mm: float
    hub_mm: float
    stations: int
    profiles: list[str]
    lift_coefficients: list[float]
    rho: float
    viscosity_m2_s: float
    pressure_margin_pa: float = 100000
    taper: Taper = Taper()

    @classmethod
    def read(cls, path):
        data = tomllib.loads(Path(path).read_text())
        return cls(taper=Taper(**data.pop("taper", {})), **data)

    def __post_init__(self):
        t = self.taper
        if not (
            0 < t.half_angle_deg < 90
            and 0 < t.small_mm < t.max_diameter_mm < self.hub_mm < self.diameter_mm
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
