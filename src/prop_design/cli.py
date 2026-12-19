import argparse
import csv
import json
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory

from .config import Design
from .laminate import blade_pattern
from .solver import optimize


def run(d, output, thickness=None):
    from .geometry import build, export_checked

    output = Path(output)
    if not thickness and (output / "ud-blade.dxf").exists():
        raise ValueError(
            "Choose another output directory to avoid mixing designs with an old UD blank"
        )
    best, rows, trials = optimize(d)
    blade, prop = build(d, best["naca"], rows)
    summary = {
        "inputs": asdict(d),
        "selected": best,
        "candidates": trials,
        "bore_small_mm": d.taper.small_mm,
        "blade_mm3": blade.Volume(),
        "propeller_mm3": prop.Volume(),
        "surface_g_m2": 200,
        "surface_deg": 45,
        "screening_only": True,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        folder = Path(tmp)
        for name, shape in (("blade", blade), ("propeller", prop)):
            export_checked(shape, folder / f"{name}.step")
        if thickness:
            blade_pattern(d, rows, *thickness, folder / "ud-blade.dxf")
            summary.update(surface_cured_mm=thickness[0], ud_cured_mm=thickness[1])
        with (folder / "sections.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
        (folder / "design.json").write_text(
            json.dumps(summary, indent=2, allow_nan=False) + "\n"
        )
        output.mkdir(exist_ok=True)
        for path in folder.iterdir():
            path.replace(output / path.name)
    return summary


def main():
    parser = argparse.ArgumentParser(
        description="Screen fixed-speed propeller designs and export STEP solids."
    )
    parser.add_argument("config", type=Path)
    parser.add_argument("-o", "--output", type=Path, default=Path("output"))
    parser.add_argument(
        "--cured-mm",
        nargs=2,
        type=float,
        metavar=("SURFACE", "UD"),
        help="Measured ply thicknesses for a preliminary one-blade UD blank",
    )
    args = parser.parse_args()
    result = run(Design.read(args.config), args.output, args.cured_mm)
    print(json.dumps(result["selected"], indent=2))
    print(f"Preliminary design only. See {args.output.resolve()}")
