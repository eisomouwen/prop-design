import argparse
import csv
import json
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from . import design, solver
from .config import Design
from .laminate import blade_pattern, reinforcement


def run(d, output, thickness=None, database=None, *, preliminary=False):
    from .geometry import build, export_checked

    output = Path(output)
    if d.layup:
        thickness = thickness or d.layup.thicknesses
    elif (output / "hub-wrap.step").exists():
        raise ValueError("Choose a fresh output directory to avoid mixing layups")
    if (output / "ud-blade.dxf").exists():
        raise ValueError(
            "Choose another output directory to avoid mixing designs with an old UD blank"
        )
    if preliminary:
        best, rows, trials = solver.optimize(d)
        tables = {}
        extra = {"candidates": trials}
    else:
        best, rows, audit, line = design.optimize(d, database)
        tables = {
            "profiles.csv": audit,
            "circulation.csv": {
                k: x for k, x in line.items() if isinstance(x, np.ndarray)
            },
        }
        extra = {"database": Path(database).name if database else "grid.csv"}
    blade, prop = build(d, best.get("naca"), rows)
    summary = {
        "inputs": asdict(d),
        "selected": best,
        **extra,
        "bore_small_mm": d.taper.small_mm,
        "blade_mm3": blade.Volume(),
        "propeller_mm3": prop.Volume(),
        "surface_g_m2": d.layup.twill_g_m2 if d.layup else 200,
        "surface_deg": 45,
        "screening_only": True,
        "analysis_scope": "Nominal solver sections before CAD fairing and root transition",
        "min_root_axial_scale": min(row["root_axial_scale"] for row in rows),
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        folder = Path(tmp)
        for name, shape in (("blade", blade), ("propeller", prop)):
            export_checked(shape, folder / f"{name}.step")
        for name, table in tables.items():
            with (folder / name).open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(table)
                writer.writerows(zip(*table.values(), strict=True))
        if thickness:
            if d.layup:
                summary["reinforcement"] = reinforcement(d, prop, *thickness, folder)
                from .patterns import charge, surface_pdf, ud_pdf

                surface_pdf(folder, d, blade)
                if d.blades == 2:
                    coords = charge(
                        d, rows, blade, *thickness, summary["reinforcement"]
                    )
                    ud_pdf(folder, *coords, d)
            else:
                blade_pattern(d, rows, *thickness, folder / "single-blade-stock.dxf")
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
    parser.add_argument("--database", type=Path, help="NACA polar CSV in Wytse format")
    args = parser.parse_args()
    result = run(Design.read(args.config), args.output, args.cured_mm, args.database)
    print(json.dumps(result["selected"], indent=2))
    print(f"Preliminary design only. See {args.output.resolve()}")
