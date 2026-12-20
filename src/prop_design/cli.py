import argparse
import csv
import json
from dataclasses import asdict, replace
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from . import design, solver
from .config import Design
from .laminate import carbon_ring, reinforcement


def run(d, output, thickness=None, database=None, *, preliminary=False):
    from .geometry import (
        accurate_volume,
        assemble,
        build_blade,
        export_checked,
        root_bounds,
    )

    output = Path(output)
    if output.exists() and any(output.iterdir()):
        raise ValueError("Choose an empty output directory to avoid mixing runs")
    if d.layup:
        thickness = thickness or d.layup.thicknesses
        if not all(np.isfinite(v) and v > 0 for v in thickness):
            raise ValueError("Expected positive cured thicknesses")
    elif thickness:
        raise ValueError("Cured thicknesses require a layup")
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
    blade, extended = build_blade(d, best.get("naca"), rows)
    if d.taper.match_root:
        import cadquery as cq

        # Include the covered root. Round outwards to 0.01 mm for CAD clearance.
        covered_root = extended.intersect(
            cq.Solid.makeCylinder(
                d.flow_mm / 2, 2 * d.diameter_mm, (0, 0, -d.diameter_mm)
            )
        )
        bbox = covered_root.BoundingBox()
        lo, hi = bbox.zmin, bbox.zmax
        length = float(np.ceil((hi - lo) * 100) / 100)
        d = replace(d, taper=replace(d.taper, length_mm=length, shaft_length_mm=length))
        shift = (0, 0, -(lo + hi) / 2)
        blade = blade.translate(shift)
        extended = extended.translate(shift)
    data = carbon_ring(d, blade, thickness[0] if thickness else 0)
    covered = (d.flow_mm - data["carbon_large_mm"]) / 2
    if not preliminary:
        data["covered_loads"] = {
            axis + "_nmm": float(audit["M" + axis][0] + covered * audit["V" + axis][0])
            for axis in ("a", "t")
        }
    errors = []
    try:
        full, prop = assemble(d, blade, extended, data)
    except ValueError as exc:
        errors.append(str(exc))
        prop = None
    summary = {
        "inputs": asdict(d),
        "selected": best,
        **extra,
        "errors": errors,
        "flow_diameter_mm": d.flow_mm,
        "covered_span_mm": covered,
        "root_z_mm": root_bounds(d, blade),
        "bore_large_mm": d.taper.max_diameter_mm,
        "engagement_mm": d.taper.length_mm - d.taper.overhang_mm,
        "bore_small_mm": d.taper.small_mm,
        "exposed_blade_mm3": blade.Volume(),
        "reinforcement": data,
        "propeller_mm3": accurate_volume(prop) if prop else None,
        "surface_g_m2": d.layup.twill_g_m2 if d.layup else 200,
        "surface_deg": 45,
        "surface_coverage": "upper only",
        "screening_only": True,
        "analysis_scope": "Nominal solver sections before CAD fairing",
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        folder = Path(tmp)
        export_checked(
            full if prop else blade,
            folder / "blade.step",
        )
        if prop:
            if d.include_mold:
                # Use the same trimmed STEP surfaces the CAD user receives.
                import cadquery as cq

                from .mold import export_mold

                export_checked(prop, folder / "propeller.step")
                export_mold(
                    d,
                    cq.importers.importStep(str(folder / "blade.step")).val(),
                    cq.importers.importStep(str(folder / "propeller.step")).val(),
                    folder / "propeller.step",
                )
                summary["mold"] = (
                    "Fit study only. Check undercuts before printing. Straight pull interferes on the efoil case."
                )
            else:
                export_checked(prop, folder / "propeller.step")
        for name, table in tables.items():
            with (folder / name).open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(table)
                writer.writerows(zip(*table.values(), strict=True))
        if thickness:
            from .patterns import charge, surface_pdf, ud_pdf

            reinforcement(d, blade, summary["propeller_mm3"], *thickness, data)
            summary.update(surface_cured_mm=thickness[0], ud_cured_mm=thickness[1])
            try:
                surface_pdf(folder, d, blade)
            except ValueError as exc:
                errors.append(f"Surface ply: {exc}")
            if d.blades == 2:
                try:
                    coords = charge(d, rows, blade, *thickness, data)
                    if prop:
                        ud_pdf(folder, *coords, d)
                    else:
                        from .patterns import a4_layout

                        a4_layout(data["ud_max_width_mm"], data["ud_length_mm"])
                except ValueError as exc:
                    errors.append(f"UD ply: {exc}")
        summary["status"] = "blocked" if errors else "complete"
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
    if errors:
        raise ValueError("\n".join(errors))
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
        help="Measured cured twill and UD thicknesses in mm",
    )
    parser.add_argument("--database", type=Path, help="NACA polar CSV in Wytse format")
    args = parser.parse_args()
    try:
        result = run(
            Design.read(args.config), args.output, args.cured_mm, args.database
        )
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(result["selected"], indent=2))
    print(f"Preliminary design only. See {args.output.resolve()}")
