# prop-design

Single-point marine propeller design and STEP export. This is a preliminary
engineering model. The reference case is for software testing and CAD review.
It has no validated performance or structural rating.

## Credits

Wytse de Vries developed the original Python propeller design program that
inspired this project. His work included an OpenProp-based lifting-line
optimizer, database-driven airfoil selection and blade bending calculations.
The default solver implements his propeller algorithm using vectorized NumPy.
See [reproducible comparison](validation/README.md) for the numerical checks.

## Run

Use Python 3.11+ with Git, CMake and a C compiler. Tested with Python 3.12
and Apple Clang on Apple Silicon. Run from the repository root.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -U pip cmake
if [ "$(uname)" = Darwin ]; then
    export CC=clang SDKROOT="$(xcrun --show-sdk-path)"
    export CPATH="$PWD/compat/macos${CPATH:+:$CPATH}"
fi
python -m pip install -e '.[test]'
pytest -q
prop-design examples/reference.toml -o output
```

The pinned [xfoil-c](https://github.com/Maarten88/xfoil-c) dependency builds
from source. The macOS header maps its two C11 initialization primitives to
pthread_once. No external XFOIL executable or private profile data is required.

Use an empty output directory. The supplied 260 mm reference is a fit
check. It deliberately exits with a nonzero status if the unmodified foil
does not fit or a pattern exceeds one A4 sheet. Check `design.json` for the
errors and review files that were still possible.

## Shaft, carbon and cap

The Scout shaft drawing defines a 27 mm large end and 26 mm long cone.
Set `overhang_mm` in the taper settings. A 3 mm overhang with the 26 mm
hub and 3.3 degree half-angle gives a 26.654 to 23.656 mm bore with
23 mm nominal contact. The overhang is measured beyond the shaft's small
end. The model does not check tolerances, preload or thread engagement.

In `examples/efoil.toml`, `match_root = true` sizes both cone and hub
to the axial extent of the unscaled covered root, rounded up to 0.01 mm.
The blade is centred axially. The 3 mm overhang reduces contact length.
This case uses the historical 37.438 mm flow diameter inferred from STEP.

The reinforcement starts with one 1 m length of 12K tow. Its volume is
represented as an equivalent uniform layer over the conical bore. The
calculation assumes 800 tex, 1.80 g/cm³ fibre density and the configured fibre volume fraction.
The efoil case uses 50% and an explicit 0.23 mm cured UD thickness.
The 200 gsm twill thickness is calculated separately (0.222 mm).
Each continuous UD path carries half of the inner foil area remaining
after subtracting the twill. Dividing this area by the axial hub length
gives the estimated radial UD build on each flank. This is a material budget,
not a compression-mould flow prediction.

The printed cap defines `flow_diameter_mm` (60 mm). Only exposed blades
contribute to hydrodynamic loading. The covered span carries the resulting
shear to the carbon ring. Its additional bending moment is reported
separately. The cap itself is not a structural support or an exported solid.
The current model continues the inner foil under the cap without reducing
its axial dimensions. A fit error suppresses the complete propeller export.
Changing the covered fibre path requires a separate structural transition.

Set `root_fillet_mm` to blend the blade into the carbon hub (default 0,
efoil 0.6 mm). The fillet belongs to the assembly. The standalone blade
stops at the nominal hub. The mold uses the blended propeller. The extra
volume is shared equally by the UD blanks in their central region, with
no change to exposed twill or tow. The section stress model does not
resolve local stress at the fillet.

## OpenProp and profile selection

The propeller branch follows B. P. Epps, *OpenProp v2.4 Theory Document*
(2010), as implemented by Wytse. It iterates circulation and wake pitch
with Wrench influence matrices, hub images, viscous drag and the thrust
constraint. The Python API also accepts a torque constraint and radial
axial and swirl inflows in units of advance speed. See `openprop.solve`.
The original turbine branch is outside this marine propeller package.

The included 6,397-row database was generated independently with xfoil-c
by `python validation/grid.py`. To use Wytse's original table instead, run

```sh
prop-design examples/reference.toml --database /path/to/test_naca4_database.csv -o output/wytse
```

At 200 stations the program derives chord from Reynolds number, filters
by pressure, chord, thickness, both absolute bending stresses and ±10% lift,
then averages the ten highest lift-to-drag rows or all survivors if fewer.
Empty stations stop the design. Both stress limits default to 75 MPa for
comparison. These are illustrative values. Each limit applies to a bending
component about a local section axis. Neither is a measured laminate property.

Select smoothing in the top-level TOML settings. The default
`smoothing = "gaussian"` uses a five-sample standard deviation.
`smoothing = "wytse"` applies LOWESS followed by a fourth-degree B-spline
with five controls and an extra 20 mm chord control at the tip. This is
an absolute tip dimension from the original notebook. An optional
`trailing_gap_mm` blends a specified full trailing-edge gap into each section.
The example in [examples/efoil.toml](examples/efoil.toml) uses 0.5 mm.

After smoothing and thickness scaling, the same continuous NACA
four-digit sections feed xfoil-c and the CAD loft. Camber peaks at 40% chord.
The solver tries 160, 180, 140 and 200 panels before rejecting unconverged sections and recomputes shear, bending and
both stresses using the final drag and section inertia. Final pressure
violations are reported for review. Both example databases flag cavitation
at the reference point after thickness scaling. Do not use the example for
manufacture. Predicted thrust can differ from target because final section
drag and finite-station integration differ from the lifting-line assumptions.

## Output

- `circulation.csv` contains panel radii and widths in m, nondimensional G,
  induced velocities and speed in m/s, lift in N/m and flow angle in radians.
- `profiles.csv` records survivor counts, mean polar values, chord in m and
  candidate stresses in MPa. Final shear is in N, moments in N mm and
  final X and Y bending components in MPa.
- `sections.csv` contains final XFOIL data, chord and radius in mm, pitch in
  degrees and annular loads across all blades.
- `design.json` includes the database name, predicted performance,
  convergence, peak stresses and suction. Set pressure_margin_pa to local
  absolute pressure less vapour pressure.
- A passing fit produces `propeller.step` and `blade.step`. A failed fit
  produces only `blade.step` for the exposed blade. STEP exports are
  reimported and checked for volume and validity.
- For two blades, set `include_mold = true` as in the efoil example to
  export a four-body assembly in `propeller.step`. Hide the top mold (+Y)
  to see the propeller and plug. The block extends 8 mm beyond the tips
  and at least 6 mm beyond the other faces. The tapered plug extends to
  the ends of the block. The cavity uses nominal dimensions without print
  compensation. Set the flag to false for a standalone propeller.

  **Fit study only.** The efoil cavity locks near the roots and tips on a
  straight pull. Do not print as a reusable rigid mold. Run
  `python validation/mold_pull.py output/propeller.step` to check for
  collisions at 2 and 6 mm opening after plug removal. This is a sampled
  check and cannot certify release.
- `surface-ply.pdf` develops only the exposed blade skin. It uses a
  triangulated surface and local rigid fits to minimise stretch. Cut one 45° twill ply per
  blade for the upper face only. The lower face is entirely UD. There is no trim allowance or hub
  skin. Double curvature means some distortion is unavoidable.
- `ud-plies.pdf` provides one template for both identical blanks. Cut two
  and route them tip to tip on opposite sides of the cone.
- Dashed lines indicate fibre directions. Print both landscape A4 PDFs
  at 100% without scaling. Oversized patterns raise an error.
