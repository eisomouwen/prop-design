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

Copy the example TOML for each boat. Specify advance speed at the propeller,
total thrust, RPM, diameter and blade count. Hub length defaults
to taper length. The 44 mm example hub accommodates the thicker blade roots.
It centers the 30 mm taper between straight bore extensions of 7 mm at each
end, each matching its adjacent taper diameter. The bore narrows along +Z.
The angle is measured from the axis. Confirm the shaft shoulder and bolt
clearances before adapting the example. There are no fillets, fastener
details or machining allowances.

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
- `propeller.step` and `blade.step` are reimported and checked for volume,
  validity and one solid each. The first blade spans +X with its leading
  edge toward +Y and +Z.
- Optional `--cured-mm SURFACE UD` takes measured cured thicknesses per ply
  in mm and writes `ud-blade.dxf`. Use a separate output directory per run.

## Rolled UD stock

The layup assumption is one 200 g/m² surface ply at 45° over solid longitudinal
UD. At each station the estimated UD width equals (section area − perimeter ×
cured surface thickness) / cured UD thickness. The DXF is one blade's volume
estimate with fibres along X, starting at the hub OD. It excludes the hub,
bore routing, surface drape and process losses. It cannot be used as a continuous
tip-to-tip cutting template. That requires the fibre path around the taper,
measured compaction and mould trials to characterize redistribution.

## Hub winding and stock estimate

The optional `[layup]` table in the example specifies a net length of 12K tow.
The 10 m example is for geometry review. Enter the actual winding length and
the supplier's linear density in tex (g/km). The 800 tex and 1.80 g/cm³
defaults correspond to the 12K Grafil 34-700 example in the
[Mitsubishi fibre table](https://www.m-chemical.co.jp/carbon-fiber/pdf/tow/Carbon%20Fiber%20Tow%20%28Continuous%20Fiber%29%2020240930.pdf).
[Easy Composites CF-UD-200](https://www.easycomposites.eu/200g-unidirectional-carbon-fibre-cloth)
uses the 24K version. Verify density for the actual twill and tow.

The model assumes a uniform radial build over the taper and both cylindrical
lands. Blade UD passes outside the winding. The wrap volume equals dry mass
divided by fibre density and target fibre volume fraction. At 60% and
1.80 g/cm³ each 200 g/m² ply contributes 0.185 mm. The same density and
compaction are assumed for all reinforcements. Measured `--cured-mm` values
override the twill and UD estimates. The external twill covers the hub ends
but excludes the bore. Skin volume uses area times thickness.

`hub-wrap.step` and `ud-and-skin.step` partition the complete propeller.
Use them in the same coordinate system. The material estimates in
`design.json` are net amounts before cutting losses. These solids describe
material volumes only. They do not predict tow trajectories, strength gains,
contact pressure or fibre redistribution during mould closure.
