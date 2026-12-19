# prop-design

Single-point marine propeller design and STEP export. This is a preliminary
engineering model. The reference case is for software testing and CAD review.
It has no validated performance or structural rating.

## Credits

Wytse de Vries developed the original Python propeller design program that
inspired this project. His work included an OpenProp-based lifting-line
optimizer, database-driven airfoil selection and blade bending calculations.
The current package uses a separate blade-element solver described below.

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
total thrust, RPM, diameter and blade count. Hub length follows taper length.
The bore narrows along +Z from the large end at −length/2. The angle is measured
from the shaft axis. Use 1.65° if a drawing specifies a 3.3° included angle.
The hub is cylindrical with a through taper for friction drive. Bolt hardware,
seating detail, fillets and machining allowances are outside this model.

## Output

- `propeller.step` and `blade.step` contain single solids in mm. Each is
  reimported and checked for validity, solid count and volume.
- `design.json` records inputs, candidate failures, predicted shaft power,
  open-water efficiency, suction and CAD volumes.
- `sections.csv` lists radial midpoints. Thrust and torque are totals for
  each annulus across all blades. Pitch is the angle to the rotation plane.
  The first blade spans +X with its leading edge toward +Y and +Z.
- Optional `--cured-mm SURFACE UD` takes measured cured thicknesses per ply
  in mm and writes `ud-blade.dxf`. Use a separate output directory per run.

## Model limits

This implementation uses inverse blade elements with prescribed radial loading.
It does not reproduce OpenProp's circulation solver. Annular thrust is weighted
by radius, approximate Prandtl end losses and a low-radius correction, then
normalized to the specified total. Thus matching requested thrust is by
construction. Axial induction follows annular momentum. Swirl, chord and
viscous drag are iterated together using xfoil-c at local Reynolds number.
Each trial uses one NACA section family and one lift coefficient across the span.
Failed stations reject the trial. Minimum shaft power among converged trials
maximizes thrust × advance speed / shaft power for this grid.

Suction is −Cp_min times local dynamic pressure. Set pressure_margin_pa to
local absolute pressure less vapour pressure. The cavitation flag is a warning
only and flagged designs can win. The model omits cavitating flow, wake
variation, structural sizing, motor matching and off-design analysis. Compare
with independent calculations and measured data before using predictions.

The CAD loft uses planar, mid-chord-centred sections trimmed to hub and tip
cylinders. Inspect the root and trailing edge before any tooling work.

## Rolled UD stock

The layup assumption is one 200 g/m² surface ply at 45° over solid longitudinal
UD. At each station the estimated UD width equals (section area − perimeter ×
cured surface thickness) / cured UD thickness. The DXF is one blade's volume
estimate with fibres along X, starting at the hub OD. It excludes the hub,
bore routing, surface drape and process losses. It cannot be used as a continuous
tip-to-tip cutting template. That requires the fibre path around the taper,
measured compaction and mould trials to characterize redistribution.
