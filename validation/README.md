# Comparison with Wytse de Vries's Python program

The reference run uses the original Python functions and original 33,520-row
CSV with the same inputs as the port. Both use a 55 mm hub, 260 mm diameter,
two blades, 1,750 rpm, 8 m/s, 410 N, 70 panels and a 100 kPa pressure margin.
The separate torque case specifies 22 N m. Both circulation solves converge
in six iterations. The comparison uses the notebook's first chord bounds
(5 mm minimum, maximum increasing from 40 to 80 mm). Its later chord table
evaluates beyond the 110 mm radius for which it was defined.

| Compared values | Maximum absolute difference |
|---|---:|
| Nondimensional circulation, thrust specified | 4.48e-15 |
| Nondimensional circulation, torque specified | 6.64e-15 |
| Induced velocity components | 3.06e-12 m/s |
| Axial and tangential force per length | 6.45e-10 N/m |
| Local bending moments away from free tip | 2.90e-9 N mm |
| Mean selected chord across 200 stations | 6.51e-14 m |
| Mean selected thickness and camber ratios | 5.56e-17 |
| Candidate bending stresses away from free tip | 2.73e-10 MPa |

The original label-based pandas assignment leaves a small free-tip residual
(e.g. 0.0572 N mm about X). The port explicitly sets all tip loads to zero.
The comparison checks the correction separately. The original filter checks
only X. Adding the Y limit did not change the selected profiles in this case.
Tests exercise positive and negative overloads about each axis independently.

This is a numerical regression check through profile selection. The original
Windows XFOIL workflow and full notebook were not executed. The initial Gaussian smoothing option
replaces LOWESS and spline fitting. Final geometry, XFOIL performance and
solid-section stresses have no experimental validation. The bending checks
omit combined stress, fibre routing, material anisotropy, centrifugal loads,
hub contact, fatigue and process variation.

## Reproduce

From the repository root with the package installed, set W to a trusted local
copy of the original project. The adapter loads the original profile functions
without importing their plotting and CAD dependencies. It runs Python code
from that directory. Use Python 3.12 for the legacy environment.

```sh
W=/path/to/wytse
python -m venv build/legacy
build/legacy/bin/python -m pip install numpy==1.26.4 pandas==2.1.4 scipy==1.13.1
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$W" build/legacy/bin/python validation/original.py build/orig.npz
python validation/compare.py build/orig.npz "$W/test_naca4_database.csv"
```

## 160 mm efoil case

Run `python validation/efoil.py /path/to/BLADE_140624.stp` from the repository
root. This adapter expects the specific two-face control net of that file.
It recovers the blade sections before lofting by unwrapping the control
points about X. The outer radial spacing gives a nominal hub diameter
of 37.43836 mm. The file has 40 rows, consistent with the notebook's later
40-station override of the screenshot's 30. The adapter uses the original
endpoint sampling, rounded Reynolds and lift coefficients, and equal weights.
The flow and required lift come from the lifting line. XFOIL solves for
angle at required lift, then the adapter compares pitch with the STEP data.
This checks consistency of the design calculation, not measured performance.

| Quantity | Original screenshot | Control-net replay |
|---|---:|---:|
| Thrust (N) | 123.300628 | 123.301626 |
| Torque (N m) | 3.331577 | 3.331044 |
| Input power (W) | 1200.153841 | 1199.96165 |
| Output power (W) | 986.405024 | 986.413005 |
| Efficiency (%) | 82.189882 | 82.203711 |

Maximum pitch difference was 0.102 degrees or less. All five reported
quantities fall within the adapter's 0.1% relative regression tolerance.

A separate fresh design with Wytse's CSV and examples/efoil.toml uses
midpoint integration and newly selected sections. It assumes the notebook's
one-metre immersion, 1.5 thickness multiplier and initial chord bounds.
The screenshots do not identify the original selection settings completely.
At 30 stations Wytse smoothing gave 125.694 N and 81.877% efficiency.
Gaussian gave 125.677 N and 81.857%. At 40 stations the efficiencies were
81.872% and 81.851%. Both fresh designs flag cavitation. Neither reproduces
the original blade exactly. The example specifies hydrodynamic inputs only.
The historical hub contour and hardware are not defined by the blade shell.
