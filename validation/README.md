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
Windows XFOIL workflow and full notebook were not executed. Gaussian smoothing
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
