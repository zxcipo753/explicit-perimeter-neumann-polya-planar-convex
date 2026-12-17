# Verification for the planar convex Neumann inequality

Run from this directory with Python 3.8 or later. No packages, network access,
input files, or generated data are required. Do not disable assertions.

```sh
set -e
for script in verify_identities.py verify_exact.py verify_window.py certify_polygon.py; do
    python3 -I -S -B "$script"
done
```

Each script also runs independently. `-I -S` isolates the interpreter from
user settings and site packages, and `-B` avoids writing bytecode.

- `verify_identities.py` checks polynomial identities for the reflected wave,
  slice integrals, and eigenvalue inversion.
- `verify_exact.py` checks the trigonometric bounds, 9,501 chord polynomial
  evaluations, geometric thresholds, and slicing estimates. The disk, wedge,
  and finite trace calculations are supplementary.
- `verify_window.py` bounds the strip exponent over 1,750 **closed cells**.
  It checks each row of the table in Section 7.4, including the maximizing
  left endpoints. The global upper enclosure is
  `338246505760737/5000000000000` on the cell starting at `0.1654`.
- `certify_polygon.py` computes lower bounds for five individual polygon and
  frequency pairs at two precisions. These examples are not premises of the
  uniform estimates.

The finite comparisons use integers and rational arithmetic. The scripts
check these computations, not the analytic proof or the spectrum of every
convex domain.
