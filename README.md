# An Explicit Perimeter Term in the Neumann Pólya Inequality for Planar Convex Domains

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
Version 1.0.0 · December 18, 2026

## Summary

For every bounded open planar convex domain $\Omega \subset \mathbb{R}^2$ of area $A$ and perimeter $P$, we prove the explicit all-frequency Neumann Pólya inequality with a uniform perimeter surplus:
$$N_N^<(\lambda) \ge \frac{A\lambda}{4\pi} + \max\!\left\{10^{-36},\; 10^{-40} P\sqrt{\lambda}\right\} \qquad (\forall \lambda > 0),$$
with no unevaluated compactness constant and no aspect-ratio restriction, together with the sharper high-frequency estimate $N_N^<(\lambda) \ge \frac{A\lambda}{4\pi} + \frac{P\sqrt{\lambda}}{10000}$ for all $P\sqrt{\lambda} \ge 50000$, explicit eigenvalue strengthenings at every positive index, and sharp thin-rectangle limitations showing that the uniform constant cannot reach the full Weyl boundary coefficient $1/(4\pi)$.

## Build and verification

```sh
tectonic -X compile main.tex
cd verify && for s in certify_polygon.py verify_exact.py verify_identities.py verify_window.py; do python3 -B "$s"; done
```
