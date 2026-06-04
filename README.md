# XPOWFEM — 2D MATLAB Implementation

**Extended Polynomial Orthogonal Weighted Finite Element Method**  
Numerical benchmarks for Section 6 of the paper:

> E. Atamni, O. Koubaiti — *XPOWFEM: A Weighted Enriched Finite Element Framework for Crack Problems with Uniform Fredholm Stability and Three-Dimensional Stress-Intensity-Factor Evaluation*, submitted to *Computers & Structures*, 2026.

---

## Description

This repository contains the MATLAB implementation of the XPOWFEM method for two-dimensional elliptic crack problems. The code reproduces all numerical results reported in Section 6 of the paper, including convergence rates, conditioning behavior, and discrete Fredholm stability (inf-sup constant).

The method combines:
- a weighted variational formulation in broken weighted Sobolev spaces W¹·²_α(Ω),
- a Heaviside partition-of-unity enrichment for crack discontinuities,
- polynomial bases orthogonal with respect to the distance-based weight ρ^α.

---

## Contents

| File | Description |
|---|---|
| `code-xpowfredholm.m` | Main MATLAB script — all configurations and figure generation |

### Numerical configurations

| Config | Geometry | α values | Solution |
|---|---|---|---|
| 1 | Straight crack — corner singularity, domain (0,1)² | 0.30, 0.60, 0.90 | u = r^α cos(αθ) |
| 2 | Inclined crack 45°, domain (0,2)² | 0.60 | u = r^α cos(αθ) |
| 3 | Curved crack (sinusoidal), domain (0,1)², A = diag(2,1) | 0.50 | manufactured smooth |

### Outputs

Each configuration produces:
- Weighted L²_α error vs h (log-log)
- Weighted energy error vs h (log-log)
- Spectral condition number κ(K_α) vs h (log-log)

Section 6.4 additionally computes the discrete inf-sup constant β_h via generalized eigenvalue problem K_α v = λ M_α v.

---

## Requirements

- MATLAB R2020b or later (no additional toolboxes required)
- The `eigs` function (built-in Sparse) is used for the inf-sup computation

---

## Usage

```matlab
XPOWFEM_Section6()
```

This runs all three configurations and Section 6.4 (Fredholm stability), then generates five publication-quality figures saved as `fig_beta.pdf`, `fig_config1.pdf`, `fig_config2.pdf`, `fig_config3.pdf`, and `fig_summary.pdf`.

Mesh sizes used: h ∈ {1/8, 1/16, 1/32, 1/64}.  
Enrichment radius: r_enr = 3h.  
Gauss quadrature: 5×5 points per element.

---

## Notes on implementation

- The crack front S is placed at a corner of the domain so that ρ = dist(x, S) > 0 at all interior quadrature points, avoiding quadrature singularity.
- The enrichment function matches the exact solution (μ = α for Configs 1–2; μ = α/2 for Config 3).
- The weighted source term f is computed by finite differences on the flux q = ρ^α A ∇u (step size 10⁻⁵).
- κ(K_α) reported in Figures 2–4 is the spectral condition number of K_α computed via `condest`. This is a complementary numerical indicator; the theoretical bound of Theorem 5.5 concerns the generalized condition number κ(K_α, M_α).

---

## Citation

If you use this code, please cite:

```
E. Atamni, O. Koubaiti,
XPOWFEM: A Weighted Enriched Finite Element Framework for Crack Problems
with Uniform Fredholm Stability and Three-Dimensional Stress-Intensity-Factor Evaluation,
submitted to Computers & Structures, 2026.
```

---

## License

This code is released under the [MIT License](LICENSE).

---

## Contact

El Houssin Atamni — elhoussinatamni@gmail.com  
Laboratory of Pure Mathematics and Applications (LMPA)  
Faculty of Sciences and Techniques, Errachidia — University Moulay Ismail, Morocco
