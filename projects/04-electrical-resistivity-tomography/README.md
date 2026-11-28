# 04 · Electrical Resistivity Tomography (ERT) Image Reconstruction

> **Status: planned.** No implementation or results yet. The sections below define the research question, proposed methods and validation cases.

| | |
|---|---|
| Research stage | 3 · Inversion |
| Development priority | High (groundwater/geothermal relevance in Kenya) |
| Tools | NumPy, SciPy (sparse), Matplotlib; pyGIMLi or SimPEG for comparison |

## Research question
How well can regularised inversion recover subsurface resistivity anomalies from noisy surface ERT data, and how do smoothness and sparsity priors change the picture?

## Objectives
1. Develop a DC resistivity forward model (∇·σ∇φ = −I δ), beginning with a clearly specified source geometry. Surface point electrodes over a 2D conductivity model require a 2.5D treatment; a purely 2D line-source model needs a different analytic reference.
2. Simulate Wenner / dipole–dipole surveys with realistic noise.
3. Implement Gauss–Newton inversion with Tikhonov (L2 smoothness) regularisation and an L-curve for choosing λ.
4. Compare with an L1 / total-variation (sparsity) prior for sharp boundaries; compare with pyGIMLi or SimPEG.

## Implementation plan
- [ ] FD Laplacian with variable conductivity (sparse matrix)
- [ ] Sensitivity (Jacobian) by adjoint or perturbation
- [ ] Gauss–Newton loop with line search
- [ ] L-curve

## Validation plan (known-answer tests → `tests/`)
- [ ] Homogeneous half-space: apparent resistivity = true resistivity for every array
- [ ] Point-source half-space potential φ = Iρ/(2πr), using a compatible 2.5D or 3D formulation
- [ ] Recover a known block anomaly: depth, size and resistivity error reported
- [ ] Cross-check against pyGIMLi/SimPEG on the same model

## Planned figures
- True model / pseudosection / inverted model
- L-curve
- Smooth vs sparse inversion of a sharp dyke

## Folder contents
| File | Purpose |
|---|---|
| `README.md` | Research plan and validation criteria |
| `REFERENCES.md` | Papers and books for this topic |
| `DATA_SOURCES.md` | Where to get data and how to load it |
| `data/` | Local data (git-ignored) |
| `run_pipeline.py`, `THEORY.md`, `figures/` | Added when the project is built |

## Completion criteria

A completed study will include a reproducible pipeline, relevant validation cases, documented data provenance, reported results and limitations, and a method explanation supported by references.
