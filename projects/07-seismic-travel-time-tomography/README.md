# 07 · Seismic Travel-Time Tomography

> **Status: planned.** No implementation or results yet. The sections below define the research question, proposed methods and validation cases.

| | |
|---|---|
| Research stage | 3 · Inversion |
| Development priority | Very high: reuses the FMM from Project 01 |
| Tools | NumPy, SciPy (sparse, `lsqr`), scikit-fmm, Matplotlib; PyVista for 3D |

## Research question
How well can a velocity model be reconstructed from first-arrival travel times, and how do ray coverage, noise and regularisation limit resolution?

## Objectives
1. Forward-model first-arrival times by solving the eikonal equation |∇T| = 1/v with Fast Marching. This uses the same eikonal framework as Project 01, extended to spatially varying speed and point sources.
2. Trace rays by following −∇T back to the source.
3. Assemble the sensitivity matrix (ray-path lengths per cell) and solve the linearised problem with damped least squares / LSQR.
4. Iterate (non-linear tomography); run checkerboard resolution tests; compare against the true model.

## Implementation plan
- [ ] Eikonal forward model (skfmm `travel_time`)
- [ ] Ray tracing by gradient descent on T
- [ ] Sparse G matrix
- [ ] LSQR with damping and smoothing

## Validation plan (known-answer tests → `tests/`)
- [ ] Constant-velocity model: travel time = distance / v
- [ ] Two-layer model: refracted head-wave times match the analytic formula
- [ ] Checkerboard test: recovered pattern and resolution length reported
- [ ] Report noise-free recovery error, ray coverage and regularisation bias; coverage alone does not guarantee a unique model

## Planned figures
- True vs recovered velocity
- Ray coverage density
- Checkerboard resolution test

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
