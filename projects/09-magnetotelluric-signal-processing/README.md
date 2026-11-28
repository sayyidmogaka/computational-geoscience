# 09 · Magnetotelluric (MT) Signal Processing

> **Status: planned.** No implementation or results yet. The sections below define the research question, proposed methods and validation cases.

| | |
|---|---|
| Research stage | 3 · Signal processing → inversion |
| Development priority | Medium-high (geothermal exploration) |
| Tools | NumPy, SciPy, MTH5, mt_metadata, Matplotlib (Aurora / mtpy-v2 for comparison) |

## Research question
How robustly can MT impedance tensors be estimated from noisy natural-field time series, and how does cultural noise bias apparent resistivity and phase?

## Objectives
1. Process E and H field time series: detrend, window, FFT, decimation.
2. Estimate auto- and cross-spectra; least-squares impedance tensor Z(ω).
3. Compute apparent resistivity ρa = |Z|²/(ωμ₀) and phase; check against 1D layered-earth forward models.
4. Add cultural noise; implement robust (M-estimator) and remote-reference estimation and compare.

## Implementation plan
- [ ] Welch spectral estimation
- [ ] Impedance by least squares from cross-spectra
- [ ] 1D MT forward model (recursive impedance)
- [ ] Huber-weighted iteratively reweighted least squares

## Validation plan (known-answer tests → `tests/`)
- [ ] Homogeneous half-space: ρa = ρ and phase = 45° at all periods
- [ ] Synthetic time series from a known 1D model: recovered ρa and phase match the forward model
- [ ] Robust estimator suppresses injected outliers that bias ordinary least squares

## Planned figures
- Time series and spectra
- ρa and phase curves (OLS vs robust vs remote-reference)
- Effect of noise on curves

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
