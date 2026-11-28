# 08 · Geophysical Well Log Signal Processing

> **Status: planned.** No implementation or results yet. The sections below define the research question, proposed methods and validation cases.

| | |
|---|---|
| Research stage | 3 · Signal processing |
| Development priority | Medium-high (petrophysical interpretation and reservoir engineering) |
| Tools | lasio, pandas, NumPy, SciPy, ruptures, scikit-learn, Matplotlib |

## Research question
How can noisy, incomplete well logs be cleaned and segmented automatically into lithological units, and how reliable are the boundaries?

## Objectives
1. Read LAS files (lasio); QC: spikes, missing intervals, unit checks, depth alignment.
2. Despike (median / Hampel filter) and smooth in the depth domain; compare with Fourier low-pass.
3. Cross-correlate repeated logs to recover depth shifts between runs. Between-well correlation requires separate geological constraints.
4. Detect lithological boundaries by change-point detection (PELT) and compare with labelled lithology (FORCE 2020).

## Implementation plan
- [ ] Hampel filter
- [ ] Depth cross-correlation alignment
- [ ] Binary segmentation / PELT cost function
- [ ] Basic petrophysics: Vshale from GR, density porosity

## Validation plan (known-answer tests → `tests/`)
- [ ] Synthetic blocky log with known boundaries + noise: boundary F1 within tolerance
- [ ] Despiking removes injected spikes without shifting boundaries
- [ ] Known depth shift recovered by cross-correlation
- [ ] Petrophysical formulas checked against worked textbook examples

## Planned figures
- Raw vs cleaned log track
- Detected vs labelled boundaries
- Cross-plot (density–neutron) coloured by unit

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
