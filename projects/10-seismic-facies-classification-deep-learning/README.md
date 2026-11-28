# 10 · Seismic Facies Classification Using Deep Learning

> **Status: planned.** No implementation or results yet. The sections below define the research question, proposed methods and validation cases.

| | |
|---|---|
| Research stage | 5 · Scientific ML |
| Development priority | High, after the attribute methods in Projects 02, 03 and 06 |
| Tools | PyTorch, scikit-learn, segyio, NumPy, OpenCV |

## Research question
Does a CNN/U-Net classify seismic facies better than classical attribute-based classifiers, and does it generalise to unseen parts of a survey?

## Objectives
1. Prepare labelled patches from the F3 facies benchmark (train/test split by *location*, not random, to avoid leakage).
2. Baseline: texture (GLCM), amplitude and frequency attributes → random forest / SVM.
3. Implement a patch CNN and a U-Net in PyTorch; train with class weighting.
4. Evaluate per-class F1 and spatial generalisation; analyse failure regions.

## Implementation plan
- [ ] GLCM texture features
- [ ] Patch extraction with spatial splits
- [ ] U-Net (reuse Project 03)
- [ ] Metrics: confusion matrix, per-class F1, mean IoU

## Validation plan (known-answer tests → `tests/`)
- [ ] Controlled synthetic facies with known, distinguishable classes: compare against a simple baseline and report classification errors
- [ ] Train/test leakage check: random vs spatially blocked split, so the gap is reported honestly
- [ ] Compare with published F3 results only when labels, spatial splits and evaluation metrics match

## Planned figures
- Inline section: truth vs prediction
- Confusion matrices: baseline vs CNN
- Generalisation by distance from the training region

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
