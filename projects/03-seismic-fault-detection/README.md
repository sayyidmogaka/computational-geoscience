# 03 · Seismic Fault Detection Using Image Processing

> **Status: planned.** No implementation or results yet. The sections below define the research question, proposed methods and validation cases.

| | |
|---|---|
| Research stage | 1–2 · Image processing → 5 · ML |
| Development priority | High |
| Tools | NumPy, SciPy, scikit-image, OpenCV, PyTorch, segyio |

## Research question
Can classical image-processing attributes (edges, structure tensor, coherence) detect faults in seismic sections as well as a CNN, and where does each fail?

## Objectives
1. Compute Sobel/Canny edge maps on seismic sections; see why they respond to reflectors, not just faults.
2. Estimate in-plane reflector orientation using `compgeo.fractures.structure_tensor_orientation` as a starting point. True 3D dip and azimuth will require a 3D tensor implementation.
3. Implement semblance/coherence (eigenstructure coherence) attributes.
4. Train a small 2D U-Net on synthetic fault data; compare it with the attributes on F3.

## Implementation plan
- [ ] Sobel kernels by convolution
- [ ] Structure tensor (already in `compgeo`)
- [ ] Semblance over a sliding window
- [ ] U-Net in PyTorch (encoder/decoder, skip connections)

## Validation plan (known-answer tests → `tests/`)
- [ ] Synthetic layered model with a known planar fault (dip, throw): detection precision/recall against truth
- [ ] Structure-tensor dip equals the known dip of synthetic reflectors
- [ ] Coherence = 1 on a perfectly continuous synthetic section

## Planned figures
- Seismic section + coherence + U-Net probability
- Precision–recall curves for each method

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
