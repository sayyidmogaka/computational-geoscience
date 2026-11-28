# Computational Geoscience

Image analysis, pore-space geometry and fracture-network connectivity, with an emphasis on how numerical choices affect physical interpretation.

The current work consists of two synthetic studies: **3D digital rock characterisation** and **2D fracture detection and connectivity**. Both include executable pipelines, recorded results, figures and theory notes. Eight further projects are research plans; they do not yet contain implementations or results.

## Implemented studies

### 01 · Digital rock characterisation

[Project write-up](projects/01-3d-digital-rock-and-pore-network-characterization/README.md) · [Theory](projects/01-3d-digital-rock-and-pore-network-characterization/THEORY.md)

A synthetic porous medium is blurred and contaminated with noise, then segmented and characterised. The study compares surface-area estimates, computes geodesic tortuosity and examines the sensitivity of pore-network permeability to geometry.

In the recorded example, median filtering improves segmentation IoU from 0.817 to 0.927. The segmented and ground-truth volumes differ by about 2.3% in porosity and 22% in modelled permeability. These are results for one controlled synthetic example, not accuracy estimates for real rock.

![Synthetic micro-CT segmentation: image, filtering, histogram and errors against known pore space.](projects/01-3d-digital-rock-and-pore-network-characterization/figures/01_segmentation.png)

### 05 · Fractures and connectivity

[Project write-up](projects/05-fracture-detection-and-network-connectivity/README.md) · [Theory](projects/05-fracture-detection-and-network-connectivity/THEORY.md)

A synthetic core image is used to compare ridge filters and recover fracture branches, orientations and aperture estimates. A separate discrete fracture network (DFN) experiment examines how orientation and length distributions affect spanning connectivity.

The recorded Hessian-based detector reaches F1 = 0.91 with a 3-pixel spatial tolerance. The isotropic-stick experiment gives an interpolated transition near 5.64; finite-size effects, sampling uncertainty and boundary handling need further assessment before interpreting the agreement quantitatively.

![Synthetic fracture detection: source image, ridge responses and detected traces against the reference skeleton.](projects/05-fracture-detection-and-network-connectivity/figures/01_detection.png)

## Methods and validation

Custom implementations include histogram-based Otsu thresholding, FFT two-point correlation, a radius-based local-thickness calculation, a pore-network pressure solver, Hessian ridge enhancement and segment-intersection tests. Established libraries provide watershed segmentation, Fast Marching, SNOW2 network extraction, skeletonisation and other numerical operations. The code and theory notes identify these roles.

The validation suite includes analytic cases, geometric invariants, library comparisons and synthetic detection checks. Passing those checks supports the cases tested; it does not establish accuracy on natural samples. Public rock scans and independently annotated core images remain future validation work.

## Planned projects

Each planned project contains a research question, method outline, validation plan, references and candidate data sources.

- [02 · Seismic signal denoising and frequency analysis](projects/02-seismic-signal-denoising-and-frequency-analysis)
- [03 · Seismic fault detection](projects/03-seismic-fault-detection)
- [04 · Electrical resistivity tomography](projects/04-electrical-resistivity-tomography)
- [06 · Seismic wavelet and time-frequency analysis](projects/06-seismic-wavelet-and-time-frequency-analysis)
- [07 · Seismic travel-time tomography](projects/07-seismic-travel-time-tomography)
- [08 · Well-log signal processing](projects/08-well-log-signal-processing)
- [09 · Magnetotelluric signal processing](projects/09-magnetotelluric-signal-processing)
- [10 · Seismic facies classification](projects/10-seismic-facies-classification-deep-learning)

## Running the implemented projects

From the repository root:

```bash
conda env create -f environment.yml
conda activate compgeo
python -m pytest -q
python projects/01-3d-digital-rock-and-pore-network-characterization/run_pipeline.py
python projects/05-fracture-detection-and-network-connectivity/run_pipeline.py
```

Alternatively, install into an isolated Python environment with `python -m pip install -e ".[dev]"`. Dependency compatibility is still being reviewed; the declared versions have not yet been verified as a reproducible environment. Runtime depends on the environment and Monte Carlo settings.

The default pipelines generate synthetic inputs without downloads. Each writes figures and `results.json` into its own project folder, replacing existing outputs. Preserve those outputs before running a different configuration.

## Repository guide

- `src/compgeo/` — shared numerical methods and library interfaces.
- `tests/` — validation cases.
- `projects/` — project plans, implemented pipelines and their outputs.
- [DATA_SOURCES.md](DATA_SOURCES.md) — data provenance and candidate datasets.
- [REFERENCES.md](REFERENCES.md) — general references; topic-specific references live with each project.

## Author

**Sayyid Nyangwara Mogaka**  
Tutorial Fellow, Energy & Environmental Engineering, Mount Kenya University.  
M.Sc. Applied Mathematics & Informatics, MEPhI; B.Sc. Petroleum Engineering, Gubkin.

The digital-rock study connects to earlier work on geodesic tortuosity in porous media. Incorporating the thesis method and a complete thesis citation is planned.

## Licence and citation

Code is available under the [MIT licence](LICENSE). Dataset licences apply separately. Citation metadata is provided in [CITATION.cff](CITATION.cff).
