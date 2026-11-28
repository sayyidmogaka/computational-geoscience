# Data sources: 01 · 3D Digital Rock Image Processing and Pore Network Characterization

## v0.1: synthetic (no download)
`compgeo.synthetic.blobs3d` (Gaussian random field, thresholded) produces the truth; `ct_forward_model` adds blur and noise. The committed results use synthetic inputs only. A fresh run should be checked in a documented environment before claiming exact reproduction.

## Candidate real datasets

### 1. Imperial College 2015 micro-CT set (start here)
- **Samples:** Bentheimer, Doddington (sandstone); Estaillades, Ketton (carbonate), 1000³ each, already segmented, with a `.mhd` header (the `.mhd` holds shape and voxel size).
- **Voxel size:** Bentheimer 3.0035 µm, Doddington 2.6929 µm, Estaillades 3.31136 µm, Ketton 3.00006 µm.
- **Bonus:** Bentheimer and Ketton come with Navier–Stokes velocity fields, giving a reference permeability for checking `flow.network_permeability` and 01b.
- **Where:** Imperial College London, Pore-Scale Modelling group, "Micro-CT images and networks".

### 2. 11 Sandstones (Digital Porous Media / DRP project 317)
- 11 sandstones from Kocurek Industries; 1000³ at 2.25 µm; raw, filtered and segmented versions.
- **Lab porosity and permeability** for the same samples: an independent comparison for Project 01.
- Licence ODC-BY 1.0, doi:10.17612/f4h1-w124. The archive is ~41 GB, so download one or two samples first.
- Cite: Lucas-Oliveira, E., Barsi-Andreeta, M., Neumann, R. F., Trevizan, W. A., Steiner, M. B., Bonagamba, T. J. (2022). Micro-computed tomography of sandstone rocks: raw, filtered and segmented datasets. *Data in Brief* 41, 107893.

### 3. Browse more on the Digital Porous Media Portal
https://digitalporousmedia.org/ (the Digital Rocks Portal, renamed). Search "sandstone", "carbonate", "Berea", "Bentheimer". Note each project's licence and DOI.

## Loading
```python
from compgeo import io
vol = io.load_raw("data/Bentheimer_1000c_3p0035um.raw", shape=(1000, 1000, 1000), dtype="uint8")
sub = io.crop_centre(vol, 300)          # start small: 300³ runs in minutes on a laptop
```
Then:
```bash
python run_pipeline.py --raw data/<file>.raw --shape 1000 1000 1000 --voxel 3.0035e-6 --size 300
```

**Always look at one slice first** (`plt.imshow(vol[500])`). A wrong shape, dtype or byte order shows up immediately as stripes or shearing.

**Segmented vs grey-scale:** the `--raw` option currently treats its input as grey-scale and runs denoising and thresholding. It has no binary-input switch. For an already segmented dataset, add and validate a path that preserves the supplied mask before using it as a reference; do not assume stage B can be skipped through the current CLI. Confirm the pore/grain encoding, axis order and voxel size from the chosen dataset metadata.

## Local folder
Keep downloaded volumes in `data/` (git-ignored). Record the source DOI, dataset version, selected sample, licence, download date, voxel size and every crop or preprocessing step. Dataset details above are selection notes; verify them against the source record before use.
