# Data sources: 05 · Fracture Detection and Network Connectivity Analysis

## v0.1: synthetic (no download)
`compgeo.synthetic.fracture_image` draws fractures from von Mises orientation sets on a textured background, with known traces and apertures. `compgeo.dfn.generate_dfn` makes Monte Carlo networks.

## Real data

### 1. Core photographs
A possible next dataset is a documented set of photographs from the department's teaching collection, subject to permission to use and publish the images.

**Photo protocol**
- Diffuse light (overcast daylight or two lamps at 45°); avoid glare on polished faces.
- Camera perpendicular to the slab, on a tripod or stack of books; no zoom distortion (step back, zoom slightly).
- A **scale bar** (ruler) and a **sample label** in every frame.
- Photograph dry *and* wetted (water darkens open fractures and increases contrast).
- Record the sample ID, lithology, location if known, and pixel size (mm/px from the ruler) in `data/samples.csv`.

Run it with:
```bash
python run_pipeline.py --image data/core_001.jpg --px 0.05
```
The current CLI fixes aperture contrast at 0.6, the synthetic value. A real-image workflow needs an explicit calibrated contrast parameter and a check that the missing-attenuation intensity model applies. Until then, treat aperture outputs as exploratory.

### 2. Fractured CT volumes
Search the Digital Porous Media Portal (https://digitalporousmedia.org/, formerly Digital Rocks Portal) for "fracture", "fractured granite", "shale fracture". Use slices for 2D, or extend `valleyness` to 3D (the Hessian is 3×3).

### 3. Outcrop trace maps
Published fracture trace maps (shapefiles or images in supplementary material of *Journal of Structural Geology* papers), or drone orthophotos of outcrops, to test the DFN statistics at field scale.

## Local folder
Keep source images in `data/` (git-ignored). Record source or sample ID, permission or licence, acquisition date, image scale, preprocessing and the annotation protocol. No real core image has been analysed in the committed results.
