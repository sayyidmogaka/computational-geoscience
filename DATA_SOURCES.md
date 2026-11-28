# Data sources (all projects)

Each project folder has its own `DATA_SOURCES.md` with download and loading notes.
This is a selection list, not a record of datasets already analysed. The committed results for Projects 01 and 05 use synthetic inputs; the other projects are plans.

**Rules**
1. Raw data never goes into git (see `.gitignore`). Each project keeps a `data/` folder locally.
2. Record every dataset you use: source, version/date downloaded, licence, citation.
3. Default synthetic runs require no data download. Environment compatibility and regeneration of the committed outputs still need to be checked.

| Dataset | Projects | Content | Access & licence |
|---|---|---|---|
| **Digital Porous Media Portal** (formerly Digital Rocks Portal) | 01, 05 | Hundreds of micro-CT / FIB-SEM projects of rocks, soils, engineered media | https://digitalporousmedia.org/ (legacy: digitalrocksportal.org). Licence per project, often ODC-BY |
| **11 Sandstones: raw, filtered and segmented data**, DPM/DRP project 317 | 01 | 11 sandstones (Bandera Gray, Parker, Kirby, Bandera Brown, Berea Sister Gray, Berea Upper Gray, Berea, Castlegate, Buff Berea, Leopard, Bentheimer); 1000³ voxels at 2.25 µm; raw + filtered + segmented; **lab porosity & permeability** | ODC-BY 1.0; doi:10.17612/f4h1-w124. Full archive ~41 GB, so download single samples. Paper: Lucas-Oliveira et al. (2022), *Data in Brief* 41, 107893 |
| **Imperial College micro-CT images (2015)** | 01 | Bentheimer, Doddington (sandstone); Estaillades, Ketton (carbonate), 1000³, `.mhd` header; Bentheimer & Ketton also have Navier–Stokes velocity fields | Imperial College Pore-Scale Modelling group website, "Micro-CT images and networks" |
| Ferreira et al. (2023) full-scale plug tomographies | 01 | Sandstone & carbonate plugs + experimental porosity/permeability | *Scientific Data* 10:368; figshare+ doi:10.25452/figshare.plus.21375565 |
| **Candidate core photographs** (teaching collection) | 05 | Slabbed cores / hand specimens with scale bar | Obtain permission to use and publish photographs; record sample ID, lithology, acquisition conditions and photo scale |
| **SEG Open Data** | 02, 03, 06, 10 | Seismic surveys and benchmarks | https://wiki.seg.org/wiki/Open_data |
| **Netherlands F3 Block** | 03, 06, 10 | 3D seismic cube (North Sea), widely used for attributes, faults, facies | Via SEG Wiki / dGB Earth Sciences / TerraNubis; verify the licence of the chosen distribution |
| **F3 facies benchmark** (Alaudah et al. 2019) | 10 | Labelled facies volumes on F3 | https://github.com/yalaudah/facies_classification_benchmark |
| **FaultSeg3D synthetic training data** (Wu et al. 2019) | 03 | Synthetic seismic + fault labels | https://github.com/xinwucwp/faultSeg |
| **EarthScope (formerly IRIS) FDSN web services** | 02, 06, 09 | Earthquake waveforms; MT time series | https://ds.iris.edu/ (via ObsPy / MTH5) |
| **KNMI seismic data** | 02 | Dutch seismic network waveforms | https://rdsa.knmi.nl/ |
| **GFZ electromagnetic data repository** | 09 | Magnetotelluric & EM data | GFZ Geophysical Imaging section website |
| **FORCE 2020 lithology competition** (Norwegian Sea wells) | 08 | ~100 wells of logs with lithology labels | https://github.com/bolgebrygg/Force-2020-Machine-Learning-competition |
| **Equinor Volve data village** | 08 | Full field dataset: logs, seismic, production | Equinor Volve data sharing licence |
| **Kansas Geological Survey LAS files** | 08 | Thousands of public LAS logs | https://www.kgs.ku.edu/ |

## Kenya-relevant data to look for
Published supplementary material or a documented data-sharing collaboration could provide geothermal and groundwater case studies for Projects 04 and 09. Potential areas include Olkaria and Menengai. Access, permitted use, acquisition geometry and processing history must be established for any selected dataset. No such data is included in the present studies.

## Dataset record for future runs

For each selected dataset, record the source URL or DOI, creator, version, download date, licence and citation; identify the exact files and samples used. Include units, pore/grain encoding where relevant, spatial scale, crop coordinates, preprocessing and any independent measurements or labels. Public availability alone does not establish permission to redistribute the data.
