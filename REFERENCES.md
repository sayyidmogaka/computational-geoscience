# General references

These sources apply across the whole repository. Each project folder has its own
`REFERENCES.md` with the papers specific to that topic.

This is a working bibliography. A listed source may support a planned extension rather than an implemented method. Check the original publication and include a full citation when using it in a result or article.

---

## 1. Communities and societies

| Organisation | Why it matters for this portfolio | Link |
|---|---|---|
| **InterPore** (International Society for Porous Media) | Research community for porous-media experiments, modelling and computation; relevant to Projects 01 and 05. | https://interpore.org/ |
| **Society of Core Analysts (SCA)** | Symposium papers on special core analysis and digital rock (many proceedings are hosted at jgmaas.com/SCA). | https://www.scaweb.org/ |
| **Society of Petroleum Engineers (SPE)** | OnePetro library; student chapter activities. | https://www.spe.org/ |
| **Society of Exploration Geophysicists (SEG)** | *Geophysics*, *The Leading Edge*, SEG Wiki and open data (Projects 02–04, 06–10). | https://seg.org/ |
| **European Association of Geoscientists & Engineers (EAGE)** | Conferences; *Geophysical Prospecting*. | https://www.eage.org/ |

## 2. Data portals (details in `DATA_SOURCES.md`)

- **Digital Porous Media Portal (DPM)**, formerly the **Digital Rocks Portal (DRP)**: https://digitalporousmedia.org/ (legacy: https://www.digitalrocksportal.org/). Launched in 2015 as an open repository of 2D/3D images (X-ray CT, micro-CT, FIB-SEM, SEM) of porous materials, mostly rocks and soil. Hosted at TACC and run from UT Austin. The renaming reflects its expansion to engineered porous materials.
  - Prodanovic, M., Esteva, M., Hanlon, M., Nanda, G., Agarwal, P. (2015). *Digital Rocks Portal: a repository for porous media images.* doi:10.17612/P7CC7K
  - Prodanović, M. et al. (2023). *Digital Rocks Portal (Digital Porous Media): Connecting data, simulation and community.* E3S Web of Conferences 367, 01010 (SCA 2022). doi:10.1051/e3sconf/202336701010

## 3. Lecture notes and practical references

| Source | What it covers | Use it for |
|---|---|---|
| F. Osselin, *Mechanics and Physics of Porous Solids*, lecture notes based on courses by O. Coussy and M. Vandamme. [PDF](https://users.fuw.edu.pl/~fosselin/Files/Other/Cours/unsaturated%20porous%20solid.pdf) | Detailed slides on the unsaturated porous solid: surface energy vs surface stress, Young–Dupré wettability, Laplace law and Jurin capillary rise, retention curves (van Genuchten), drainage vs imbibition hysteresis and the ink-bottle effect, mercury intrusion porosimetry, Bishop parameter, relative permeability, capillary trapping, three-phase flow with Stone I | Project 01 extension to two-phase flow (capillary pressure from local-thickness / MICP simulation); background for the planned capillarity extension |
| *Fluid flow in porous media: useful facts* (SCORES pages). [jgmaas.com/scores/facts.html](https://jgmaas.com/scores/facts.html) | Quick facts on displacement: wettability, residual saturations, capillary pressure and hysteresis, Amott and USBM indices, Leverett-J, Darcy permeability, Corey relative permeability, mobility ratio and fingering, capillary and Bond numbers, spreading coefficient | Sanity-checking SCAL-type numbers; a bridge from pore-scale results to reservoir engineering (reservoir-engineering context) |
| IHS (S&P Global) *Harmony* reference materials. [Link](https://www.ihsenergy.ca/support/documentation_ca/Harmony/content/html_files/reference_material/reference_materials.htm?tocpath=Reference%20Materials%7C_____0) | Reference section of the Harmony well-performance software: analysis-method theory, calculations and correlations for reservoir and fluid properties, general concepts | Well-performance and fluid-property correlations; useful context for Project 08 (well logs) and for reservoir-engineering framing in blog posts |
| OpenPNM documentation. https://openpnm.org/ | Open-source framework for pore-network simulations (verify the version used for a comparison) | Cross-checking the hand-written network solver in `compgeo.flow` (Project 01); multiphase drainage later |

## 4. Core textbooks

**Porous media & digital rock**
- Bear, J. (1972). *Dynamics of Fluids in Porous Media.* Elsevier (Dover reprint).
- Dullien, F. A. L. (1992). *Porous Media: Fluid Transport and Pore Structure*, 2nd ed. Academic Press.
- Torquato, S. (2002). *Random Heterogeneous Materials: Microstructure and Macroscopic Properties.* Springer.
- Blunt, M. J. (2017). *Multiphase Flow in Permeable Media: A Pore-Scale Perspective.* Cambridge University Press.
- Coussy, O. (2004). *Poromechanics.* Wiley.
- Sahimi, M. (2011). *Flow and Transport in Porous Media and Fractured Rock*, 2nd ed. Wiley-VCH.

**Image analysis**
- Gonzalez, R. C., Woods, R. E. (2018). *Digital Image Processing*, 4th ed. Pearson.
- Soille, P. (2003). *Morphological Image Analysis*, 2nd ed. Springer.
- Serra, J. (1982). *Image Analysis and Mathematical Morphology.* Academic Press.

**Signal processing & geophysics**
- Oppenheim, A. V., Schafer, R. W. (2010). *Discrete-Time Signal Processing*, 3rd ed. Pearson.
- Mallat, S. (2009). *A Wavelet Tour of Signal Processing*, 3rd ed. Academic Press.
- Yilmaz, Ö. (2001). *Seismic Data Analysis.* SEG.
- Telford, W. M., Geldart, L. P., Sheriff, R. E. (1990). *Applied Geophysics*, 2nd ed. Cambridge.

**Inverse problems & numerics**
- Aster, R. C., Borchers, B., Thurber, C. H. (2018). *Parameter Estimation and Inverse Problems*, 3rd ed. Elsevier.
- Menke, W. (2018). *Geophysical Data Analysis: Discrete Inverse Theory*, 4th ed. Academic Press.
- Sethian, J. A. (1999). *Level Set Methods and Fast Marching Methods.* Cambridge.
- LeVeque, R. J. (2007). *Finite Difference Methods for Ordinary and Partial Differential Equations.* SIAM.

**Machine learning**
- Goodfellow, I., Bengio, Y., Courville, A. (2016). *Deep Learning.* MIT Press. https://www.deeplearningbook.org/
- Bishop, C. M., Bishop, H. (2024). *Deep Learning: Foundations and Concepts.* Springer.

## 5. Software used across projects

| Package | Citation |
|---|---|
| NumPy | Harris, C. R. et al. (2020). Array programming with NumPy. *Nature* 585, 357–362. |
| SciPy | Virtanen, P. et al. (2020). SciPy 1.0. *Nature Methods* 17, 261–272. |
| scikit-image | van der Walt, S. et al. (2014). scikit-image: image processing in Python. *PeerJ* 2:e453. |
| PoreSpy | Gostick, J. T. et al. (2019). PoreSpy: a Python toolkit for quantitative analysis of porous media images. *JOSS* 4(37), 1296. |
| OpenPNM | Gostick, J. et al. (2016). OpenPNM: a pore network modeling package. *Computing in Science & Engineering* 18(4), 60–74. doi:10.1109/MCSE.2016.49 |
| scikit-fmm | https://github.com/scikit-fmm/scikit-fmm |
| NetworkX | Hagberg, A., Schult, D., Swart, P. (2008). Exploring network structure, dynamics, and function using NetworkX. *Proc. SciPy 2008.* |
| OpenCV | Bradski, G. (2000). The OpenCV Library. *Dr. Dobb's Journal.* |
| Matplotlib | Hunter, J. D. (2007). Matplotlib: a 2D graphics environment. *CiSE* 9(3), 90–95. |
