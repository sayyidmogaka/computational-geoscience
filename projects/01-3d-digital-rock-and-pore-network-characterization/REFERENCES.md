# References: 01 · 3D Digital Rock Image Processing and Pore Network Characterization

General sources (InterPore, textbooks, software) are in [`../../REFERENCES.md`](../../REFERENCES.md).
Grouped by pipeline stage, in the order you meet them in the code.

## Reviews to read first
- Blunt, M. J., Bijeljic, B., Dong, H., Gharbi, O., Iglauer, S., Mostaghimi, P., Paluszny, A., Pentland, C. (2013). Pore-scale imaging and modelling. *Advances in Water Resources* 51, 197–216.
- Andrä, H. et al. (2013). Digital rock physics benchmarks. Part I: Imaging and segmentation; Part II: Computing effective properties. *Computers & Geosciences* 50, 25–32 and 33–43.
- Wildenschild, D., Sheppard, A. P. (2013). X-ray imaging and analysis techniques for quantifying pore-scale structure and processes in subsurface porous medium systems. *Advances in Water Resources* 51, 217–246.
- Bultreys, T., De Boever, W., Cnudde, V. (2016). Imaging and image-based fluid transport modeling at the pore scale in geological materials: a practical introduction to the current state-of-the-art. *Earth-Science Reviews* 155, 93–128.

## A–B · Imaging and segmentation (`synthetic.py`, `segmentation.py`)
- Otsu, N. (1979). A threshold selection method from gray-level histograms. *IEEE Trans. Systems, Man, and Cybernetics* 9(1), 62–66.
- Iassonov, P., Gebrenegus, T., Tuller, M. (2009). Segmentation of X-ray computed tomography images of porous materials: a crucial step for characterization and quantitative analysis of pore structures. *Water Resources Research* 45, W09415.
- Schlüter, S., Sheppard, A., Brown, K., Wildenschild, D. (2014). Image processing of multiphase images obtained via X-ray microtomography: a review. *Water Resources Research* 50, 3615–3639.
- Buades, A., Coll, B., Morel, J.-M. (2005). A non-local algorithm for image denoising. *CVPR 2005.*
- Vincent, L., Soille, P. (1991). Watersheds in digital spaces: an efficient algorithm based on immersion simulations. *IEEE TPAMI* 13(6), 583–598.

## C · Geometry and topology (`morphology.py`)
- Debye, P., Anderson, H. R., Brumberger, H. (1957). Scattering by an inhomogeneous solid. II. *Journal of Applied Physics* 28, 679–683. *(S₂ slope ↔ specific surface)*
- Torquato, S. (2002). *Random Heterogeneous Materials*, chapters 2–3. *(S₂, correlation functions)*
- Underwood, E. E. (1970). *Quantitative Stereology.* Addison-Wesley. *(S_v = 2 P_L)*
- Hildebrand, T., Rüegsegger, P. (1997). A new method for the model-independent assessment of thickness in three-dimensional images. *Journal of Microscopy* 185(1), 67–75. *(local thickness)*
- Lorensen, W. E., Cline, H. E. (1987). Marching cubes: a high resolution 3D surface construction algorithm. *SIGGRAPH '87*, 163–169.
- Vogel, H.-J., Weller, U., Schlüter, S. (2010). Quantification of soil structure based on Minkowski functions. *Computers & Geosciences* 36, 1236–1245. *(Euler characteristic, Minkowski functionals)*
- Bear, J. (1972). *Dynamics of Fluids in Porous Media*, chapter 1. *(REV)*

## D · Geodesic tortuosity (`tortuosity.py`)
- Sethian, J. A. (1996). A fast marching level set method for monotonically advancing fronts. *PNAS* 93(4), 1591–1595.
- Ghanbarian, B., Hunt, A. G., Ewing, R. P., Sahimi, M. (2013). Tortuosity in porous media: a critical review. *Soil Science Society of America Journal* 77, 1461–1477.
- Clennell, M. B. (1997). Tortuosity: a guide through the maze. *Geological Society, London, Special Publications* 122, 299–344.
- Gommes, C. J., Bons, A.-J., Blacher, S., Dunsmuir, J. H., Tsou, A. H. (2009). Practical methods for measuring the tortuosity of porous materials from binary or gray-tone tomographic reconstructions. *AIChE Journal* 55(8), 2000–2012.
The associated MEPhI thesis concerns geodesic tortuosity in porous media. Its exact title, year and repository link need confirmation before a formal citation is added. The thesis method has not yet been incorporated into this package.

## E · Pore networks and permeability (`flow.py`)
- Dong, H., Blunt, M. J. (2009). Pore-network extraction from micro-computerized-tomography images. *Physical Review E* 80, 036307.
- Gostick, J. T. (2017). Versatile and efficient pore network extraction method using marker-based watershed segmentation. *Physical Review E* 96, 023307. *(SNOW)*
- Gostick, J. et al. (2016). OpenPNM: a pore network modeling package. *Computing in Science & Engineering* 18(4), 60–74. https://openpnm.org/
- Gostick, J. T. et al. (2019). PoreSpy: a Python toolkit for quantitative analysis of porous media images. *JOSS* 4(37), 1296.
- Carman, P. C. (1937). Fluid flow through granular beds. *Transactions of the Institution of Chemical Engineers* 15, 150–166.
- Raeini, A. Q., Bijeljic, B., Blunt, M. J. (2017). Generalized network modeling: network extraction as a coarse-scale discretization of the void space of porous media. *Physical Review E* 96, 013312.

## Next steps (01b direct simulation, two-phase extension)
- Succi, S. (2001). *The Lattice Boltzmann Equation for Fluid Dynamics and Beyond.* Oxford.
- Krüger, T. et al. (2017). *The Lattice Boltzmann Method: Principles and Practice.* Springer.
- Mostaghimi, P., Blunt, M. J., Bijeljic, B. (2013). Computations of absolute permeability on micro-CT images. *Mathematical Geosciences* 45, 103–125.
- Osselin, F., *Mechanics and Physics of Porous Solids*, lecture notes (after Coussy & Vandamme): capillarity, retention curves, hysteresis, relative permeability. [PDF](https://users.fuw.edu.pl/~fosselin/Files/Other/Cours/unsaturated%20porous%20solid.pdf)
- *Fluid flow in porous media: useful facts* (capillary pressure, Leverett-J, Corey relative permeability, wettability indices). [jgmaas.com/scores/facts.html](https://jgmaas.com/scores/facts.html)
- Hilpert, M., Miller, C. T. (2001). Pore-morphology-based simulation of drainage in totally wetting porous media. *Advances in Water Resources* 24, 243–255. *(capillary pressure from local thickness: a natural next step from `local_thickness`)*

## Machine-learning extension (01c)
- Wu, J., Yin, X., Xiao, H. (2018). Seeing permeability from images: fast prediction with convolutional neural networks. *Science Bulletin* 63, 1215–1222.
- Santos, J. E. et al. (2020). PoreFlow-Net: a 3D convolutional neural network to predict fluid flow through porous media. *Advances in Water Resources* 138, 103539.

## Communities
- InterPore: https://interpore.org/ (conference, journal, InterPore Academy)
- Digital Porous Media Portal: https://digitalporousmedia.org/
