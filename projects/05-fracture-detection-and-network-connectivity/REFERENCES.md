# References: 05 · Fracture Detection and Network Connectivity Analysis

General sources are in [`../../REFERENCES.md`](../../REFERENCES.md).

## Reviews and books to read first
- Bonnet, E., Bour, O., Odling, N. E., Davy, P., Main, I., Cowie, P., Berkowitz, B. (2001). Scaling of fracture systems in geological media. *Reviews of Geophysics* 39(3), 347–383.
- Adler, P. M., Thovert, J.-F., Mourzenko, V. V. (2012). *Fractured Porous Media.* Oxford University Press.
- Priest, S. D. (1993). *Discontinuity Analysis for Rock Engineering.* Chapman & Hall.
- Berkowitz, B. (2002). Characterizing flow and transport in fractured geological media: a review. *Advances in Water Resources* 25, 861–884.

## B · Ridge detection (`fractures.valleyness`, `flatten_illumination`)
- Frangi, A. F., Niessen, W. J., Vincken, K. L., Viergever, M. A. (1998). Multiscale vessel enhancement filtering. *MICCAI '98*, LNCS 1496, 130–137.
- Sato, Y. et al. (1998). Three-dimensional multi-scale line filter for segmentation and visualization of curvilinear structures in medical images. *Medical Image Analysis* 2(2), 143–168.
- Lindeberg, T. (1998). Edge detection and ridge detection with automatic scale selection. *International Journal of Computer Vision* 30(2), 117–156.
- Voorn, M., Exner, U., Rath, A. (2013). Multiscale Hessian fracture filtering for the enhancement and segmentation of narrow fractures in 3D image data. *Computers & Geosciences* 57, 44–53. *(Hessian filters applied to rock CT)*

## C · Traces, orientation, aperture
- Zhang, T. Y., Suen, C. Y. (1984). A fast parallel algorithm for thinning digital patterns. *Communications of the ACM* 27(3), 236–239. *(skeletonisation)*
- Matas, J., Galambos, C., Kittler, J. (2000). Robust detection of lines using the progressive probabilistic Hough transform. *Computer Vision and Image Understanding* 78(1), 119–137.
- Bigün, J., Granlund, G. H. (1987). Optimal orientation detection of linear symmetry. *Proc. ICCV*, 433–438. *(structure tensor)*
- Johns, R. A., Steude, J. S., Castanier, L. M., Roberts, P. V. (1993). Nondestructive measurements of fracture aperture in crystalline rock cores using X ray computed tomography. *Journal of Geophysical Research* 98(B2), 1889–1900.
- Ketcham, R. A., Slottke, D. T., Sharp, J. M. (2010). Three-dimensional measurement of fractures in heterogeneous materials using high-resolution X-ray computed tomography. *Geosphere* 6(5), 499–514.
- Healy, D. et al. (2017). FracPaQ: a MATLAB™ toolbox for the quantification of fracture patterns. *Journal of Structural Geology* 95, 1–16.

## D–E · Topology and intensity
- Dershowitz, W. S., Herda, H. H. (1992). Interpretation of fracture spacing and intensity. *Proc. 33rd US Symposium on Rock Mechanics*, 757–766. *(P10/P20/P21/P32 system)*
- Sanderson, D. J., Nixon, C. W. (2015). The use of topology in fracture network characterization. *Journal of Structural Geology* 72, 55–66.
- Mauldon, M., Dunne, W. M., Rohrbaugh, M. B. (2001). Circular scanlines and circular windows: new tools for characterizing the geometry of fracture traces. *Journal of Structural Geology* 23, 247–258.
- Terzaghi, R. D. (1965). Sources of error in joint surveys. *Géotechnique* 15(3), 287–304. *(orientation sampling bias)*

## G · DFN and percolation
- Bour, O., Davy, P. (1997). Connectivity of random fault networks following a power law fault length distribution. *Water Resources Research* 33(7), 1567–1583.
- Li, J., Zhang, S.-L. (2009). Finite-size scaling in stick percolation. *Physical Review E* 80, 040104(R). [doi:10.1103/PhysRevE.80.040104](https://doi.org/10.1103/PhysRevE.80.040104). *(Infinite-system isotropic-stick threshold; distinguish it from finite-domain Monte Carlo estimates.)*
- Stauffer, D., Aharony, A. (1994). *Introduction to Percolation Theory*, 2nd ed. Taylor & Francis.
- Hyman, J. D. et al. (2015). dfnWorks: a discrete fracture network framework for modeling subsurface flow and transport. *Computers & Geosciences* 84, 10–19.
- Clauset, A., Shalizi, C. R., Newman, M. E. J. (2009). Power-law distributions in empirical data. *SIAM Review* 51(4), 661–703. *(fitting length distributions properly)*

## Next step: DFN flow (05b)
- Zimmerman, R. W., Bodvarsson, G. S. (1996). Hydraulic conductivity of rock fractures. *Transport in Porous Media* 23, 1–30. *(cubic law)*
- Witherspoon, P. A., Wang, J. S. Y., Iwai, K., Gale, J. E. (1980). Validity of cubic law for fluid flow in a deformable rock fracture. *Water Resources Research* 16(6), 1016–1024.

## Geothermal relevance
Fracture connectivity controls permeability in volcanic geothermal reservoirs (e.g. the Kenyan Rift). This motivates a future application, but the synthetic connectivity study does not establish permeability for a particular geothermal reservoir.
