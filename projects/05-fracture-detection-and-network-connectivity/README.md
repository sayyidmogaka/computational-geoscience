# 05 · Fracture detection and network connectivity

**Question.** How accurately can image processing recover fracture geometry and connectivity in a synthetic core image?

**Status:** implemented synthetic study. The image experiment and the statistical DFN experiment are separate; neither currently estimates hydraulic permeability.

```bash
python projects/05-fracture-detection-and-network-connectivity/run_pipeline.py                         # synthetic, ~2 min
python projects/05-fracture-detection-and-network-connectivity/run_pipeline.py --image core_slab.jpg --px 0.05   # mm/pixel
```

The numerical results below summarise the committed `results.json`. The default script is intended to regenerate the study and replaces saved outputs. The original result set has no dependency or run metadata. Real-image runs also need a calibrated intensity contrast before aperture estimates can be interpreted.

## A–B · Ridge enhancement and detection
The synthetic core slab has two joint sets (30° and 120°), rock texture, an illumination gradient and noise. After illumination flattening, a from-scratch multiscale Hessian "valleyness" filter (Frangi-type) enhances dark thin lines. Hysteresis thresholding and skeletonisation follow, then pruning of spurs shorter than 10 px.

![Synthetic core image, Hessian and Sato responses, and detected skeleton against the reference.](figures/01_detection.png)

| Filter | Precision | Recall | F1 (3 px tolerance) |
|---|---|---|---|
| Own Hessian valleyness | 0.84 | 0.99 | 0.91 |
| scikit-image Frangi | 1.00 | 0.86 | 0.93 |
| scikit-image Sato | 0.08 | 0.99 | 0.15 |

With these settings, Sato responds strongly to background texture and has low precision. The comparison evaluates each filter together with its automatic threshold and postprocessing; it is not a general ranking of the filters. Scores use pruned reference and detected skeletons with a three-pixel dilation tolerance.

## C · Traces, orientation, aperture

![Detected branches, orientation rose diagrams and branch-length distribution.](figures/02_traces_orientation.png)

- The skeleton is converted to a pixel graph (NetworkX) and cut at junctions into branches. Each branch gets a length, a PCA orientation and an aperture.
- Skeleton branches, probabilistic Hough lines (OpenCV) and the structure tensor provide three orientation views. The rose diagrams are qualitative comparisons; an angular-error benchmark is not yet included.
- **Aperture.** The median mask width is 4.0 px. The reference area divided by skeleton length is 1.77 px; this is a different summary statistic from the nominal median aperture (1.86 px). The missing-attenuation median is **2.10 px**, about 18% above the area/length reference. Integrating a signed intensity deficit avoids rectifying noise, but baseline estimation, profile direction and intersections can still introduce bias. The current result does not isolate those contributions.

## D–F · Topology, intensity, connectivity

![Detected skeleton clusters and I, Y and X node counts compared with the reference.](figures/03_connectivity_topology.png)

| | Detected | Truth |
|---|---|---|
| P21 (length/area) [1/px] | 0.0136 | 0.0110 |
| P10 horizontal / vertical [1/px] | 0.0087 / 0.0081 | 0.0072 / 0.0067 |
| I / Y / X nodes | 55 / 5 / 2 | 28 / 3 / 1 |
| Connections per branch C_B | 0.59 | 0.63 |
| Spans the sample? | no | no |

P21 is about 24% above the reference, and the detected skeleton has more tips. C_B differs by about 7% in this example. These comparisons do not establish that topology ratios are generally robust. Junction clustering is heuristic: the reference branch count from node degrees is 20.5, whereas an ideal complete graph has an integer branch count. P20 in the result file counts extracted branches, not reconstructed whole fractures.

## G · DFN percolation

![DFN example, finite-domain spanning curves and power-law length experiments.](figures/04_dfn_percolation.png)

Monte Carlo 2D DFNs, with connectivity judged by graph search between the left and right boundaries:

| Network | p_c (P = 0.5) |
|---|---|
| Isotropic sticks, L/l = 10 | 5.64 |
| Isotropic sticks, L/l = 20 | 5.67 |
| Two orthogonal sets | 5.99 |
| One sub-parallel set ∥ flow | > 10 (never percolates in range) |

The infinite-system reference for isotropic, equal-length, widthless sticks is 5.63726 ± 0.00002 ([Li & Zhang, 2009](https://doi.org/10.1103/PhysRevE.80.040104)). The recorded values above are coarse interpolations of finite-domain Monte Carlo curves, not estimates at that precision. The script uses 60 realisations per density for the main curves and 30 for L/l = 20. Near a spanning probability of 0.5, binomial standard errors are about 0.065 and 0.091 respectively; these are probability errors, not threshold confidence intervals.

**At approximately equal nominal P21 = 40, the length distributions give different connectivity.** Over 30 realisations each, the recorded spanning proportions are 25/30 for a = 2.0, 7/30 for a = 2.5 and 0/30 for a = 3.5. Zero observed successes does not imply zero probability. The corresponding nominal densities p = Σl²/A are 10.1, 5.5 and 2.1. P21 alone does not describe network connectivity; orientation, length distribution, placement and boundary treatment also matter. These nominal lengths include portions outside the square domain.

## Limitations
- 2D traces only. 3D connectivity needs P32 and disc-shaped DFNs, and 2D sampling is biased toward long fractures (censoring and truncation).
- The synthetic images have uniform contrast. Real core photos have veins (bright, closed), stylolites and saw marks, so add a classification step.
- Branches are not yet merged across X-crossings into whole fractures.
- The current DFN graph tests intersections of uncut segments and attaches boundary nodes by coordinate extent. Connections outside the square can therefore affect spanning; the DFN results are provisional pending explicit clipping and boundary tests.
- Image spanning uses three-pixel boundary strips. This is an operational image criterion, not exact geometric boundary contact.
- The missing-attenuation comparison uses a synthetic, calibrated intensity model. Its transfer to reflected-light core photographs needs separate validation.

## Planned extensions
1. Test aperture profiles from local skeleton normals and quantify bias against a consistent reference statistic.
2. Merge collinear branches across junctions, and compare P20 with the true fracture count.
3. Photograph cores from the teaching collection and run the pipeline. Calibrate contrast on a wide open fracture.
4. After correcting and validating domain boundaries, add an appropriate hydraulic graph for cubic-law flow (05b); a fracture-contact graph alone does not define flow-path lengths.
