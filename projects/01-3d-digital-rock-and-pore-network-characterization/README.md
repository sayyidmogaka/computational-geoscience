# 01 · 3D digital rock: segmentation, pore-space geometry, tortuosity, permeability

**Question.** How do segmentation and geometric descriptors affect permeability estimates in a controlled digital-rock experiment?

**Status:** implemented synthetic study. No natural-rock validation is included in the recorded results.

```bash
python projects/01-3d-digital-rock-and-pore-network-characterization/run_pipeline.py                     # synthetic, ~1–2 min
python projects/01-3d-digital-rock-and-pore-network-characterization/run_pipeline.py --raw Bentheimer.raw --shape 1000 1000 1000 --voxel 3.0035e-6 --size 300
```

The numerical results below summarise the committed `results.json`. The default script is intended to regenerate the synthetic study and replaces the saved outputs. Dependency versions and run metadata were not recorded with this result set, so exact reproduction still needs to be checked. The `--raw` option expects a grey-scale volume; already segmented data needs a separate binary-input path.

## A–B · Imaging and segmentation
A Gaussian-random-field rock (φ = 0.22) is passed through a CT forward model (PSF blur σ = 1 voxel, noise σ = 0.09), then segmented with a from-scratch Otsu threshold.

![Simulated CT slice, median filtering, grey-level histograms and segmentation errors against the synthetic truth.](figures/01_segmentation.png)

| | IoU | Dice | porosity (truth 0.220) |
|---|---|---|---|
| Otsu on raw image | 0.817 | 0.899 | 0.239 |
| Otsu after 3³ median filter | **0.927** | **0.962** | **0.225** |

The custom Otsu threshold matches scikit-image to four decimal places in this example. Errors sit on pore walls (partial-volume voxels). A marker watershed on the distance map splits the pore space into 291 pores:

![Distance transform and marker-watershed pore labels on a central slice.](figures/02_watershed.png)

## C · Geometry and topology

![Local pore radius, pore-size distribution, two-point correlation and three specific-surface estimates.](figures/03_geometry.png)

| Descriptor | Segmented | Truth | Method |
|---|---|---|---|
| Total / percolating porosity | 0.225 / 0.214 | 0.220 / 0.209 | 6-connected clusters spanning inlet→outlet |
| Sv, stereology 2·P_L [1/vx] | 0.0824 | 0.0841 | Cauchy–Crofton line counting |
| Sv, marching cubes | 0.0864 | 0.0888 | mesh area, σ = 0.5 pre-smoothing |
| Sv, S₂ slope | 0.0731 | 0.0750 | S₂′(0) = −Sv/4 |
| Mean local radius [vx] | 4.51 | 4.30 | radius-based local thickness; PoreSpy comparison is a validation check |
| Euler density χ/V | −2.0e−5 | −2.1e−5 | negative: loops dominate components plus cavities; spanning is checked separately |

**Surface-area interpretation.** The sphere validation checks a 5% relative-error bound for the line-counting estimator at radii of 4, 8 and 15 voxels. This is an isotropic test, not an unbiasedness guarantee for arbitrary rock fabric. Marching-cubes area depends on smoothing, and the S₂ estimate uses a finite-distance slope over r = 1–3. Disagreement can reflect resolution, anisotropy, smoothing or boundary assumptions.

## D · Geodesic tortuosity (Fast Marching)

![Fast Marching distance field, outlet tortuosity distribution and mean tortuosity by depth.](figures/04_tortuosity.png)

The eikonal equation |∇T| = 1 is solved in the pore space from the inlet face. The ratio of geodesic to straight-line distance at the outlet gives **τ_g = 1.316** (truth 1.315).

- FMM reduces the directional metrication error of a fixed-neighbour grid Dijkstra scheme. From a point source, 4-connected Dijkstra measures Manhattan distance (41 % too long on the diagonal). FMM is within a few per cent (`test_fmm_beats_dijkstra_metrication`).
- The depth profile varies near the inlet and becomes less variable deeper into this volume. Its outlet histogram is multi-modal. Establishing a representative elementary volume (REV) for tortuosity requires a separate comparison across volume sizes and independent samples; this depth profile alone does not establish one.

## E–F · Permeability: which descriptors matter?
A pore network is extracted with SNOW2 (PoreSpy). The flow solve is written from scratch: Hagen–Poiseuille conduit conductances, a sparse graph-Laplacian solve, then Darcy. The tube-bundle validation compares it with K = φr²/8 using a 10% relative-error tolerance (`test_network_permeability_tube_bundle`).

12 synthetic rocks (φ 0.12–0.35, varying pore size):

![Permeability and geometric descriptors across twelve synthetic media, including the empirical-model comparison.](figures/05_permeability_study.png)

- **Pearson correlations with log₁₀ K are 0.96 for percolating porosity and −0.94 for geodesic tortuosity.** Sv gives r = 0.43. These are descriptive associations in twelve synthetic media; the descriptors co-vary, and no held-out predictive model is evaluated.
- **Carman and network estimates differ by 1.15 decades in log-space RMSE.** This statistic measures discrepancy between two models; neither is an independent permeability reference.
- Changing from inscribed to area-equivalent diameters changes network permeability by about 2.6× in the segmented example (`K_network` vs `K_network_equiv`). Across the study, the ratio varies and is not always above one; it should be treated as model sensitivity, not an error bound.
- **Error amplification:** the segmented volume's porosity is 2.3 % too high, but its network K is **22 %** too high, because conductance scales as r⁴.

**Open question → Project 01b.** How much of the discrepancy comes from network extraction, conduit geometry and the empirical assumptions? An independently validated Stokes or lattice-Boltzmann calculation would provide a further reference, with its own discretisation and boundary-condition checks.

## G · REV

![Porosity mean and standard deviation across sampled sub-volumes of increasing size.](figures/06_rev.png)

The porosity standard deviation falls from 0.26 (8³) to 0.008 (96³) over 40 sampled sub-volumes at each size. Overlap and the finite parent volume limit independence. No acceptance criterion for an REV is imposed here.

## Limitations
- Synthetic Gaussian-field rocks are statistically isotropic and unimodal. Real sandstones have grain-shaped pores, and carbonates have multi-scale porosity that a single threshold cannot capture.
- Single-threshold segmentation ignores sub-resolution porosity.
- The pore-network conductance model uses circular cross-sections (no shape factor). Diameter floors and pressure regularisation in the current implementation also need a unit-scaling and disconnected-network check before physical permeability is interpreted.
- Tortuosity here is geometric. Hydraulic tortuosity, from flow streamlines, is generally different.

## Next steps
- [ ] 01b: direct permeability (Stokes FV or LBM D3Q19), validated on Poiseuille flow and sphere packs
- [ ] Run on Bentheimer / Doddington / Estaillades / Ketton (Imperial 2015) and compare with their published flow fields
- [ ] Run on "11 Sandstones" and compare with *lab* porosity and permeability
- [ ] Incorporate the thesis tortuosity method in `compgeo.tortuosity` with a complete citation and separate validation
