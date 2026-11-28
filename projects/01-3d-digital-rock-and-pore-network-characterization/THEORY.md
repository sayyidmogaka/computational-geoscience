# Theory notes: digital rock (Project 01)

Derivations behind `segmentation.py`, `morphology.py`, `tortuosity.py` and `flow.py`.
These notes state the assumptions behind the implemented calculations. Library routines supply watershed segmentation, Fast Marching and network extraction.

---

## 1. Otsu's threshold

Grey levels $i$ have probabilities $p_i$. A threshold $t$ splits them into two classes with weights $\omega_0=\sum_{i\le t}p_i$, $\omega_1=1-\omega_0$ and means $\mu_0,\mu_1$. The total variance decomposes as

$$\sigma_T^2=\underbrace{\omega_0\sigma_0^2+\omega_1\sigma_1^2}_{\sigma_W^2\ \text{(within)}}+\underbrace{\omega_0\omega_1(\mu_1-\mu_0)^2}_{\sigma_B^2\ \text{(between)}}.$$

$\sigma_T^2$ does not depend on $t$, so minimising $\sigma_W^2$ is the same as maximising $\sigma_B^2$. With cumulative mean $\mu(t)=\sum_{i\le t}ip_i$ and global mean $\mu_T$:

$$\sigma_B^2(t)=\frac{(\mu_T\,\omega_0(t)-\mu(t))^2}{\omega_0(t)\,(1-\omega_0(t))}.$$

One cumulative sum gives every candidate $t$ at once, so the cost is O(bins).

**Edge case found in testing:** for perfectly separated modes, $\sigma_B^2$ is constant across every empty bin, so `argmax` returns the edge of the first mode. Take the middle of the plateau instead.

## 2. Two-point correlation

$S_2(\mathbf r)=\Pr[\mathbf x\in P,\ \mathbf x+\mathbf r\in P]=\langle I(\mathbf x)I(\mathbf x+\mathbf r)\rangle$ for the pore indicator $I$.

- $S_2(0)=\langle I^2\rangle=\langle I\rangle=\phi$, since $I^2=I$.
- As $r\to\infty$ the two points become independent, so $S_2\to\phi^2$.
- **Slope at the origin.** For a small displacement $r$ in a random direction, $\Pr[\text{x in P, x+r not in P}]=\phi-S_2(r)$. This is the probability that a segment of length $r$ crosses the interface. In 3D, by isotropic averaging, that probability is $r\,S_v/4$. So $S_2'(0)=-S_v/4$ (Debye, Anderson & Brumberger 1957). In 2D the factor is $1/\pi$.
- **Computing it:** Wiener–Khinchin gives $S_2=\mathcal F^{-1}\{|\mathcal F I|^2\}/N$, at O(N log N) with periodic boundaries.

## 3. Stereology: $S_v = 2P_L$

Cauchy–Crofton: for an isotropic surface, the expected number of intersections per unit length of a random test line is $P_L=S_v/2$. Counting phase changes along the grid axes, averaged over three directions, is an approximation for a finite voxel image of isotropic media. Finite resolution, cropped interfaces and a restricted set of test directions can introduce bias.

**Why voxel-face counting overestimates by 3/2:** a surface element with normal $\mathbf n$ exposes $|n_x|+|n_y|+|n_z|$ face area per unit true area. Averaged over the sphere, that is $3\cdot\tfrac12=\tfrac32$. Taking $2\times$ the mean over three axes is $\tfrac23$ of the face count, exactly the correction.

## 4. Local thickness

This implementation returns a **radius**. Some definitions of local thickness use diameter, so conventions must be matched before comparing results. Candidate radii are sampled discretely.

$LT(\mathbf x)=\max\{R:\exists\,\mathbf c,\ \mathbf x\in B(\mathbf c,R)\subseteq P\}$. A ball of radius $R$ centred at $\mathbf c$ fits inside $P$ iff $D(\mathbf c)\ge R$, where $D$ is the Euclidean distance transform. The union of all such balls is a dilation of $\{D\ge R\}$ by $R$, which equals $\{\mathrm{EDT}(\neg\{D\ge R\})<R\}$. That costs one distance transform per radius.

## 5. Euler characteristic

$\chi=\beta_0-\beta_1+\beta_2$: components minus independent loops (tunnels) plus enclosed cavities. For a voxel set it is computed locally (vertices − edges + faces − cubes), so it is additive and cheap. Use 6-connectivity for pores, paired with 26-connectivity for grains. For a graph representation, $\chi=N_{\text{nodes}}-N_{\text{edges}}$. Relating this graph to the full pore-space topology requires care. A negative voxel Euler characteristic indicates loop-dominated topology, but does not by itself establish spanning connectivity or hydraulic conductance.

## 6. Eikonal equation and Fast Marching

The geodesic distance $T$ from a set $\Gamma$ satisfies $|\nabla T|=1/F$, with $T|_\Gamma=0$ and speed $F=1$ in pores, 0 in grains. FMM keeps a heap of "trial" points like Dijkstra. Instead of $T_j=\min_i(T_i+w_{ij})$ it solves the upwind quadratic

$$\sum_{d\in\{x,y,z\}}\max\!\left(\frac{T-\min(T_{d-},T_{d+})}{h},0\right)^2=\frac1{F^2}$$

for $T$. This is a first-order consistent discretisation of the PDE, so the error goes to zero with $h$. A graph shortest path converges to the wrong metric (L1 for 6-neighbours) no matter how fine the grid.

Tortuosity: $\tau_g(\mathbf x)=T(\mathbf x)/d_E(\mathbf x)$, evaluated at the outlet face.

## 7. Hagen–Poiseuille and the pore network

Steady laminar flow in a cylinder of radius $r$, length $L$: $Q=\dfrac{\pi r^4}{8\mu L}\Delta p\equiv g\,\Delta p$. Conduits in series add resistances: $1/g=\sum_k L_k/(\pi r_k^4/8\mu)$. Mass balance at pore $i$, $\sum_j g_{ij}(p_i-p_j)=0$, is a graph-Laplacian system. With fixed inlet and outlet pressures, solve for the free pores. Darcy then gives $K=Q\mu L/(A\Delta p)$.

**Sensitivity:** $\partial\ln g/\partial\ln r=4$. A 5 % radius error is a ~20 % conductance error. This is why small segmentation errors become large permeability errors.

## 8. Kozeny–Carman

Model the pore space as tubes of hydraulic radius $r_h=\phi/S_v$, tortuosity $\tau$ and shape factor $c_0$ (2 for circles). Poiseuille plus Dupuit–Forchheimer then gives

$$K=\frac{\phi^3}{c_0\,\tau^2\,S_v^2}.$$

Carman's empirical value $c_0\tau^2\approx5$ comes from packed beds. For straight circular tubes ($\tau=1$, $c_0=2$) the formula is exact (`test_kozeny_carman_tube_bundle`). For real or random media it is a scaling law with an unknown prefactor. The project substitutes geodesic tortuosity in one comparison; this is not a measurement of hydraulic tortuosity. It also uses percolating porosity with a surface estimate for the full pore mask, so the phase definitions need to be considered when interpreting the model discrepancy.
