# Theory notes: fractures (Project 05)

These notes describe the image measurements and the idealised line-segment model. Their assumptions differ from those of a hydraulic fracture-flow model.

## 1. Hessian ridge detection

Near a dark line along direction $\mathbf e_1$, the image looks like $I\approx I_0-A\,g(\mathbf x\cdot\mathbf e_2)$ for a narrow bump $g$. The Hessian $\nabla^2I$ has eigenvalues $\lambda_1\approx0$ (flat along the line) and $\lambda_2\gg0$ (curving up across it), and the eigenvector of $\lambda_2$ is the line normal. Scale-normalised derivatives ($\sigma^2\partial^2 G_\sigma * I$) let responses at different $\sigma$ be compared. The maximum over $\sigma$ selects aperture-matched scales.

Frangi (1998) vesselness in 2D:
$$V=\exp\!\left(-\frac{R_b^2}{2\beta^2}\right)\left(1-\exp\!\left(-\frac{S^2}{2c^2}\right)\right),\quad R_b=\frac{|\lambda_1|}{|\lambda_2|},\ S=\sqrt{\lambda_1^2+\lambda_2^2},$$
set to 0 when $\lambda_2\le0$ (bright lines). $R_b$ suppresses blobs; $S$ suppresses flat noise.

## 2. Structure tensor

$J_\rho=G_\rho*(\nabla I\,\nabla I^{\mathsf T})$. Averaging the outer product, rather than the gradient itself, keeps opposite gradients ($\pm\nabla I$ on the two sides of a line) from cancelling. The leading eigenvector is the dominant gradient direction, perpendicular to the feature. The orientation is $\theta=\tfrac12\operatorname{atan2}(2J_{xy},J_{xx}-J_{yy})$. Coherence $\left(\frac{\lambda_1-\lambda_2}{\lambda_1+\lambda_2}\right)^2\in[0,1]$ measures how linear the neighbourhood is.

## 3. Fracture intensity: P10 vs P21

A trace of length $l$ at angle $\theta$ to a scanline is crossed by a random parallel scanline with probability proportional to its projected length, $l|\sin\theta|$. So $P_{10}=P_{21}\,\mathbb E|\sin\theta|$. For isotropic $\theta\sim U(0,\pi)$, $\mathbb E|\sin\theta|=2/\pi$, so $P_{10}=\tfrac2\pi P_{21}$. For a single set, P10 depends strongly on the scanline direction (the Terzaghi bias).

## 4. Power-law lengths

Density $n(l)\propto l^{-a}$ on $[l_{\min},l_{\max}]$. Its CDF is $F(l)=\dfrac{l_{\min}^{1-a}-l^{1-a}}{l_{\min}^{1-a}-l_{\max}^{1-a}}$. Inverting $F(l)=u$ for uniform $u$ gives an exact sampler. The MLE of the exponent for $l_{\max}\to\infty$ is $\hat a=1+n/\sum\ln(l_i/l_{\min})$.

## 5. Percolation parameter

Two sticks of lengths $l_1,l_2$ with independent isotropic orientations intersect, if their centres are uniformly placed in area $A$, with probability $\frac{2}{\pi}\frac{l_1l_2}{A}$ (excluded area). For equal lengths the dimensionless density is $p=Nl^2/A$, with $p_c\approx5.64$ for isotropic widthless sticks in the infinite-system limit. For variable lengths, $p=\sum l_i^2/A$ is a useful second-moment descriptor, but a universal threshold does not follow from this pairwise formula. The full length distribution, orientation and spatial sampling matter. For finite domains the transition broadens and shifts with $L/l$. The current implementation does not clip segments to the domain before testing intersections; its finite-domain results require that boundary check.

## 6. Topology (Sanderson & Nixon 2015)

Node types are I (isolated tip), Y (abutment, three branches) and X (crossing, four branches). The branch count is $N_B=\tfrac12(N_I+3N_Y+4N_X)$, and the connections per branch are $C_B=(3N_Y+4N_X)/N_B\in[0,2]$. $C_B$ is dimensionless. Its use across samples still depends on comparable resolution, sampling windows and node classification. Degree-count identities assume a consistent graph; pixel-junction heuristics can violate those assumptions.

## 7. Missing-attenuation aperture

With background intensity $I_b$ and fully-open-void intensity $I_v$, a fracture of aperture $a$ removes $a(I_b-I_v)$ of integrated signal along any perpendicular profile. Convolution with a normalised PSF preserves integrals, so
$$a=\frac{\int (I_b-I(s))\,ds}{I_b-I_v}$$
holds for a calibrated linear attenuation model, an adequately captured profile and a normalised PSF (Johns et al. 1993; Ketcham et al. 2010). These assumptions are tested only in a synthetic intensity model here; ordinary core photographs do not automatically satisfy them. Integrate the *signed* deficit: clipping at zero rectifies noise into a positive bias.
