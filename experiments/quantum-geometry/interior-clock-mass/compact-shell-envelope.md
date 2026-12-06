# How much can compact shells amplify a clock phase?

At fixed **local** energy contrasts, ordinary static shells obeying the surface dominant energy condition (DEC) can enhance the infinitesimal two-transfer phase by at most a factor of **5** over the weak-field value for the same radii. In units of the geometric mean of the two clocks' proper linewidths, the corresponding factor is at most **25** when the linewidths are measured at the transfer endpoints specified below. Both numbers are sharp suprema of the static model. The shells approaching them require a separate stability check.

## What is held fixed

Use ordered fixed areal radii $R_i$, nonnegative central mass, positive proper shell masses, spherical vacuum gaps and the ordinary static Israel branch. In $G=c=1$ units the adjacent vacuum roots are $a_i=F_i^-=\sqrt{1-2m_{i-1}/R_i}$ and $x_i=F_i^+=\sqrt{1-2m_i/R_i}$ with $0<x_i<a_i\le1$. The surface has $\mu_i=R_i(a_i-x_i)$ and $p_i/\sigma_i=(1/(a_i x_i)-1)/4$. Thus DEC gives $a_i x_i\ge1/5$. Write $P_i=\prod_{j>i}x_j/a_j$ and $z_i=P_ix_i$. This $z_i$ is the shell proper-time rate at infinity and the derivative of the complete static ADM mass with respect to its proper mass. It increases with $i$ since $z_i/z_{i+1}=x_i/a_{i+1}<1$ for positive enclosed mass. [Junction and pressure](https://doi.org/10.1119/10.0000026) · [Shell rates and four-level energy Hessian](shell-transfer-overlap.md)

For one transfer between $u<v$, a fixed local logical energy contrast $E_A$ at the inner endpoint means a redshift-matched energy $z_u E_A$ at infinity. The compensating local contrast at $v$ is $z_u E_A/z_v$. Similarly let the second transfer start at its inner endpoint $w$. Their orientations affect only the sign of the quadratic conditional energy. The inverse-length weight in each common gap $i$ is
$$
q_i=\frac{1}{P_i}\left(\frac1{R_i-2m_i}-\frac1{R_{i+1}-2m_i}\right),
\qquad K_i=\frac1{R_i}-\frac1{R_{i+1}}.
$$
The signal in external time is $|g|=G|E_A E_B|z_u z_w\sum q_i/(\hbar c^4)$ at this order. The sum only covers the intersection of the half-open transfer intervals. The weak-field comparison uses the same $\sum K_i$. The proper linewidths $\Gamma_A,\Gamma_B$ of the local clocks give external rates $z_u\Gamma_A,z_w\Gamma_B$ for exponential decay on their respective worldlines. Thus the factors relative to the weak-field phase rate and phase-to-linewidth ratio are weighted averages, with weights $K_i$, of
$$
 z_u z_w\,q_i/K_i,\qquad \sqrt{z_u z_w}\,q_i/K_i .
$$
The second normalization divides the phase rate by the geometric mean of the **external** linewidths at fixed proper linewidths. Measurements at a remote site with a different lapse require that site's conversion. Dephasing in the transfer controls or a noise process common to both clocks requires its own model. [Single-hold linewidth criterion](one-hold-herald.md)

## Sharp bounds at a prescribed radius ratio

For each overlapping gap $z_u,z_w\le z_i$. Let $y=R_i/R_{i+1}$, $x=x_i$, and $A=a_{i+1}^2=1-y+yx^2$. Subtracting the two reciprocal radii in $q_i$ gives $q_i/K_i=1/(P_i x^2 A)$, hence
$$
 z_i^2 q_i/K_i=P_i/A,\qquad z_i q_i/K_i=1/(x A).
$$
DEC at shell $i$ implies $x\ge1/5$. At shell $i+1$ its positive mass implies $a_{i+1}>x_{i+1}$ and so $A>1/5$. Consequently
$$
W=\max(1-24y/25,1/5),\qquad
X=\max\left(1/5,\sqrt{\max(0,1-4/(5y))}\right)
$$
are lower bounds on $A$ and $x$. The two per-gap suprema are $1/W$ and $1/(XW)$. They give the global caps 5 and 25. For multiple gaps one can retain the individual caps and take their $K_i$-weighted average. Energy gain reaches its limiting value 5 for $y\ge5/6$, while the linewidth-normalized supremum is 25 only at $y=5/6$.

For sharpness put both logical transfers between the same two shells, with both reference clocks on the inner shell. Start from a flat core and set $R_1=1,\ R_2=1/y$, $x=X+(1-X)\epsilon$, $a=\sqrt{1-y+yx^2}$ and $x_2=a-\epsilon(a-1/(5a))/2$, $0<\epsilon<1$. Both shells have positive mass and strict DEC. As $\epsilon\downarrow0$, $A\to W$, $x\to X$ and $P_1=x_2/a\to1$. At $R_2/R_1=1.2$ and $\epsilon=10^{-6}$ the measured factors are **4.99999333** and **24.99986667**. Sharing both endpoints makes all four joint logical levels well defined if the two excitations can load the same material independently. It creates two distinguishable logical bits even when their single-excitation branches have degenerate energies. With positive outer mass the first supremum is always strict. With weak DEC and $y<5/6$, the second can be attained at $x=1/5$ because its factor is independent of $P_i$. For $y\ge5/6$ the outer positive mass gives $A>1/5$ and both are strict. Every member of the displayed strict-DEC sequence has a smaller gain.

## What the optical comparison permits

For the illustrative 1–2 mm overlap and one 429.228 THz optical excitation at each inner endpoint, the weak-field estimate is $3.17\times10^{-45}\,\mathrm{s}^{-1}$. Even allowing the global envelope gives $|g|<1.59\times10^{-44}\,\mathrm{s}^{-1}$. With both local proper lifetimes set to 37 s the ratio to the geometric mean linewidth is below $2.94\times10^{-42}$. A single overlap gap with $R_2/R_1=2$ gives tighter factors $25/13$ and $125/13$. The 37 s lifetime in this comparison is a surrogate based on a terrestrial contrast measurement. Neither that measurement nor an individual redshift fixes the noise or energy of a compact-shell apparatus. [Weak-field scale and optical calibration](shell-hold-linewidth.md)

The bound concerns an ADM Hessian at fixed radii. For finite straight transfers the mixed four-level difference has higher-order terms. When the outer background mass decreases to zero, the loads must be small enough to leave all four branches admissible. Equality in a limiting Hessian supplies no fixed nonzero load. A stationary coherent hold also requires the full branch energies of materials, controls, supports and work stores, and a common external clock.

Intrinsic pressure balances each static branch separately. Strict DEC alone gives no restoring radial force. In the flat-core example, an isolated barotropic shell with proper mass $\mu$ obeys $d\mu/dR=-8\pi R p$ and $m=\mu\sqrt{1+\dot R^2}-\mu^2/(2R)$. For radial stability its local material slope must exceed
$$
\frac{dp}{d\sigma}>\frac{(1-x)(1+2x+3x^2)}{4x^2(1+3x)} .
$$
At $x=1/5$ the threshold is $4.75$. The causal acoustic requirement $dp/d\sigma\le1$ forces $x>0.39529496249\ldots$ at a strictly stable flat-core shell. The displayed sharpness sequence approaching 25 therefore fails this additional stability and material requirement. The response with external active supports depends on their energy and dynamics. [Flat-core radial stability threshold](https://arxiv.org/abs/2610.17629)

Run *python3 experiments/quantum-geometry/interior-clock-mass/compact_shell_envelope.py*. The replay constructs nine strict-DEC backgrounds and compares their analytic factors with four separately perturbed ADM masses at 100-digit precision. It also checks the stability threshold. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1234)
