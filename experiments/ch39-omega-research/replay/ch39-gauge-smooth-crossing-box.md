# A finite-momentum electroweak exclusion band for every center-even multiplier

Use the fourteen fixed cut-9 spectra, $\kappa=\bar M_P/724^2$, three light generations, sixteen heavy scalars and conjugate-paired heavy Dirac fermions. Take one-loop finite-momentum subtraction at $M_Z$, including the neutral vector tower. For every positive center-even multiplier $M$ and every point of the [joint electroweak box](ch39-gauge-ew-box.md), the inverse electroweak gap $D=A_1-A_2$ is strictly negative for
$$
 25.45135\le L=\log(Q/M_Z)\le29.99308.
$$
In the original calibrated interval $28.940\le L\le29.140$ one has $D<-1.943$. Thus the three-line spread exceeds $1.943$ throughout that interval, independently of the initial strong coupling at this loop order.

For fixed $Q>M_Z$, increasing $M$ strictly increases $D$ towards the limit with all center-even fields decoupled. This follows from the [sign and monotonicity of their subtracted angular kernels](ch39-gauge-smooth-multiplier.md). The low-energy input gap equals $e(3-8s)/5$, so the largest input gap occurs at $(127.96,0.23125)$. For each spectrum take this input and the decoupled limit. The resulting upper bound $D_\infty(L)$ is a strictly convex function of $L$. Indeed its Standard Model part is affine. Every remaining heavy Dirac fermion and scalar is a weak doublet with $b_2-b_1>0$, hence contributes a positive multiple of its subtracted angular kernel. In that kernel the $L$-dependent integrand has the form $\log(1+c(u)e^{2L})$ with $c(u)>0$ in the interior, integrated against a nonnegative weight of positive integral. Its second derivative is strictly positive. The reference subtraction is constant.

Convexity bounds $D_\infty$ on each closed scale interval by its two endpoint values. Exact endpoint inputs, the actual heavy levels, the closed one-loop kernels and outward-rounded evaluation verify the four required inequalities on every spectrum. [Endpoint replay](ch39-gauge-smooth-crossing-box.py)

This compares two specified prescriptions at the native absolute mass unit. A conversion between the one-loop finite-momentum couplings and sharp two-loop couplings, or a different mass unit, changes the matching problem. Earlier one-loop crossings with a fitted mass unit are compatible with this exclusion.
