# A finite-cutoff prime-19 bias on the marked vortex orbit

For $q=19^3=6859$, $L=\log q$, $a=1/14000$, and $w(t)=(\sin(at)/(at))^4$ with $w(0)=1$, set
$$
 S_T=2\sum_{0<\gamma\le T} w(\gamma)\cos(L\gamma).
$$
Use all actual nontrivial zeta ordinates with multiplicity and a closed cutoff. On the square charge-three vortex orbit of the pinned source, for $Q_C(0)\ne 0$, $S_T$ sums the two orientations of the normalized density harmonic $Q_C(\pm\gamma\log19)/Q_C(0)$ with weights $w(\gamma)$. At $T=131072=2^{17}$,
$$
 -102.974263\le S_T\le-63.212448.
$$
At $T=262144=2^{18}$, the enclosure is $[-85.743780,-80.442930]$. The evidence is a written proof from the complex-point Guinand–Weil formula, a published finite critical-line verification and a published count bound, with rational and Arb endpoint replay. [Vortex phase](https://github.com/the-omega-institute/trureturing-experiments/blob/fdb8a8885802c8bed006956c2852e89b879b04ae/experiments/ch39-omega-research/replay/ch39-vortex-zeta-holonomy.md) · [G–W, Lemma 5 and its proof](https://arxiv.org/abs/1309.1526v1) · [Platt–Trudgian, Thm. 1](https://arxiv.org/abs/2004.09765v1) · [Hasanalizade–Shen–Wong, Cor. 1.2](https://arxiv.org/abs/2107.06506v1)

## Compact smoothing and the isolated atom

Use $\widehat H(v)=\int_\mathbb{R} H(t)e^{-itv}\,dt$. In the explicit formula the compact variable is $v$, dual to the ordinate. Put $H(z)=w(z)\cos(Lz)$. It is entire, even, real on the real axis, and $O((1+|\Re z|)^{-4})$ in any fixed horizontal strip. If $u_a(v)=(2a)^{-1}\mathbf{1}_{[-a,a]}(v)$, the characteristic integral of $u_a$ is $\sin(at)/(at)$. Therefore $\widehat w=2\pi u_a^{*4}\ge 0$. The smoothing kernel is supported on the rational interval $[-B,B]$, $B=4a=1/3500$, and is a twice continuously differentiable cubic spline. The transform of $H$ is
$$
 \widehat H(v)=\tfrac12\left(\widehat w(v-L)+\widehat w(v+L)\right).
$$
The positive packet lies inside the rational enclosure $[8.833030,8.833604]$. Since $\log(1+x)\ge x/(1+x)$ for $x\ge0$, the gaps at $\log(q-2)$ and $\log(q+2)$ are each at least $2/(q+2)>B$. The only candidates in the positive packet are $q-1,q,q+1$. The neighbors have distinct prime divisors $2,3$ and $2,5$, respectively. Thus $q$ is the sole prime power in the packet. Symmetry gives its negative-frequency counterpart, and $\widehat H(0)=0$.

Two convolutions give the density $(2a-|v|)/(4a^2)$ on $[-2a,2a]$. Its squared integral is $1/(3a)$, so $\widehat H(L)=\pi/(3a)$. The positive-frequency packet has total mass $\pi$, by inversion at $t=0$ and evenness. The positive magnitude of the isolated prime term is
$$
 K=\frac{\log19}{3a\sqrt q}=165.91243525255777\ldots.
$$
The explicit formula counts both Fourier signs with a factor $1/(2\pi)$ and $\Lambda(q)=\log19$. The two pole evaluations sum to
$$
 P=2H(i/2)=(\sqrt q+1/\sqrt q)
     \left(\frac{\sinh(a/2)}{a/2}\right)^4=82.83115451001642\ldots.
$$

## Archimedean term and absolute truncation error

For $z_\rho=(\rho-1/2)/i$, use the unconditional form of Guinand–Weil with the sum over all nontrivial zeros. In the present convention it gives
$$
 \sum_\rho H(z_\rho)=P+A-K,\qquad
 A=\frac1{2\pi}\int_{\mathbb R}H(t)\Re\psi(1/4+it/2)\,dt,
 \qquad \psi=\Gamma'/\Gamma.
$$
The usual $-\log\pi$ term vanishes because $\widehat H(0)=0$. Apply the digamma integral
$$
 \psi(z)=-\gamma_{\mathrm E}
 +\int_0^\infty\frac{e^{-u}-e^{-zu}}{1-e^{-u}}\,du\qquad(\Re z>0).
$$
Near $u=0$, the real numerator at $z=1/4+it/2$ is $O(u)+O(t^2u^2)$ and $\int(1+t^2)|H(t)|\,dt<\infty$. For large $u$ it is bounded by two decaying exponentials independent of $t$. Fubini is therefore applicable. The constant terms vanish by $\widehat H(0)=0$, and $v=u/2$ yields
$$
 A=-\frac1{\pi}\int_0^\infty
             \frac{e^{-v/2}}{1-e^{-2v}}\,\widehat H(v)\,dv.
$$
The multiplier $F(v)=e^{-v/2}/(1-e^{-2v})$ decreases for $v>0$. By the packet mass and nonnegativity, $-F(L-B)\le A\le-F(L+B)$. In particular $A\in[-0.012076237620,-0.012072787758]$ and the full complex-point sum is in $[-83.093356981,-83.093353530]$. [Digamma integral, DLMF 5.9.16](https://dlmf.nist.gov/5.9.E16)

The eta series is positive for real $0<s<1$ by alternating-series bounds, so there is no nontrivial zero at height zero. The symmetries of the zeros and of $H$ give a real complex-point sum. Platt and Trudgian's Theorem 1 in the cited v1 proves that all nontrivial zeros up to height $3{,}000{,}175{,}332{,}800$ lie on the critical line. By this verification, the restriction of this sum to $|\gamma|\le T$ equals $S_T$ for the two heights above, and the line bound can be used through $V=2^{40}$.

Let $N(t)$ count positive ordinates through $t$, including both critical-line and off-line zeros with multiplicity. The count bound cited above yields
$$
 N(t)=L_0(t)+R(t),\qquad
 L_0(t)=\frac{t}{2\pi}\log\frac{t}{2\pi e},\qquad
 |R(t)|\le R_0(t)=\tfrac25\log t+10\quad(t\ge e).
$$
Indeed, the cited Corollary 1.2 bounds the absolute error by $0.1038\log t+0.2573\log\log t+9.3675$. For $t\ge e$ this is at most $R_0(t)$.
Stieltjes integration by parts on $(T,\infty)$ gives
$$
 \sum_{\gamma>T}\gamma^{-4}
 =-N(T)T^{-4}+4\int_T^\infty N(t)t^{-5}\,dt.
$$
The contribution from $L_0$ is $(\log(T/(2\pi))/3+1/9)/(2\pi T^3)$ since $L_0'(t)=\log(t/(2\pi))/(2\pi)$. The absolute allowance for $R$ is $(\tfrac73 R_0(T)+\tfrac8{45})T^{-4}$, including the boundary term. With $T=2^k$, $k\ge 11$, use $3<\pi<4$, $\log(2\pi)>\log6>7/4$, and $\ell=7k/10>\log T$. An upper bound using only rational arithmetic is
$$
 Z_k=\frac{1}{T^3}\left(\frac{\ell-17/12}{18}
       +\frac{\tfrac73(\tfrac25\ell+10)+\tfrac8{45}}{T}\right).
$$
This is the counting estimate also used in the pinned Wilson cutoff work. [Pinned Wilson cutoff audit](https://github.com/the-omega-institute/trureturing-experiments/blob/8b3f0ebe09d665fafe6e0cea43c0bf418d35c50b/experiments/ch39-omega-research/replay/ch39-two-wilson-finite-zero-cutoff.md)

For $T<|\gamma|\le V$, $|H(\gamma)|\le a^{-4}|\gamma|^{-4}$. For $|\gamma|>V$ use $|\Im z_\rho|\le1/2$, $|z_\rho|\ge|\gamma|$, $|\sin(az_\rho)|\le\cosh(a/2)<2$, and $|\cos(Lz_\rho)|\le\cosh(L/2)\le\sqrt q<83$. The absolute omitted sum, including both signs, is at most
$$
 E_k=2a^{-4}\big(Z_k+16\cdot83\, Z_{40}\big).
$$
Here $Z_k$ conservatively covers the full remaining count and the second term covers the strip allowance beyond $V$. The strip allowance is less than $1.2\cdot10^{-16}$. At $k=17$, $E_k\le19.880905025227$. At $k=18$, $E_k\le2.650422918689$. This yields the stated bounds for the raw sum. The pole- and archimedean-corrected quantity $P+A-S_T$ differs from $K$ by at most $E_k$, so at $k=17$ it lies in $[146.031530,185.793341]$. The cutoff controls the paired real statistic. The imaginary part of the single-orientation sum is outside this bound. Finite critical-line verification and the strip estimate suffice for the full error budget.

## Vortex and Chapter 39 scope

On the marked square vortex with first-factor degree three and $C=e^2\tau-24\pi>0$, the pinned translation is $t_{\theta/(2\pi)}$ with simultaneous pullback of the gauge field and sections. Change of variables in the spatial Fourier coefficient gives $Q_C(\theta)=e^{3i\theta}Q_C(0)$. With $\theta_\gamma=\pm\gamma\log19$, the actual complex pair contributes $2\cos(L\gamma)Q_C(0)$. Hence the raw paired sum of coefficients equals $S_TQ_C(0)$. The real normalized harmonic mean is also negative, since its denominator $2\sum_{0<\gamma\le T} w(\gamma)$ is positive by the first zero. A simultaneous change of origin rotates both density coefficients by a common phase, which cancels in the ratio. The signed paired ratio compares to $Q_C(0)$ in any marking. The real part of the unnormalized summed coefficient depends on the marking.

The normalized zero-holonomy coefficient approaches $e^{-3\pi/2}$ in the Bradlow limit. One explicit common sufficient range for a nonzero coefficient with positive real part is $0<C\le2^{-21}$. Use the seven-weight proof's mean-one reference intensity $h$, its mean-zero $\phi$ with $\|\phi\|_\infty\le6\cdot320 C$, and $p=h e^{2\phi}/\int h e^{2\phi}$. Writing $b_0=6\cdot320 C$, one has $\|p-h\|_1\le e^{4b_0}-1\le 15/4081<1/250$ in this range. The reference Fourier coefficient is $e^{-3\pi/2}>1/120$, so $\Re Q_C(0)/(C/e^2)>13/3000$. This yields a negative raw real projection in the specified marking and range. The larger density-based seven-probe interval $12<e^2\tau/(2\pi)\le40/3$ supplies three positive and zero negative chiral zero modes per weight per color uniformly in flat twists. Reading the normalized harmonic at larger $C$ requires $Q_C(0)\ne0$. [Seven-weight contraction and gap](https://github.com/the-omega-institute/trureturing-experiments/blob/9714a9fd9f7e02b054158d6628d1c7b4eb93e60e/experiments/ch39-omega-research/replay/ch39-vortex-seven-chiral-kernels.md) · [Larger density-gap interval](https://github.com/the-omega-institute/trureturing-experiments/blob/23abd047455199142b0d0674fd15ea6744201be3/experiments/ch39-omega-research/replay/ch39-vortex-density-gap.md)

At fixed square metric and couplings every member of the transported vortex orbit has the same bosonic action. Under a joint pullback the probe spectra are unitarily equivalent if their auxiliary connections are pulled back too. The seven-weight gap and kernel dimensions apply to arbitrary flat twists even when those auxiliary twists are held fixed. The observable uses a marked spatial mode and the externally prescribed ordinate-to-angle map. The translation-invariant action supplies neither that sampling measure nor the selection of prime 19. The chosen smoothing uses the prime-power spacing and requires no fit to zero values. Uniform averaging over the full transport circle would give zero for this Fourier mode. The square-metric branch is the one used in the harmonic proof. The upstream shape minimum occurs at ratio $1:3$. In the pinned five-point bandwidth result, a corrected determinant of distinct Wilson-loop readouts on the nineteen-point shell develops a cubic onset when the window first reaches the atom at $\log 19$. That finite-width result and the isolated $3\log19$ mode have separate hypotheses and observables. [Vortex transport and metric scope](https://github.com/the-omega-institute/trureturing-experiments/blob/fdb8a8885802c8bed006956c2852e89b879b04ae/experiments/ch39-omega-research/replay/ch39-vortex-zeta-holonomy.md) · [Wilson bandwidth result](https://github.com/the-omega-institute/trureturing-experiments/blob/96d2db6c20f2117f27b65e85d450d6de5aec7f39/experiments/ch39-omega-research/replay/ch39-prime19-optimal-bandwidths.md)

- **Q1.** The harmonic is an arithmetic readout on a prescribed background. Its coupling to inverse-coupling shifts, renormalization and matching thresholds, the Higgs quartic and the electroweak-to-Planck ratio requires a common-action derivation.
- **Q2.** The pinned continuum probe theorem supplies seven $(3,0)$ chiral kernel counts conditional on the stated flux. Unique flux selection and the discrete four-dimensional Weyl operator, index and non-doubling argument remain open.
- **Q3.** The harmonic factor gives a phase for a density mode. Yukawa matrices and singular values, mixing, a neutrino mass operator and baryon-violation selection require independently derived action terms and matrix elements.
- **Q4.** The vortex estimate uses a fixed internal metric. A Lorentzian spin-two limit, gravitational normalization and a dynamical vacuum-energy estimate require separate derivations inside the common microscopic action. [Original four problems](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## Replay

Run the following with Python 3.12.13, python-flint 0.9.0 and FLINT 3.6.0.

    python3 -B ch39-vortex-prime19-finite-zero-bias.py

The replay evaluates the bounds from the displayed formulas with exact fractions and 160-bit Arb. FLINT's count routine gives 186,614 and 402,145 positive zeros at the two target heights. Their sign intervals use the analytic explicit formula and tails. The direct ordinate sanity check sums 1,561 enclosed positive ordinates through 2048 and isolates the next above the endpoint. The paired low-height reference interval is centered at $-47.87114187647912579\ldots$. The five cited experiment commits are ancestors of the fixed public research snapshot below. The original four problems are pinned to a separate book commit. The indexed ordinate balls through 2048 independently reproduced the pinned vortex fixture's SHA-256 fingerprint, including the matching first, last included and first excluded ordinate enclosures. [Research branch commit](https://github.com/the-omega-institute/trureturing-experiments/commit/afd6de1a712f8f59cc676dddf3c400b5cf141c5c)
