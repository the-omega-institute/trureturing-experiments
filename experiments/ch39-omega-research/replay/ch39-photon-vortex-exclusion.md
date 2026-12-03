# A charged variation and energy bounds for a photon in the weak Higgs phase

Consider the classical weak Yang–Mills–Higgs model with fixed determinant connection of curvature \(6\pi e_{13}\). Take the square or specified \(1:3\) product metric, with both factor areas one. Write \(w=v^2\), \(\kappa=\lambda_H/g^2>1/4\), and \(X=g^2w/\pi\). The open intermediate phase is \(3\pi/(2\lambda_H)<w<6\pi/g^2\). A photon means a conventional internal transverse electromagnetic zero mode with nonzero weak block. If an absolute minimum has such a photon, the Higgs line has degree \(d=1\) or \(2\) on the \(13\) torus. The following outward rational bounds are necessary.

| Metric | \(X\) at \(\kappa=1\), where only \(d=1\) is allowed | Necessary \(\kappa\) for \(d=2\) |
| --- | --- | --- |
| Square | \(2.887074<X<4.126960\) | \(\kappa>25.636490\) |
| \(1:3\) | \(2.887074<X<4.014642\) | \(\kappa>46.943579\) |

The upper cutoffs have exact descriptions below. These are written continuum proofs with a rational certificate for their numerical steps. Existence in either surviving interval is open. [Fixed weak action][action] · [Phase boundaries][phases] · [Previous photon window][photon]

## 1. Reduction to the occupied line

Set \(b=3\pi\). The weak action is the integral of \(\operatorname{tr}\sum_{i<j}F_{ij}^2/(2g^2)+|DH|^2+\lambda_H(|H|^2-w)^2\), with Hermitian curvature and \(D=d-iA\). The weak bundle and determinant connection pull back from the \(13\) torus. Dropping the other curvature and gradient squares gives a lower bound by the average of the two-dimensional energies. Every \(13\) slice has the same two-dimensional infimum, and a two-dimensional trial pulled back along the \(24\) factor has exactly its two-dimensional energy. Thus a smooth four-dimensional global minimum gives global minima on its \(13\) slices. The independent additive flavor action is held at the same configuration in these comparisons. [Slicing and regularity][quartic]

A transverse photon generator is parallel and annihilates \(H\). Since \(H\) is nonzero somewhere in the open intermediate phase, its weak block splits the bundle into parallel lines \(M\oplus L\) with \(H\in\Gamma(L)\). The Jensen comparison in the previous photon window, with \(f=2\pi d\) the flux of \(L\), gives
\[
 \frac{f+(2\sqrt{\lambda_H}/g)|b-f|}{2\lambda_H}<w<
 \frac{2b}{g^2}-\left(\frac1{g^2}-\frac1{4\lambda_H}\right)f .
\]
In particular, if \(\kappa=1\), then \(d=1\) and \(2<X<9/2\). If \(d=2\), then \(\kappa>1\), \(X<2+1/\kappa\) and \(2\kappa X-4>0\). These are the only cases used below. [Jensen bounds and generator][photon]

## 2. Charged curvature, Higgs variation and translation average

Use orthonormal coordinates \(x,y\) on the area-one torus \(T\). Let \(B=F_{L,xy}\), \(\psi=gH\), \(m=|\psi|^2\), and \(S=g^2w\). The line energy multiplied by \(g^2\), up to its constant term, is
\[
 \int_T \big((B-b)^2+|D_L\psi|^2+\kappa(m-S)^2\big).
\]
The scalar Euler–Lagrange equation is \(D_L^*D_L\psi=2\kappa(S-m)\psi\). The identity \(\Delta m=2|D_L\psi|^2+4\kappa(m-S)m\) gives \(0\le m\le S\) at a smooth solution. A nonzero section of a positive-degree line has a zero, so \(m\) is nonconstant.

Let \(R=M\otimes L^{-1}\) and \(C=F_{R,xy}=2b-2B\). In the scaling above, vary the two upper connection entries by \(t p_x,t p_y\) and the upper component of \(gH\) by \(t\chi\), for real \(t\). The lower connection entries are their conjugates. The full charged block of the coefficient of \(t^2\) is
\[
\begin{split}
 Q_{\rm ch}(p_x,p_y,\chi)=\int_T\Big(
 &|D_x^Rp_y-D_y^Rp_x|^2-2C\operatorname{Im}(\bar p_x p_y)
   +\sum_{i=x,y}|D_i^M\chi-i p_i\psi|^2\\
 &+2\operatorname{Re}\sum_{i=x,y}\overline{D_i^L\psi}\,(-i\bar p_i\chi)
   +2\kappa(m-S)|\chi|^2\Big).
\end{split}
\]
Indeed the upper entry of the linearized curvature is \(D_x^Rp_y-D_y^Rp_x\). The upper diagonal entry of \(-i[\delta A_x,\delta A_y]\) is \(-2\operatorname{Im}(\bar p_xp_y)\), and the lower diagonal entry is its negative. In the scalar gradient the upper entry is linear in \(t\), while the lower entry gains \(-it^2\bar p_i\chi\). The scaled Hessian evaluated twice on the direction is \(2Q_{\rm ch}\). At a critical point the infinitesimal gauge directions are null, by differentiating gauge invariance. The trial below proves descent directly through an allowed path of connections.

For \(d=1\), \(R\) has degree one. The kernel of \(D_x^R+iD_y^R\) has complex dimension one by Riemann–Roch and the vanishing on the negative-degree dual. Take a nonzero \(p\) in this kernel and choose \(p_x=p,\ p_y=ip,\ \chi=0\). The linearized curvature vanishes and the curvature changes by \(t^2\operatorname{diag}(-2,2)|p|^2\). The exact scaled energy variation is
\[
 g^2(E(t)-E(0))=2t^2\int_T(m-C)|p|^2+4t^4\int_T|p|^4 .
\]
At a given background this is a test using that background's root holonomies. Its negative quadratic sign suffices for strict descent. [Parallel split variation][phases]

Solve \(\Delta u=B-f\) with real mean-zero \(u\), and use \(*du=-u_y\,dx+u_x\,dy\). The connection \(a_L^0=a_L-*du\) has constant curvature \(f\). The actual root connection differs from its constant-curvature reference by \(-2*du\), hence
\[
 D_x^R+iD_y^R=e^{2u}(D_x^{R,0}+iD_y^{R,0})e^{-2u}.
\]
We use \(p=e^{2u}p_0\) with \(\|p_0\|_2=1\) for each reference root. Now translate \(L,a_L,\psi\) together by a point of \(T\) and reconstruct \(M=\det(W_{\rm weak})\otimes L^{-1}\) with the original determinant connection. Every translated configuration has the original energy. All the resulting rank-two bundles are isomorphic by degree classification on the torus. To fix the determinant of a unitary isomorphism, multiply one line by the inverse determinant discrepancy.

After pulling the integrals back by the inverse translation, \(u\) and \(m\) return to their original profiles. The root reference twist changes by the translation discrepancy of the determinant connection since \(R=\det(W_{\rm weak})\otimes L^{-2}\). In unit-period coordinates its flat phases in turns are \((3t_y,-3t_x)\) up to the sign of the translation. This follows by integrating the constant determinant curvature over the rectangles swept by the two cycles. The resulting covering of the flat-character torus pushes probability Haar measure to probability Haar measure. The same calculation with degree one identifies the twists of the constant-curvature root with its translates, each with unique normalized \(p_0\) up to phase. The average of their translated densities is \(1\), since \(\int_T|p_0|^2=1=\operatorname{area}T\).

Write \(\rho=e^{4u}\), \(\langle h\rangle_\rho=\int_T\rho h/\int_T\rho\), \(\delta=\langle S-m\rangle_\rho\), and \(G=\langle|\nabla u|^2\rangle_\rho\). Here \(C=f-2\Delta u\) since \(d=1\). With \(\langle\Delta u\rangle_\rho=-4G\), the translation mean of the quadratic coefficient divided by \(2\int_T\rho\) is
\[
 S-f-\delta-8G .
\]
The normalization is taken after averaging the modes with unit constant-curvature norm. A negative mean implies a descending charged trial on at least one equal-energy translate of the background. This rules out absolute minimality of the original background even when its individual trial coefficient is unknown.

## 3. Lower exclusion from the scalar equation

Set \(\varphi=e^{2u}\psi\), \(K=\langle m|\nabla u|^2\rangle_\rho\), and \(J=\langle m(S-m)\rangle_\rho\). Testing the scalar equation with \(e^{4u}\psi\) gives \(\|D_L\varphi\|_2^2=(\int_T\rho)(2\kappa J+4K)\). The magnetic identity for \(a_L^0\) gives \(\|D_L^0\varphi\|_2^2\ge f\|\varphi\|_2^2\). Since \(D_L^0=D_L+i*du\), the triangle inequality yields
\[
 \sqrt{f(S-\delta)}\le\sqrt{2\kappa J+4K}+\sqrt K,\qquad
 K\le SG,\qquad J=\delta(S-\delta)-\operatorname{Var}_\rho(m).
\]
The variance is strictly positive for nonzero \(\psi\). If \(\psi=0\), the mean is negative directly. If \(\psi\ne0\), the mean is negative for \(S\le f\) since \(\delta>0\). For \(S>f\), Young's inequality \((a+c)^2\le(8/7)a^2+8c^2\) gives a strict descent whenever
\[
 (S-f)\max\left(\frac{16\kappa}{7},\frac{11S}{7f}\right)\le f .
\]
Indeed if the mean is nonnegative, then \(\delta+8G\le S-f\), \(S-\delta\ge f\), and the preceding inequalities give \(f<(16\kappa/7)\delta+(11/7)(S/(S-\delta))8G\). This proves the general test, including its equality endpoint. At \(\kappa=1\) it recovers the proposed cutoff \(X=23/8\).

The same triangle inequality gives a sharper benchmark cutoff before applying Young's inequality. For \(\kappa=1\) and a hypothetical nonnegative mean, set \(A=S/f=X/2\), \(z=A-1>0\), and \(r=z-\delta/f\in[0,z]\). Then \(S-\delta=f(1+r)\), \(8G\le fr\), and \(K/[f(S-\delta)]\le k=Ar/[8(1+r)]\). The variance gives the strict inequality
\[
 1<\sqrt{2(z-r)+4k}+\sqrt k .
\]
At fixed \(r\) the right side increases with \(A\), so it suffices to bound it by one at \(A=2.887074/2\) for all \(0\le r\le A-1\). At this endpoint \(k<1\) and
\[
 N=(1-2z+2r)(1+r)-3Ar/8>0 .
\]
The desired inequality is equivalent to \(N^2-(A/2)r(1+r)\ge0\), by squaring with these signs. The rational replay covers the full interval by ten subintervals on each of which the degree-four polynomial has positive Bernstein coefficients. This excludes the whole lower range through \(X=2.887074\), inclusively.

## 4. A strict lower energy bound for a positive-degree line

Return to the unscaled energy \(E\). Let \(n=|H|^2\), \(x_0=\int_T n\), \(\eta=\lambda_H-g^2/4\) and \(E_0=b^2/g^2+\lambda_H w^2\). The maximum principle gives \(0<x_0<w\) on a nonzero line minimum, using its zero on \(T\). Define
\[
 U=\|(D_x^L+iD_y^L)H\|_2,\quad
 V=g^{-1}\|B-f+(g^2/2)(n-x_0)\|_2,\quad
 \sigma=\|n-x_0\|_2 .
\]
The magnetic gradient identity and completing the square give the exact equality
\[
 E-E_0=\frac{(b-f)^2}{g^2}-(2\lambda_H w-f)x_0+\lambda_H x_0^2
        +U^2+V^2+\eta\sigma^2 .
\]

Let \(\ell\) be the larger physical side length, and \(Y\) its coordinate in unit periods. Choose the constant-curvature reference on \(L\) with its flat part and work in a gauge with coexact difference \(\alpha\) from this reference. The first positive scalar Laplacian eigenvalue \(\mu=4\pi^2/\ell^2\) gives \(\|\alpha\|_2\le(gV+(g^2/2)\sigma)/\sqrt\mu\). For \(P\) the projection onto the reference magnetic zero modes and \(a=\sqrt{w/\mu}\), the commutator \([D_+^0,(D_+^0)^*]=2f\), with \(D_+^0=D_x^0+iD_y^0\), gives
\[
 \|(1-P)H\|_2\le \frac{U+a(gV+(g^2/2)\sigma)}{\sqrt{2f}}.
\]
Here the commutator gives the lower bound for \(D_+^0(D_+^0)^*\), hence the same bound for the nonzero spectrum of \((D_+^0)^*D_+^0\).

The compression of multiplication by \(e^{2\pi i dY}\) to the reference zero modes is scalar with modulus \(q=e^{-\pi d/(2\ell^2)}\). In a Landau gauge on the cover, Fourier momenta in the other unit-period coordinate are grouped by residues \(j\bmod d\). Their centers in \(Y\) are \((j+\theta)/d\) and integer translates, with squared Gaussian envelope \(e^{-2\pi d\ell^2(Y-(j+\theta)/d)^2}\) for a flat shift \(\theta\). Integrating over the other coordinate kills cross terms across momenta. The Gaussian characteristic function at frequency \(d\) has the same phase for all centers modulo integers and has modulus \(q\). Unit normalization gives the scalar compression for all flat parts. This is also the full-period case of magnetic plane-wave compression. [Magnetic translations][selector]

The two rank-one orthogonal projections onto \(H/\sqrt{x_0}\) and \(PH/\|PH\|_2\) differ in trace norm by \(2\|(1-P)H\|_2/\sqrt{x_0}\). The weighted expectation of the multiplier changes by at most that quantity. Parseval on the real \(n\) bounds its nonzero Fourier coefficient by \(\sigma/\sqrt2\), using the two opposite frequencies. If \(PH=0\), \(q\le1\) gives the same resulting inequality directly. Thus
\[
 qx_0\le \sigma/\sqrt2+2\sqrt{x_0}\|(1-P)H\|_2 .
\]
Cauchy–Schwarz with weights \(1,1,\eta\) now gives
\[
 \begin{split}
 C_*(z,w)&=\frac{(1/\sqrt2+g^2a\sqrt{z}/\sqrt{2f})^2}{\eta}
             +\frac{2z}{f}(1+g^2a^2),\\
 U^2+V^2+\eta\sigma^2&\ge q^2x_0^2/C_*(x_0,w).
 \end{split}
\]
Because \(C_*(z,w)\) is strictly increasing in \(z\), \(\beta=q^2/C_*(w,w)>0\) yields a strict bound after minimizing a quadratic over \(x_0\ge0\),
\[
 E>E_0+m_f,\qquad
 m_f=\frac{(b-f)^2}{g^2}
       -\frac{(2\lambda_Hw-f)_+^2}{4(\lambda_H+\beta)}.
\]

## 5. Center and split competitors

For a unit center zero mode \(\phi\) let \(I_0=\int_T|\phi|^4\). Its fixed-connection amplitude trial minimizes to \(E_0-(2\lambda_H w-b)^2/(4\lambda_H I_0)\). In the parallel split background, choose a unit degree-three root zero mode \(p\) with \(I_3=\int_T|p|^4\). Minimizing the exact quartic charged variation gives \(E_s-g^2(2b/g^2-w)^2/(4I_3)\) where \(E_s=2b^2/g^2\). Therefore the two necessary strict inequalities are
\[
 m_f+\frac{(2\lambda_H w-b)^2}{4\lambda_H I_0}<0,\qquad
 m_f+E_0-E_s+\frac{g^2(2b/g^2-w)^2}{4I_3}<0 .
\]
[Fixed center trial][action] · [Exact split trial][phases]

Both reference zero-mode spaces have dimension three. The compressed Fourier multiplier at physical wave vector \(\xi\) is \(e^{-|\xi|^2/(4B_0)}\) times a unitary magnetic translation, with \(B_0=b\) at the center and \(B_0=2b\) on the split root. This is the oscillator vacuum expectation of the covariant displacement. The two basic translations commute up to primitive cube roots, with exponents \(2/3\) at the center and \(1/3\) on the split root, up to orientation. In each space choose a unit eigenstate of the translation with index \((1,1)\). Only indices \((j,k)\) with \(j=k\bmod3\) can have nonzero expectation by the commutation rule. For those indices the operators are powers of the chosen translation up to phases, so the expectation has modulus one. Parseval gives in both cases
\[
 I=a_0 b_0+2a_1 b_1,\quad
 a_r=\sum_{j\equiv r\ (3)}e^{-c j^2\ell^2},\quad
 b_r=\sum_{k\equiv r\ (3)}e^{-c k^2/\ell^2},
\]
where \(c=2\pi/3\) for \(I_0\) and \(c=\pi/3\) for \(I_3\). The latter coefficient uses the split root's curvature \(6\pi\). [Oscillator compression and center quartic][quartic]

At \(d=1,\ \kappa=1\) put
\[
 T(X)=\frac{e^{-\pi/\ell^2}}{
 (1/\sqrt2+\ell X/(4\sqrt\pi))^2/(3/4)
 + X(1+\ell^2X/(4\pi))}=\beta/g^2 .
\]
The split comparison is
\[
 F(X)=2X-9+\frac{(X-1)^2T(X)}{1+T(X)}+\frac{(6-X)^2}{4I_3}<0 .
\]
On \(2<X<9/2\) the first term plus the last term is strictly increasing since \(I_3\ge1\). The middle term is strictly increasing for \(X>1\) since its denominator, after writing \(T\) as a constant over a quadratic, has positive coefficients and logarithmic derivative less than \(2/X\). The root \(X_*\) is bracketed by \((4.126959,4.126960)\) on the square and by \((4.014641,4.014642)\) on the \(1:3\) metric. The necessary upper limit is \(X<X_*\), and Section 3 supplies the lower limit.

For \(d=2\), put \(Z=2\kappa X-4\). The old Jensen bounds imply \(0<Z<4\kappa-2\). Even dropping the positive correction \(\beta\), the center comparison requires \(4\kappa-Z^2+(Z+1)^2/I_0<0\). This expression is concave in \(Z\) and positive at \(Z=0\). Its value at \(Z=4\kappa-2\) is \(4\kappa-(4\kappa-2)^2+(4\kappa-1)^2/I_0\). It is a concave quadratic in \(\kappa\), positive at \(\kappa=1\) and tending to \(-\infty\) since \(I_0>1\). Thus the degree-two candidate requires \(\kappa\) strictly above its unique root larger than one. The certificate brackets this root in \((25.636490,25.636491)\) and \((46.943579,46.943580)\), respectively.

## Reproduction and the four questions

Run `python3 -B ch39-photon-vortex-exclusion.py` from the replay directory or unpacked archive. The program checks its source digests and reproduces [the rational result](ch39-photon-vortex-exclusion.json). It uses Machin's formula, Taylor bounds for the exponentials, and a bound \(2R^{36}/(1-R^{13})\) for the Gaussian terms with \(|j|\ge6\), where \(R\) is an upper bound for the single-step Gaussian factor. The \(1:3\) metric uses \(\ell^2=\sqrt3\). The finite checks cover the stated endpoint inequalities and sample the charged curvature algebra. The continuum arguments above supply the analytic claims.

The surviving range still needs a coupled Hessian estimate modulo gauge at the actual minimizing line vortex, and a comparison with the energy infimum over irreducible weak fields. The strongest conclusion here is a restriction on which classical weak backgrounds can occur. The four original questions have the following remaining dependencies. [Chapter 39 questions][questions]

1. The first question uses an electroweak background. The shared microscopic partition function still has to derive this weak action and its couplings, as well as the RG thresholds, Higgs calibration and absolute scale.
2. The second question needs a discrete chiral operator and measure, with a unique three-family selection derived from the microscopic action. The determinant degree in this calculation is fixed.
3. The third question uses weak and Higgs backgrounds for the charged current. It still needs the physical vacuum, Yukawa singular values and mixing, a neutrino mechanism and the quantum baryon selection rule.
4. The fourth question needs the spin-two Lorentzian continuum limit, Newton normalization and a noncircular cosmological constant calculation.

The actual-zero cubic selector supplies a fixed-probe ranking. Its coefficients, the nineteen-point shell geometry and the Omega mathematics would need a dynamical map to this same continuum action. The benchmark \(\kappa=1\) is a parameter choice for an exclusion test. [Fixed actual-zero selector][selector]

[action]: https://github.com/the-omega-institute/trureturing-experiments/blob/9a41f86532639d920249cb02f7defc802e7d4d64/experiments/ch39-omega-research/replay/ch39-central-weak-vortex.md
[phases]: https://github.com/the-omega-institute/trureturing-experiments/blob/d0dc80b1d64ae4c5e37af134d6b5d62f9cc92574/experiments/ch39-omega-research/replay/ch39-weak-phase-diagram.md
[quartic]: https://github.com/the-omega-institute/trureturing-experiments/blob/4f26411ee64dd6cc647955e9f1d18a0c9eabb567/experiments/ch39-omega-research/replay/ch39-weak-quartic-selection.md
[photon]: https://github.com/the-omega-institute/trureturing-experiments/blob/fdbd16753e1e9105a4f1e15dc75e100dd030c725/experiments/ch39-omega-research/replay/ch39-photon-flux-window.md
[selector]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-prime-cubic-flux-selector.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
