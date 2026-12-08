# The pure trace vacuum column of the actual marked scalar row

In the regular expanding marked radiation model, the quadratic trace-momentum row contains both a local negative term and a positive spatial gradient term. In the trace Gaussian with polynomially decaying coordinate variances used to construct the transverse family for smooth labels, this gradient term produces a divergent two-trace vacuum column for the original homogeneous equal-time test. Its squared norm grows as a power of the Fourier radius. [Research issue #2097](https://github.com/the-omega-institute/trureturing-experiments/issues/2097) · [Adapted trace variables](https://github.com/the-omega-institute/trureturing-experiments/pull/2031) · [Positive marked density root](https://github.com/the-omega-institute/trureturing-experiments/pull/2007)

## The actual quadratic trace-momentum coefficient

Use the comoving expanding homogeneous slice of the model with \(c_{13}=0\), no extra cosmological term, \(\gamma_0=\ell^2 I\), spatial volume density \(v_\gamma=\ell^3\), and \(K_{ij}=h\gamma_{0,ij}\), where \(\ell,h>0\). Write \(a_0=2/3+c_2>0\). The canonical normalization of the trace momentum is \(P_j=L[e_j]/\kappa\) with \(\kappa=-2h/h_D\), as in the adapted linear chart. Here \(h_D>0\) is the rest density derivative of material energy. Let \(P(x)=\sum_j P_j e_j(x)\) in the real Fourier basis orthonormal for the coordinate volume measure. On the linear affine subspace \(Q=0\) with every adapted complementary variable at its background value, the old canonical variations are
\[
 \delta\gamma_{ij}=0,\qquad
 \delta\pi_\gamma^{ij}=\tfrac13 P(x)\gamma_0^{ij}.
\]
This is because the adaptation replaces the old trace momentum by that momentum plus a linear function of the fixed trace coordinate and the complementary variables. All covector fields and other momenta stay at their background values there.

At this fixed metric the part of the other Hamiltonian depending on the trace \(T=\gamma_{0,ij}\pi_\gamma^{ij}\) is
\[
 H_{\rm other}=-\frac{2T^2}{9M_P^2 v_\gamma a_0}.
\]
In fact the kinetic action along pure trace is \(-M_P^2 v_\gamma a_0(\operatorname{tr}K)^2/2\). Its trace momentum is \(-3M_P^2v_\gamma a_0\operatorname{tr}K/2\). The background has \(T_0=-9M_P^2v_\gamma a_0h/2\) and rest material energy \(m_0=9M_P^2v_\gamma a_0h^2/2\) from the background constraint. Consequently the first and second Taylor coefficients of \(H_{\rm other}(T_0+\epsilon P)\) are \(2hP\) and \(-h^2P^2/m_0\). The other-field spatial momentum density at this variation is exactly \(\delta C_i^{\rm other}=-(2/3)\partial_iP\). The spatial divergence in the lapse term vanishes on this data because the other canonical momenta in it all vanish. [Regular Hamiltonian chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2027) · [Homogeneous trace kinetic term](https://github.com/the-omega-institute/trureturing-experiments/pull/2010)

For the material equation of state \(m(D)=C D^{1+w}v_\gamma^{-w}\), the material Legendre energy near zero momentum is
\[
 \mathcal E(D,S)=m(D)+\frac{S}{2(1+w)m(D)}+O(S^2),\qquad
 S=\gamma_0^{ij}C_i^{\rm other} C_j^{\rm other}.
\]
This follows by expanding the analytic velocity solution in the momentum norm and then taking the Legendre transform. At rest \(h_D=(1+w)m_0/D_0\) and \(h_{DD}=w h_D/D_0\). For \(D_*(\epsilon)=D_0+\epsilon D_1+\epsilon^2D_2+\cdots\), the first equation gives \(D_1=-2hP/h_D\). At second order, the material density term contributes \(h_D D_2+\tfrac12 h_{DD}D_1^2\); its solved spatial momentum contributes \(2|\nabla P|_{\gamma_0}^2/[9(1+w)m_0]\). Hence the normalized second coefficient is
\[
 \frac{D_2}{\kappa}=\frac{1}{2h m_0}\left[
   \frac{2}{9(1+w)}|\nabla P|_{\gamma_0}^2
        -\frac{1-w}{1+w}h^2P^2\right].
\]
In particular, for radiation \(w=1/3\) the coefficients inside the bracket are \(1/6\) and \(-h^2/2\). This is a restriction of the original equal-time quadratic row.

## Projecting the full quadratic vacuum column

For the constant spatial smearing \(f=1\) each real Fourier oscillator in the adapted trace pair has the momentum-square coefficient
\[
 a(k)=\frac{\ell^{-2}|k|^2/6-h^2/2}{2h m_0}.
\]
Take the reference trace Gaussian with centered coordinate variance \(\sigma_k^2=\langle k\rangle^{-2s_0}\), \(s_0>6\), and the corresponding momentum operator with factor \(\hbar\). Use the product with all complementary vacuum factors. For a fixed trace oscillator the two-excitation coefficient of \(P_k^2\Omega\) has magnitude \(\sqrt2\,\hbar^2/(4\sigma_k^2)\). Choose the phase convention in which the coordinate creation coefficient is real, so the momentum-square coefficient has negative real sign.

We can estimate the remaining quadratic terms of the full row in the same projection. A term with at most one trace leg cannot produce two trace quanta. Pure trace terms with two coordinate legs have creation magnitude \(O(\sigma_k^2)\) per coefficient, and mixed coordinate–momentum terms have magnitude \(O(\hbar)\) per coefficient. Their coefficient Fourier multipliers have growth at most \(O(\langle k\rangle^6)\). To verify the degree bound, use the first root variation before counting derivatives. Its square could contain four derivatives when expressed using the original scalar curvature. After replacing it using \(L=\kappa P\), that product is a multiple of \(P^2\). The remaining second coefficient has at most two derivatives in total in the original canonical variables. The inverse linear change uses up to two derivatives per leg. To see why no higher-order composition enters, write the linear row as \(P_i=T_i+(L_QQ)_i+R_i(z)\) in old trace momentum \(T_i\) and complementary coordinates \(z\). Homogeneity and spatial reflection symmetry give a self-adjoint constant-plus-Laplacian operator \(L_Q\). Since the \(P_i\) commute, their complementary parts satisfy \(\{R_i,R_j\}=0\). Recovering \(z=z^\perp+\sum_j\{z,R_j\}Q_j\) therefore leaves every linear \(R_i(z)\) unchanged. The remaining inverse shift operators contain at most two derivatives, from scalar curvature and the first derivative of momenta. The quadratic row in the adapted variables consequently has at most six derivatives in these terms. This estimate includes terms generated by the new trace coordinate in the complementary variables. Their Fourier symbols preserve the constant-test frequency pairing. All these contributions are smaller than the momentum-square amplitude, whose order is \(2s_0+2>14\).

Let \(E_{2,\mathrm{tr}}\) project onto exactly two trace quanta and the complementary vacuum. Using the two derivatives in \(a(k)\), and counting the real sine and cosine labels with the usual full lattice multiplicity, the complete original quadratic marked row obeys
\[
 \lim_{R\to\infty}
 \frac{\|E_{2,\mathrm{tr}}\widehat F_{1,R}\Omega\|^2}{R^{4s_0+7}}
   =\frac{\pi\hbar^4}{2(4s_0+7)(12h m_0\ell^2)^2}.
\]
The factor \(1/8\) in each squared oscillator coefficient comes from the normalized two-excitation vector. The lattice sum of \(|k|^{4s_0+4}/R^{4s_0+7}\) tends to \(4\pi/(4s_0+7)\) by a ball Riemann sum. Lower powers and the finite zero mode do not contribute. Scalar normal ordering acts in the vacuum sector, so has no effect on this projection.

## A wider product-Gaussian obstruction

Consider any product of centered pure trace Gaussians in the same real Fourier basis, with coordinate widths \(\sigma_k>0\) and arbitrary real single-mode momentum shifts by a multiple of the coordinate. Suppose the random trace profile has absolutely summable Fourier coefficients weighted by \(\langle k\rangle^3\), the regularity used for the transverse spacetime generators. Equivalently,
\[
 \sum_k\langle k\rangle^3 \sigma_k<\infty ,
\]
counting the real oscillators. For this equivalence, write the random weighted sum as \(\sum_k d_k|Z_k|\) with \(d_k=\langle k\rangle^3\sigma_k\) and independent standard normal \(Z_k\). If \(\sum_k d_k<\infty\), the random sum has finite expectation. If it diverges, independence gives a zero Laplace transform of the full sum at parameter one. Indeed \(1-\mathbb E e^{-d_k|Z_k|}\) is bounded below by \(c\min(d_k,1)\), by restricting to \(|Z_k|\ge1\). The product tends to zero, so the random sum is infinite almost surely. Passing between real and complex Fourier coefficients changes these weighted absolute sums by fixed factors.

Let \(p_k^+\) be the momentum creation coefficient in one oscillator. Its imaginary part in the coordinate phase convention has magnitude \(\hbar/(2\sigma_k)\) even in the presence of the real momentum shift. The term \(a(k)(p_k^+)^2\) in the double excitation then has magnitude at least a positive constant times \(\langle k\rangle^2/\sigma_k^2\) at large \(k\). The coordinate-square and mixed corrections have magnitudes at most \(C\langle k\rangle^6\sigma_k^2\) and \(C\langle k\rangle^6\sigma_k|p_k^+|\). Their ratios to the actual momentum-square magnitude are bounded by \(C\langle k\rangle^4\sigma_k^4\) and \(C\langle k\rangle^4\sigma_k^2\). Both tend to zero, since \(d_k\to0\). The pair with both quanta in this oscillator provides a lower bound independent of possible other two-trace channels.

In the annulus \(R/2<|k|\le R\), the squared norm is therefore at least a constant times \(R^{16}\sum_k d_k^{-4}\). There are at least \(cR^3\) oscillators in that annulus for large \(R\), by the radial lattice count. Convexity gives \(\sum_k d_k^{-4}\ge N^5/(\sum_k d_k)^4\) for \(N\) positive widths in the annulus. Its sum of widths \(d_k\) tends to zero as \(R\to\infty\). In this wider product class the squared trace-vacuum column divided by \(R^{31}\) thus tends to infinity. The result concerns the original equal-time trace part in the same regular representation class. The spacetime evolution of the full scalar sector and coupled Gaussians remain open.

## Replay

    python3 -B ch39-marked-trace-vacuum.py

The replay computes the pressure root through second order over rational coefficients and checks its homogeneous trace mass term and its gradient term. It also checks the lattice exponent in a regular Gaussian example and includes a nonzero coordinate–momentum term in the oscillator control. The general product lower bound follows from the Gaussian Laplace product and convexity.
