# A surface term from the sharp marked radiation cutoff

The second-order one-phonon phase depends on how the internal pair is cut off. In the fixed marked scalar chart, cutting off the centered relative momentum and cutting off the two daughter momenta give the same \(R^{10}\) term. Their difference has a positive \(R^9\) leading coefficient. Its dependence on the incoming momentum rules out a parity-even, rotation-invariant spatially local quadratic representative of fixed finite derivative order for this difference. [Research issue #2227](https://github.com/the-omega-institute/trureturing-experiments/issues/2227) · [Connected one-phonon coefficient](https://github.com/the-omega-institute/trureturing-experiments/pull/2220)

## Centering the internal pair

Keep the fixed marked radiation volume and scalar curvature chart on the flat three-torus. The incoming lattice mode \(k\) is nonzero and fixed, \(K=|k|\), \(c=1/\sqrt3\), and \(t=\eta-\eta_{\rm B}>0\) is conformal time since the bang. Let \(f\) be a nonzero real compact smooth time window at positive volume. Use \(H=1/t\), \(L=(3Mca_{\rm rad})^{-1}\), \(M=M_P\), \(a=a_{\rm rad}t\), and \(P_*=M^2a_{\rm rad}^2L^3/(4c^{7/2}\sqrt{2{\cal V}})\) with \({\cal V}=(2\pi)^3\).

In the connected second Dyson coefficient subtract the vacuum at the same cutoff. The remaining split channel has \(p+q=k\), and the stimulated channel has \(p+q=-k\). Write \(p+q=v\), where \(v=\pm k\), and \(r=p-v/2=(p-q)/2\). The centered cutoff is \(|r|\le R\). The daughter cutoff is \(|r\pm v/2|\le R\). The incoming mode is admitted for all sufficiently large \(R\). With \(r=\rho n\), \(n\in S^2\), the daughter cutoff has exact radial boundary
\[
 \rho_{\rm d}(n)=
 \sqrt{R^2-\tfrac14(K^2-(v\cdot n)^2)}-\tfrac12|v\cdot n|.
\]
Thus the centered cutoff adds a shell with limiting radial thickness \(K|u|/2\), where \(u=\widehat k\cdot n\). The approximation error in the thickness is \(O_K(R^{-1})\), uniformly in direction. The centered lattice is the coset \(\mathbb Z^3-v/2\).

The two time-ordered contributions have the same high-pair mismatch \(2c\rho+O_K(1)\). The full distinct-pair amplitude in either has squared leading magnitude \(\rho^8|G_k(t,n)|^2\), with
\[
 |G_k(t,n)|^2=\frac{4P_*^2 c^6t^6}{9K}
  \big[(cK)^2(A+3B)^2+H^2(2A+5B)^2\big],\qquad
 A=\frac{K^2(1-u^2)}{4H^2},\quad B=\frac{3u^2-1}{2}.
\]
Moving between the uncentered and centered radial directions changes the coefficients only by \(O_K(\rho^{-1})\) relative to their leading scale. By time integration at the diagonal, the imaginary contribution per ordered high pair, before the count factor \(1/2\), is
\[
 \frac{\rho^7}{2c}\int f(t)^2|G_k(t,n)|^2\,dt+O_K(\rho^6).
\]
The shell has \(O_K(R^2)\) lattice points by comparison with unit cells, so the errors sum to \(O_K(R^8)\). The finitely many repeated and resonant pairs are outside this large-radius shell.

## Weighted shell limit

For any fixed smooth function \(\varphi(n,s)\) with compact support in \(s\), put
\(F_R(x)=\varphi(x/|x|,R-|x|)\) on its radial shell and extend it by zero. We use
\[
 R^{-2}\sum_{x\in\mathbb Z^3+\alpha}F_R(x)
       \longrightarrow\int_{S^2}\int_{\mathbb R}\varphi(n,s)\,ds\,d\sigma(n)
\]
for any fixed coset shift \(\alpha\). To prove it, the sphere Fourier integral at radius \(R-s\) has bound \(O((R|m|)^{-1})\) at frequency \(m\ne0\), uniformly in its direction. This follows by integrating the smooth longitude average in the polar variable. The sphere measure contributes \(O(R^2)\), so \(|\widehat F_R(m)|=O(R/|m|)\). Convolving in \(x\) with a smooth unit-mass kernel of width \(\varepsilon=R^{-1/4}\) changes the lattice sum by \(O(R^2\varepsilon)\), since the gradient is bounded and both supports lie in a fixed-width shell. Poisson summation bounds the nonzero frequencies by \(O(R\varepsilon^{-2})\). The lattice shift enters only through a phase, and both errors are \(o(R^2)\). The zero frequency has the claimed limit by the radial Jacobian.

This smooth test limit also applies to the angular weight times the indicator \(0\le s<K|u|/2\). Both boundary graphs have zero \(ds\,d\sigma\) measure. Approximate them from either side by smooth tests on a fixed compact radial strip. The exact cutoff thickness differs from the limiting thickness by \(O_K(R^{-1})\), so the same argument squeezes the exact shell. This works whether some components of the lattice shift are half integers or all are integers.

Each channel contributes the factor \((1/2)(1/(2c))(K/2)\) from the pair order, mismatch, and thickness. The two angular profiles have the same squared magnitude, so the combined coefficient is \(K/(4c)\) times the angular integral weighted by \(|u|\). With \(Z=K^2/(4H^2)\), the normalized sphere moments are
\[
 \langle|u|A^2\rangle=Z^2/6,\qquad
 \langle|u|AB\rangle=0,\qquad
 \langle|u|B^2\rangle=1/8 .
\]
They follow from \(\langle |u|u^{2j}\rangle=1/(2j+2)\). Therefore
\[
\begin{split}
 \operatorname{Im}(d_R^{\rm centered}(k)-d_R^{\rm daughter}(k))
 &=R^9\,\frac{4\pi P_*^2c^5}{9}
   \int_0^\infty f(t)^2
       \left[\frac{K^6t^{10}}{288}+\frac{K^4t^8}{24}
                         +\frac{3K^2t^6}{8}+\frac{25t^4}{8}\right] dt
    +o_K(R^9).
\end{split}
\]
Here each \(d_R\) means the vacuum-subtracted connected coefficient of that scheme. All the displayed terms in the integral are positive.

## Spatial locality of the difference

A rotation-invariant, parity-even local quadratic Hamiltonian in the fixed scalar canonical field and momentum can use finite differential symbols \(a_t(K^2)\), \(b_t(K^2)\) and \(d_t(K^2)\) for the field square, momentum square and symmetrized mixed term. Its one-phonon diagonal relative to vacuum is
\[
        \frac{a_t(K^2)}{2cK}+\frac{cK\,b_t(K^2)}2 .
\]
The mixed symbol has zero diagonal. After any time integration this is of the form \(P(K^2)/K\) with a polynomial \(P\). A pointwise leading limit of such symbols, at cutoff-dependent coefficients with a common finite degree bound, has the same form. Indeed finitely many distinct values along \(k=ne_1\) determine the polynomial coefficients by a Vandermonde system.

The \(R^9\) scheme difference above is a nonzero even polynomial in \(K\). If it were \(P(K^2)/K\) for all \(K=n\) on the axial lattice, multiplying by \(K\) would give equal even and odd polynomials on infinitely many positive integers. That is impossible for a nonzero polynomial. Thus the two schemes cannot both have their term of this order removed by subtractions of this fixed finite local class. The claim concerns the regulator difference of the connected diagonal. A subleading operator subtraction on all Fock sectors remains open.

## Replay

    python3 -B ch39-marked-radiation-cutoff-surface.py

The Python replay uses NumPy and SciPy. It checks doubled integer lattice coordinates against independent enumeration, including half-lattice shifts. Exact angular moments and independent Gauss quadrature produce the same coefficient. At \(R=384\) the three leading weighted shell sums are within \(0.73\%\) of their continuum limits.
