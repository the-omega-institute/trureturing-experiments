# A negative quartic ray in the coupled marked radiation Hamiltonian

Fix a positive conformal reading in the regular marked ADM radiation scalar and tensor model. Use the inversion-even, zero-circulation local relational section, so that the vector momentum is solved and the homogeneous trace-free canonical pairs are retained. Quantize the classical coefficients through degree four by the pure interaction-picture Wick prescription. At a fixed reading this means expressing the classical canonical variables in the chosen free letters before normal ordering. The result below concerns the through-quartic polynomial at a fixed nonzero coupling. [Local relational section](https://github.com/the-omega-institute/trureturing-experiments/blob/603d9d48acb45203c3ba63d53a95a477675b7fb0/experiments/quantum-geometry/marked-radiation-relabeling-slice/README.md) · [Coupled quantization and ordering](https://github.com/the-omega-institute/trureturing-experiments/blob/dedef9f0f41040ac88bc062ab6ca4ca64b86a491/experiments/quantum-geometry/marked-radiation-coupled-formal/README.md)

A single standing scalar momentum wave gives a strictly negative quartic expectation ray at every positive time and every integer wave number. At any fixed spatial cutoff retaining that wave, the occupation-compressed form has infimum bounded above by \(-cK^2\) for sufficiently large maximum occupation \(K\). There is no lower-bounded realization extending the coupled finite-occupation polynomial. The result identifies a failure of the global lower bound that controlled an isolated noncollinear three-mode ladder. [Isolated triad quartic](https://github.com/the-omega-institute/trureturing-experiments/blob/8fe44beb9ac734ddff71ab2974b6952664b45d57/experiments/quantum-geometry/radiation-triad-quartic-stability/README.md)

## A standing momentum seed on the zero-circulation section

On the coordinate \(2\pi\)-torus, set the logarithmic metric shape \(S=0\). For integer \(N\ge1\), prescribe its canonical momentum \(P=\varepsilon p\,\operatorname{diag}(2,-1,-1)/6\) with \(p(x)=\cos(Nx^1)\). The divergence of this tensor is longitudinal, so the exact vector solve at \(S=0\) gives zero vector momentum. The trace equation and translation symmetry in the last two coordinates make the trace a function of \(x^1\). Its full gravitational momentum one-form is \(-2(\varepsilon\,dp+dT)/3\), hence exact on the torus. The configuration has flat spatial curvature and all prescribed momenta other than the selected scalar mode vanish. [Circulation and the nonlinear vector solve](https://github.com/the-omega-institute/trureturing-experiments/blob/eaed6dceeb3d4d9836155d38581c45fa3dba7039/experiments/quantum-geometry/marked-radiation-irrotational/README.md)

At the chosen time write \(a>0\), \(h>0\), \(V=a^3\), \(M=M_P\), and \(\Pi_*=M^2Vh\). Set \(\delta=\varepsilon/\Pi_*\), \(\widehat T=T/\Pi_*\), and \(D=(ah)^{-1}\partial_1\). Divide the constraint by \(M^2Vh^2\). Since \(2\,\mathrm{tr}(P^2)=\varepsilon^2p^2/3\), the resulting density through fourth degree is
\[
 0=\frac{\delta^2p^2-\widehat T^2}{3}+3
     +\frac{(\delta Dp+D\widehat T)^2}{18}
     -\frac{(\delta Dp+D\widehat T)^4}{3888}+O(\delta^6).
\]
The error is the radiation pressure remainder in the squared momentum. In fact the matter energy density is \(m_0+{\mathscr S}/(2s)-{\mathscr S}^2/(12s^3)+O({\mathscr S}^3)\), \(m_0=3M^2Vh^2\), \(s=4M^2Vh^2\), with \({\mathscr S}=(4/9)a^{-2}(\varepsilon\partial_1 p+\partial_1 T)^2\). This gives both displayed pressure coefficients. [Exact fourth-degree constraint and regular branch](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md)

Let \(\widehat T=-3+\sum_{j\ge1}\delta^j\tau_j\). Its linear term vanishes, and the recursion gives
\[
 \tau_2=-\tfrac16p^2-\tfrac1{36}(Dp)^2,\quad
 \tau_3=-\tfrac1{18}Dp\,D\tau_2,\quad
 \tau_4=\tfrac16\tau_2^2-\tfrac1{36}\bigl[(D\tau_2)^2+2Dp\,D\tau_3\bigr]
           +\tfrac1{7776}(Dp)^4 .
\]
Writing \(X=(N/(ah))^2\), the constant and second-harmonic coefficients of \(\tau_2\) are \(-(X+6)/72\) and \((X-6)/72\). Averaging the products in \(\tau_4\) yields
\[
 \langle\tau_4\rangle
 =\frac{X^3+9X^2-18X+162}{93312}
 =\frac{X^3+9(X-1)^2+153}{93312}>0 .
\]
Multiplying the trace coefficient by \(-2ah\) in the conformal Hamiltonian gives the quartic coefficient per coordinate volume
\[
 -\frac{2ah}{\Pi_*^3}\,\frac{X^3+9X^2-18X+162}{93312} .
\]
At the unit background and \(N=1\) this is \(-77/23328\). All intermediate harmonics in the trace, including the mean, are part of the calculation.

The ray is a direction of the canonical scalar oscillator at any positive reading. In the fixed linear curvature chart \(\xi=L_\chi\chi\), \(u=\xi'-2{\cal H}\xi\), \(p_{\mathrm{chart}}=d |k|^2u-Z_{\mathrm b}(u+{\cal H}\xi)\), where \({\cal H}=ah\) and \(Z_{\mathrm b}=3M^2Vh\). Choosing \(\pi_\chi=2{\cal H}\chi\) makes \(u=0\). The remaining coefficient \(-Z_{\mathrm b}{\cal H}L_\chi\) is nonzero, so \(\chi\) can be scaled to make \(p_{\mathrm{chart}}=\cos(Nx^1)\). [Scalar canonical curvature chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2149)

## Occupation cutoff and semiboundedness

At a finite spatial cutoff the expectation of a normal-ordered polynomial on a product of oscillator coherent states is the original commuting polynomial evaluated at the coherent parameters. This follows from \(a\lvert z\rangle=z\lvert z\rangle\) and its adjoint pairing. Displace just the standing sound mode in the canonical direction above and fix the other letters at their reference vacuum, including the auxiliary Gaussian for the homogeneous Schrödinger pairs. If the coherent parameter scales by \(r\), the quartic expectation is \(-c_4 r^4\), \(c_4>0\). The fixed nonzero real coupling contributes its square to this coefficient. Terms of degree at most three grow at most as \(O(1+|r|^3)\).

For the occupation cutoff, choose \(r\) so that the coherent mean occupation is \(K/2\). The Poisson distribution of its sole occupied oscillator gives an exponentially small probability beyond \(K\). The same statement holds for the tail after multiplying by any fixed power of \(1+n\). Indeed for small \(\theta>0\), the exponential moment \(\mathbb E e^{\theta n}=\exp[(K/2)(e^\theta-1)]\) beats \(e^{\theta K}\), and a fixed occupation polynomial is absorbed by taking a slightly smaller rate. Hence the normalized projection of the coherent state to occupations at most \(K\) changes the polynomial expectation by at most a polynomial in \(K\) times \(e^{-c'K}\). This also follows by applying the finite-mode degree-four polynomial to the graph norm \(D((1+n_{\rm tot})^2)\) of the discarded vector. The projected expectation is therefore \(-cK^2+O(K^{3/2})\) with \(c>0\) for a fixed reading, spatial cutoff and coupling. The finite occupation vectors alone certify the failure of semiboundedness.

There is also a positive quartic direction in a coupled cutoff that retains a tensor standing mode and the homogeneous trace-free shapes. The exactly commuting shapes \(S=\beta\operatorname{diag}(-2,1,1)+\varepsilon f(x^1)\operatorname{diag}(0,1,-1)\) with \(P=0\) obey the circulation condition. Their wave Hamiltonian starts at \((M^2a^2/4)e^{2\beta}\varepsilon^2\int(f')^2\), and the zero-wave Hamiltonian is independent of \(\beta\). Thus the quartic restriction is \((M^2a^2/2)\beta^2\varepsilon^2\int(f')^2+c_4^{\rm TT}\varepsilon^4\). The first term is strictly positive for a nonconstant wave and dominates along a fixed sufficiently large shear-to-wave ratio. Coherent displacements in the homogeneous and tensor letters give an unbounded positive expectation along this direction. [Exact standing tensor and shear trace](https://github.com/the-omega-institute/trureturing-experiments/blob/f5b97caa290361d418e7392e35ea338519d54409/experiments/quantum-geometry/marked-radiation-homogeneous-shear/README.md)

These are sign statements about the genuine classical quartic jet and its Wick polynomial. Essential self-adjointness and unitary dynamics for the coupled operator, as well as the treatment of higher classical orders, remain open.

## Replay

    python3 -B ch39-radiation-collinear-negative-quartic.py

The standard-library script validates the trace polynomial in twelve exact rational Fourier fixtures using the adjacent [pinned planar quartic solver](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/ch39-marked-radiation-quartic-jet.py). Its path can also be passed as the sole argument. On the unit slice it checks the quartic \(-77/23328\) per coordinate volume and computes projected coherent expectations with exact truncated occupation sums. The normalized quartic values at amplitudes \(8,12,16\) agree with that coefficient within \(10^{-18}\) relative.
