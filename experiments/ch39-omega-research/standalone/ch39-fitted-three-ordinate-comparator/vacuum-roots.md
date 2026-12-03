# Exact local gauge, Newton and vacuum matching on three ordinates

The pinned central-input model has an exact fit on actual zeta-zero ordinals \(1063,46302,22999\) with a single positive mass unit for \(X\) and a second unit shared by \(E,C\). In each of the two intervals below, one common positive cutoff, together with the same positive weights and the same masses in all coefficients, gives zero mean gauge residual in all three components, \(G_{\rm eff}=G_{\rm meas}\), and \(\Lambda G_{\rm eff}=10^{-122}\). The roots are unique within their respective brackets.

| \(x=Q^2/M_P^2\) | Approximate \(Q\) in GeV | \(\overline b-1\) |
| --- | ---: | ---: |
| \((6.418,6.420)\times10^{-62}\) | \(3.093\times10^{-12}\) | \((-3.407,-3.404)\times10^{-63}\) |
| \((1.065,1.066)\times10^{-8}\) | \(1.260\times10^{15}\) | \((3.0,4.1)\times10^{-10}\) |

The model averages action coefficients. It uses one-loop heavy gauge thresholds, coupled light running from the pinned central 1 TeV inputs, and the parity-even one-loop local heat action through first curvature order. The bare volume and absolute tree vacuum energy are zero. Each reference scale \(v_i\) and low coupling \(g_{{\rm low},i}\) is fixed by the pinned prescription at that ordinate and is independent of the fitted weights. The pinned central \(M_P=G_{\rm meas}^{-1/2}\) is \(1.22089\times10^{19}\,\mathrm{GeV}\). [Gauge and zeros][signed] · [Absolute gauge matching][gauge] · [Local gravity][heat] · [Bare coefficient][window]

## Exact gauge equations

Let \(I\) have gauge rows \(U(1),SU(2),SU(3)\) and heavy columns \(X,E,C\). Its rows are \((4/5,3/5,1/10),(0,0,3/2),(1/2,0,1)\). Denote by \(\lambda_{ijs}\) the three positive eigenvalues of the fixed 49-point cubic comparison in sector \(j\) at \(\gamma_i\). Put \(\ell_{ij}=\frac13\sum_s\log\lambda_{ijs}\). Write \(m_{ijs}=u_j\lambda_{ijs}\) and \(L_j=\log(u_j/(1000\,\mathrm{GeV}))\). The gauge residual in \(2\pi\alpha^{-1}\) units is \(H_i=O_i+4I k_i\), with \(k_{ij}=\log(v_i/(1000\,\mathrm{GeV}))-\ell_{ij}-L_j\). The baseline vector \(O_i\) includes the negative of the upward coupled light displacement and omits the Dirac logarithms. For
\[
 a_i=\log(v_i/(1000\,\mathrm{GeV}))\,{\bf1}+(4I)^{-1}O_i-\ell_i,\qquad d_i=a_{iC}-a_{iE},
\]
we have \(H_i=4I(a_i-L)\). Hence \(\overline H=0\) and \(u_E=u_C\) are equivalent to
\[
 \sum_i w_i d_i=0,\qquad L_X=\sum_i w_i a_{iX},\qquad L_E=L_C=\sum_i w_i a_{iE}.
\]
The phase angles are \(\gamma_i(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})\), where \(\theta_d=\arccos(1-d/1734)\). The replay isolates each of the three zeros anew and verifies its ordinal with the full-strip count on both sides of its box. It recomputes the cubic, proves nonzero product determinants and brackets the two larger positive eigenvalues by directed Schur inertia. The product gives the smallest positive eigenvalue. [Certified inputs][signed] · [Spectrum identities][gauge]

The bare inverse Newton coefficients are
\[
 b_i=\frac{4\pi}{3\sqrt5}\left(\frac{v_i}{M_Pg_{{\rm low},i}}\right)^2
             \left(\gamma_i^2+\frac{1823}{60}\right).
\]
Let \(D\) have rows \({\bf1}^{\mathsf T},d^{\mathsf T},b^{\mathsf T}\) in the given ordinate order. Its determinant lies in \((39.5727,39.5729)\). Set
\[
 w(t)=D^{-1}(1,0,1+t)^{\mathsf T}=w^0+t n,\qquad n=D^{-1}(0,0,1)^{\mathsf T}.
\]
Here \(t=\overline b-1\). The weights at \(t=0\) are approximately \((0.953499929,0.031010431,0.015489640)\). The two mass units there are about \(1.0065573\times10^{14}\) and \(3.034268\times10^{11}\,\mathrm{GeV}\). On \(|t|\le10^{-6}\), all three weights are positive, \(\|n\|_1<1/5\), and \(|s_j|<2\) for \(s_j=L'_j\). The slopes \(s_j\) are approximately \(0.03039157,-0.00696041,-0.00696041\). In particular \(\partial_t k_{ij}=-s_j\) and \(\overline H(t)=0\) identically with the resulting mass units. The split \(u_X/u_E\) is about \(331.73\). It satisfies the earlier necessary sector bound and lies outside the excluded positive charge-power-law class. [Sector split][sector] · [Charge laws][charge]

## Field masses and the Newton bracket

There are five massless real scalars, 12 massless Maxwell fields, and 45 massless Weyl components on each draw. The 288 massive locking scalars have squared masses in units of \(v_i^2\) given by \(2,4,5-\sqrt{13},5+\sqrt{13},6,10,12,48\), with respective multiplicities \(66,49,24,24,96,14,14,1\). Six more real scalars have \(m^2=v_i^2\). The heavy vector squared masses in units of \(v_i^2\) are \(g_h^2(4,2-\sqrt2,2+\sqrt2,1)\) with multiplicities \(12,12,12,75\), where \(g_h=2g_{{\rm low},i}\). The nine heavy Dirac masses carry multiplicities \(3,1,6\) in \(X,E,C\), for 30 Dirac components. Every massive mode has \(10^{-33}<z=m^2/M_P^2<2\times10^{-7}\) throughout the weight bracket. For each of the 27 Dirac eigenmasses both \(\log(m/(1\,\mathrm{TeV}))\) and \(\log(\sqrt{4\pi}v_i/m)\) exceed \(0.44\). The massless light spectrum is an input to both branches. [Field and sign census][heat] · [Heavy representations][gauge] · [Mass certificate](vacuum-roots.json)

Write \(E_j(y)=\int_1^\infty e^{-yr}r^{-j}\,dr\). The signed \((g,6\alpha)\) pairs are \((1,1),(2,-4),(3,-3),(-2,1),(-4,2)\) for real scalars, Maxwell fields, massive vectors, Weyl and Dirac components. Use
\[
 A_i=x\sum_k\alpha_k E_2(z_{ik}(t)/x),\quad
 B_i=x^2\sum_k g_k E_3(z_{ik}(t)/x),\quad
 J(t,x)=\frac{\sum_i w_i(t)A_i}{2\pi},\quad
 \overline B(t,x)=\sum_i w_i(t) B_i ,
\]
where the sums include multiplicities. Then \(K=1+t+J,\ G_{\rm eff}=1/(M_P^2K)\), and \(\Lambda G_{\rm eff}=-\overline B/(4\pi K^2)\).

For \(0<x\le5\times10^{-8}\), the total positive and negative Einstein weights \(404/6,-381/6\) give \(|J|<11x\), so \(t+J\) has strict opposite signs at \(t=\pm10^{-6}\). For a heavy mass, \(z'_{ik}=2s_jz_{ik}\). For \(y>0\), \(yE_j(y)\le1\) for \(j\ge1\) by bounding \(r^{-j}\) by one. Differentiating \(A_i,B_i\) with respect to a mass square \(z\) gives \(-\alpha E_1(z/x)\) and \(-xgE_2(z/x)\) for its summand. Including the changing weights and the Dirac contributions gives
\[
 |J_t|\le x\frac{(404/6)\|n\|_1+4(30/3)}{2\pi}<9x,\qquad
 |\overline B_t|\le x^2(433\|n\|_1+4(120))<567x^2.
\]
Thus Newton matching \(t+J=0\) has a unique differentiable solution \(t(x)\) in the weight bracket. Since \(\partial_x[xE_2(z/x)]=e^{-z/x}\), \(|J_x|\le(785/6)/(2\pi)<21\) and \(|t'(x)|<22\).


## Vacuum signs on the Newton solution

With \(\mathcal B(x)=\overline B(t(x),x)\), the exact target is \(\mathcal B(x)+4\pi\,10^{-122}=0\). The identity \(\partial_x[x^2E_3(z/x)]=xe^{-z/x}\) gives
\[
 \left|\frac{\mathcal B'(x)}x-\sum_i w_i(t(x))\sum_k g_k e^{-z_{ik}(t(x))/x}\right|
 < 567\cdot22\,x .
\]

For \(x\le10^{-61}\), each positive-mass exponential is at most \(x/z\le10^{-28}\) and \(E_j(y)\le e^{-y}\) for \(j\ge2\). The massless volume and Einstein sums are \(-61/2\) and \(1/3\), including the values of \(E_j(0)\). Thus the error on \(\mathcal B/x^2\) and on the derivative's exponential sum from massive fields is at most \(747\times10^{-28}\), and the corresponding error on \(\sum_iw_i A_i/x\) from \(1/3\) is at most \(687\times10^{-28}/6\). At \(x=6.418\times10^{-62}\) the target equation's left side is positive, and at \(x=6.420\times10^{-62}\) it is negative. Its derivative is negative throughout. The quoted bound on \(t\) follows from \(t=-J\).

On the finite cutoff bracket, the directed evaluation of \(E_3\) at monotone argument endpoints bounds \(\mathcal B(1.065\times10^{-8})\) near \(-2.73\times10^{-18}\) and \(\mathcal B(1.066\times10^{-8})\) near \(5.05\times10^{-18}\). The signs persist after adding \(4\pi\,10^{-122}\). Directed exponential enclosures and the chain rule give \(70<\mathcal B'(x)/x<76\) throughout. Both the target root \(x_c\) and zero-vacuum root \(x_0\) lie in this bracket, and the mean-value theorem gives \(1.5\times10^{-115}<x_0-x_c<1.7\times10^{-115}\). Either exact fit uses the root of the displayed equation and \(w(t(x))\) and the two mass units at that root. [Certificate](certificate.json)

## Evidence and scope

This is a conditional written proof with directed Arb verification. Q1 gains local mean gauge matching and still requires a microscopic derivation of the sector split, higher-order thresholds and Higgs observables. Q2 takes the three light chiral copies as input and still needs an interacting Weyl operator and dynamical family selection. Q3 still needs light Yukawa and neutrino observables and a proton-decay coefficient or exact selection rule. Q4 gains exact local Newton and vacuum coefficients at calibrated parameters. It still needs independent microscopic selection of the weights and cutoff, a derivation of absolute vacuum and curvature couplings, a curved saddle and an interacting Lorentzian spin-two limit. Complete solutions from a common microscopic action without fitting remain \(0/4\). [Original questions][questions]

Run the checker with Python 3.12, python-flint 0.9, NumPy and SymPy. It verifies the fixed public sources by SHA-256. Optional --source and --pins arguments select an offline copy of the reference scripts and their input hierarchy.

~~~sh
set -o pipefail
OPENBLAS_NUM_THREADS=1 python3 -B vacuum_roots.py | diff -u vacuum-roots.json -
~~~

[signed]: https://github.com/the-omega-institute/trureturing-experiments/tree/de55a9686a50625afd4bd8f6bf9575b09f3d7bc6/experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates
[gauge]: https://github.com/the-omega-institute/trureturing-experiments/tree/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses
[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge/README.md
[sector]: https://github.com/the-omega-institute/trureturing-experiments/blob/c143d3345c1f615eff018b6398915f6733e8ca3d/experiments/ch39-omega-research/standalone/ch39-sector-normalization-gauge-gravity/README.md
[charge]: https://github.com/the-omega-institute/trureturing-experiments/blob/b6a4476bd38c13e31c85078527a3c474ee2ff9cd/experiments/ch39-omega-research/standalone/ch39-sector-normalization-gauge-gravity/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
