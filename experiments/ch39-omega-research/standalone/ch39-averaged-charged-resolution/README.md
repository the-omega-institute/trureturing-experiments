# Mean charged-threshold response and the induced vacuum sign

In the matched cubic $SU(5)\times SU(10)$ locking model, fix one spectrum and use a common physical proper-time regulator for the parity-even one-loop coefficients. Allow the regulator to be any probability mixture of hard cutoffs $Q>0$. At positive effective Newton coefficient and zero bare volume and absolute tree vacuum energy, a nonnegative local cosmological coefficient requires
$$
\mathbb E e^{-m_c^2/Q^2}<0.351580282405265<0.36<e^{-1},
\qquad
\mathbb E E_1(m_c^2/Q^2)<0.203440632067123<E_1(1).
$$
Here $m_c$ is the largest mass of any multiplet carrying Standard Model charge. The rightmost values are the respective responses of the fixed cutoff $Q=m_c$. The evidence is a conditional written proof with directed Arb bounds. The proof applies separately at each actual Riemann zero and to all clock distortions that preserve the locked scalar Hessian, the signed field census, the charge embedding and the common kernel. [Fixed hard-cutoff study][hard] · [Spectrum and conventions][gravity]

## Spectrum lower bound

Write $x=Q^2/m_c^2$ and $E_j(s)=\int_1^\infty e^{-st}t^{-j}\,dt$. The fixed matrix scalar Hessian has positive squared masses in units of $v^2$ of $2$ (66 real directions), $4$ (49), $5\pm\sqrt{13}$ (24 each), $6$ (96), $10$ (14), $12$ (14) and $48$ (1). Its null space has dimension 112, of which 111 are Goldstones in massive vector blocks. One real singlet remains. The matched Higgs adds four light real directions and six real directions of squared mass $v^2$. Thus there are 299 physical scalar degrees of freedom with total squared mass $1506v^2$. The $12v^2$ block has nonzero hypercharge index, so $m_c^2\ge 12v^2$. The scalar replay computes the index in the exact Hessian weight decomposition. [Pinned scalar Hessian][scalar]

In units of $1/6$, the unbroken hypercharge on the fundamental of $SU(5)$ has eigenvalues $(-2,-2,-2,3,3)$. The exterior-square lift on the $SU(10)$ fundamental has weights $-4,1,6$ with multiplicities $3,6,1$. In each factor the real off-diagonal generators joining different weights are counted as two per unordered pair. This gives $2(3\cdot2)=12$ and $2(3\cdot6+3\cdot1+6\cdot1)=54$, respectively. Unbroken generators commute with hypercharge, and the mass matrix commutes with the unbroken action, so coupling the factors preserves the dimension of the massive hypercharged subspace. The mass-square spectrum in units of $v^2$ is $3g_5^2+g_{10}^2$ on 12 axial generators, $g_{10}^2$ on the pure-target complement of dimension 75, and the two eigenvalues of
$$
\begin{pmatrix}3g_5^2 &-g_5g_{10}\\-g_5g_{10}&g_{10}^2\end{pmatrix}
$$
each on 12 generators. These follow from the full exterior-square metric factor 3 and the retained block factor 1 on the off-diagonal source directions. The mixed determinant is $2g_5^2g_{10}^2$. Both couplings are positive, so all 66 counted directions are massive and contribute at least 198 positive physical polarizations with masses at most $m_c$. In background Feynman gauge, the vector, Goldstone and ghost weights give $4+1-2=3$ for each broken generator and $4-2=2$ for each unbroken one. [Pinned vector metric][vector] · [Physical determinant][gravity]

Let $F(x)=\sum_i g_i E_3(m_i^2/(m_c^2x))$ include multiplicity and the determinant signs. The 12 massless vector fields contribute 12 because $E_3(0)=1/2$. The signed weights of the 45 Weyl and 30 Dirac components are $-2$ and $-4$ per component, so their combined contribution is at least $-105$ for any nonnegative masses. The retained vector kernels are bounded below at each $x$ by the kernel at mass $m_c$. The function $E_3$ is decreasing and strictly convex on $[0,\infty)$ by its integral. Jensen's inequality on the scalar masses and $m_c^2\ge12v^2$ therefore give
$$
F(x)>f(x)=299E_3(a/x)+198E_3(1/x)-93,\qquad a=\frac{1506}{299\cdot12}.
$$
The strict inequality follows already from the unequal scalar masses. This estimate uses no upper bounds on the omitted vector or fermion masses, and no matching values for the gauge and Yukawa couplings.

## Global supporting lines

Put $V(x)=x^2 f(x)$, $g(x)=e^{-1/x}$ and $J(x)=E_1(1/x)$. The function $f$ increases strictly from $-93$ to $311/2$ and has one positive zero $x_0$. The identity
$$
x^2E_3(c/x)=\int_{1/x}^\infty u^{-3}e^{-cu}\,du
$$
gives $V'(x)=x[299e^{-a/x}+198e^{-1/x}-186]$. Define
$$
B(x)=299e^{(1-a)/x}+198-186e^{1/x}.
$$
Then $V'/g'=x^3B$ and $V'/J'=x^2B$. Both responses have positive derivative. As a function of $s=1/x$, $B$ has strictly negative derivative because $299(1-a)=347/2<186$ and $0<1-a<1$. Thus $B$ increases with $x$. Also $V'(x_0)=x_0^2f'(x_0)>0$, hence $B(x_0)>0$.

For either response $r=g,J$, let $\lambda_r=V'(x_0)/r'(x_0)>0$. Wherever $B\le0$, the derivative ratio is nonpositive. On the region $B>0$, the ratio is strictly increasing since it equals a positive power of $x$ times $B(x)$. The derivative of $V-\lambda_r r$ is therefore negative below $x_0$ and positive above $x_0$. This proves the global bound
$$
V(x)\ge\lambda_r\,[r(x)-r(x_0)]\qquad(x>0),
$$
with equality exactly at $x_0$. The replay proves $0.956647422802450<x_0<0.956647422802453$, $190.29966715389<\lambda_g<190.29966715390$ and $198.92351415782<\lambda_J<198.92351415784$. In particular, $190<\lambda_g<191$, $g(x_0)<0.352$ and $g(x)>0$ give the rational certificate
$$
V(x)-190[g(x)-0.36]
\ \ge\ (\lambda_g-190)g(x)+190(0.36)-\lambda_g g(x_0)
\ >\ 1 .
$$
For the relaxed constraint $\mathbb E V\le0$, the sharp mean bound for either response is exactly $r(x_0)$, with the unique optimizing law $\delta_{x_0}$. This sharpness is for the lower bound $f$. The physical trace supplies the additional strict gap $F-f>0$. [Directed certificate](certificate.txt)

## Averaging, signs and offsets

The common regulator is the proper-time multiplier $W(t)=\Pr(Q^2\ge1/t)$ for physical proper time $t$. Averaging the hard-cutoff coefficients is equivalent to inserting $W$ in the proper-time integrals. At fixed masses and with finite $\mathbb E Q^4$, the signed volume integrand is absolutely integrable after averaging since each individual unsigned term is bounded by $Q^4/2$. The Einstein terms are bounded in absolute value by a finite multiple of $Q^2$. If $\mathbb E Q^4=\infty$, the vacuum moment has infinite positive part and finite negative part, by $f(x)\to311/2$ and boundedness of the trace on bounded $x$. Such a law supplies no finite local density. No positive lower cutoff bound is required. [Proper-time mixture prescription][mixtures]

With Euclidean Einstein convention $-R/(16\pi G_{\rm eff})$, the loop contribution to the volume density is $-m_c^4\mathbb E[x^2F(x)]/(32\pi^2)$. The cosmological coefficient is $8\pi G_{\rm eff}$ times the total local density, using the averaged action before taking this ratio. With $0<G_{\rm eff}<\infty$ and offset $\rho_{\rm off}=\rho_{\rm bare}+V_{\rm tree}$, a nonnegative coefficient requires
$$
m_c^4\,\mathbb E[x^2F(x)]\le32\pi^2\rho_{\rm off}.
$$
A bare Einstein contribution enters through $G_{\rm eff}$. It preserves this sign test whenever the net Einstein coefficient has the physical sign. The global lines and strict spectral gap imply
$$
\mathbb E r(x)<r(x_0)+\frac{32\pi^2\rho_{\rm off}}{\lambda_r m_c^4}.
$$
The zero-offset case yields the stated bounds. A negative volume offset tightens them. A positive offset must exceed $m_c^4\lambda_r[r(1)-r(x_0)]/(32\pi^2)$ if the mean is to reach $r(1)$. For a joint distribution over different spectra and cutoffs, the corresponding zero-offset necessity is $\mathbb E[m_c^4r]/\mathbb E[m_c^4]<r(x_0)$ when $0<\mathbb E[m_c^4]<\infty$ and the moments are finite. The volume condition constrains this mass-weighted expectation. An ordinary cutoff average at each fixed height has constant $m_c$.

The response $g$ is the derivative of the zero-momentum massive proper-time kernel $E_1(m_c^2/Q^2)$ under a common change of $\log Q^2$, at fixed mass. For a mixture, shift all component cutoffs by the same logarithmic amount and keep their weights fixed. Since $0<g<1$, differentiating under the probability integral gives $\mathbb E g$. A kernel with the conventional factor $1/2$ has half this slope and half the integrated value. The full gauge readout includes each block's signed group coefficient, the light subtraction and the microscopic matching prescription. [Finite gauge prescription][hard]

## Relation to the four questions

1. Gauge and Higgs. This bounds the common kernel response of the heaviest charged block. A test of the three full gauge matching equations requires the threshold indices, microscopic kinetic terms and a specified matching scheme. The light Higgs scale still requires a derivation.
2. Chiral families. The three-family census is an input. A chiral measure and a dynamical selection of three generations remain open.
3. Flavor and proton stability. The bound permits arbitrary fermion masses within the census. Light mass and mixing predictions and the baryon selection rule require additional dynamics.
4. Gravity and vacuum energy. This is a fixed-background one-loop obstruction to simultaneous benchmark charged response and a nonnegative local cosmological coefficient at zero volume offsets and positive Newton sign. Spin-two propagation, absolute volume and Einstein terms, regulator selection, and the scalar and metric saddle require a microscopic derivation. [Original questions][questions]

## Reproduce

Run with Python 3.12, python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0.

~~~sh
python3 -B replay.py
~~~

The replay fetches the two small fixed spectrum sources listed below and verifies their SHA-256 hashes before use. Optionally pass **--pins DIRECTORY** containing those two original filenames. It checks the exact counts and Hessian indices, then encloses the root, responses and slopes with Arb. The analytic monotonicity argument supplies coverage of the full positive half-line. [Replay](replay.py) · [Recorded output](certificate.txt)

[hard]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ebb6f8fe2e16a76e997f43403ac4cb47ae7f898/experiments/ch39-omega-research/standalone/ch39-common-heavy-regulator-window/README.md
[gravity]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ebb6f8fe2e16a76e997f43403ac4cb47ae7f898/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[mixtures]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ebb6f8fe2e16a76e997f43403ac4cb47ae7f898/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/cutoff-mixtures.md
[scalar]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ebb6f8fe2e16a76e997f43403ac4cb47ae7f898/experiments/ch39-omega-research/replay/ch39-locking-scalar-spectrum.py
[vector]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ebb6f8fe2e16a76e997f43403ac4cb47ae7f898/experiments/ch39-omega-research/replay/ch39-locking-vector-spectrum.py
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
