# Higgs mass sensitivity at the positive-mass gauge root

At the certified nineteen-site Behrend-shell root \((a,b)\simeq(2.45184315645915346,-0.25942912575946915)\), two allowed effective actions have identical nine bridge masses and one-loop gauge matching at zero Higgs background. At \(\mu=v\), they differ in the coefficient of \(H^\dagger H\) by \([-3.923916,-3.923913]\times10^{27}\,\mathrm{GeV}^2\) and in the coefficient of \((H^\dagger H)^2\) by \([-1.74962,-1.74961]\times10^{-5}\). This is a written proof in the specified effective theory, with outward Arb bounds for the numerical witness. [Gauge root][anchor] · [Replay](replay.py) · [Certificate](certificate.json)

## Fixed input and symmetry

Use the \(H[\mathrm{end},\mathrm{start}]\) orientation, the \(R=\omega\) character, and the independent 49-point monic cubic \(p\) of the gauge calculation. The three positive eigenvalues of \(p(A_q(a,b))-p(A_q(-a,-b))\), times the fixed common unit, are the three Dirac masses for each of \(X=(\bar 3,1)_{-2/3}\), \(E=(1,1)_1\), and \(C=(3,2)_{1/6}\). The benchmark uses \(v\simeq7.60578745021003\times10^{14}\,\mathrm{GeV}\) as the locking scale. The root is on the \(u=1\) limiting torus. The published gauge proof separately gives positive density of actual positive zero heights satisfying fixed tolerances. Its discussion of the earlier root near \(a=0.3829\) records a different branch with a failed mass window. [Shell, mass window and actual-height bounds][anchor]

Let \(M_q\) be the covariant bridge mass map with that spectrum. Put \(x=H^\dagger H\) on the homogeneous weak-doublet branch and replace each bridge mass term by the same term with

$$M_{q,c}(H)=(1+c x/v^2)M_q,\qquad c\in\mathbb R.$$

In the high-side locking model one can use the source fundamental \(h\) and \(h^\dagger h\), which reduces to \(x\) on this branch. The multiplier is a real gauge singlet and a scalar on the shell spaces. If \(M_q\) transforms as \(U_L M_q U_R^\dagger\), the deformed map has the same transformation law. It also retains the reflection covariance of \(M_q\), because the norm is real and invariant under the unitary or antiunitary transformations of the branch. The added local interaction in four-dimensional spacetime has operator dimension five and coefficient proportional to \(cM_q/v^2\). This constructs two completions allowed by the stated symmetries. An additional microscopic symmetry or dynamical condition could fix the coefficient. [High-side Higgs representation and locking branch][locking]

## Equality of gauge matching

At \(H=0\), \(M_{q,c}=M_q\) in any external gauge background. The gauge-covariant fermionic quadratic operator is therefore identical as a functional of that background, so its one-loop determinant and its \(F_{\mu\nu}F^{\mu\nu}\) coefficients agree. With vanishing background bridge fields the factor also leaves the bosonic quadratic operator unchanged. A diagram from the added vertex with no external Higgs legs requires an internal Higgs contraction as well as a bridge loop. This is a loop-order statement about matching and the masses entering it. Heavy pole masses beyond those inputs can involve additional corrections.

In the anchor convention \(Y_i=2\pi\alpha_i^{-1}\) and \(i=(\mathrm{GUT}\ U(1),SU(2),SU(3))\), the nine explicit bridge terms are \(\frac43\sum_{r,j} I_{ir}\log(v/m_{rj})\). The Dynkin indices \(I_{ir}\) and every \(m_{rj}\) agree between the two actions. The replay also evaluates this vector at both values of \(c\). The high-side gauge kinetic terms, including the benchmark for the absolute common component, are held fixed. [Gauge matching convention][anchor]

## Higgs threshold

Write \(z_j=m_j^2/v^2\), \(R=\mu/v\), and \(d_j=3,1,6\) within \(X,E,C\), respectively. In the canonical Dirac normalization the squared mass in the homogeneous Higgs background is \(v^2 z_j(1+c x/v^2)^2\). The one-loop \(\overline{\mathrm{MS}}\) Dirac contribution is

$$
V_{F,c}(x)=-\frac{1}{16\pi^2}
\sum_j d_j\,[v^2 z_j(1+c x/v^2)^2]^2
\left[\log\left(\frac{z_j(1+c x/v^2)^2}{R^2}\right)-\frac32\right].
$$

The prefactor counts four Dirac degrees of freedom per representation component with the fermion sign. Set \(y=x/v^2\) and \(L_j=\log(z_j/R^2)\). The product \((1+cy)^4[L_j-3/2+2\log(1+cy)]\) has linear coefficient \(4c(L_j-1)\) and quadratic coefficient \(2c^2(3L_j-1)\). Hence the differences from \(c=0\) in the one-loop hard potential are

$$
\begin{aligned}
\Delta m_H^2(R)&=-\frac{c v^2}{4\pi^2}\sum_j d_j z_j^2\,[L_j-1],\\
\Delta\lambda(R)&=-\frac{c^2}{8\pi^2}\sum_j d_j z_j^2\,[3L_j-1],\\
\left.\partial_{\log\mu}\Delta m_H^2\right|_{m_j,v,c}
&=\frac{c v^2}{2\pi^2}\sum_j d_j z_j^2.
\end{aligned}
$$

For \(c=1/1000\) and \(R=1\), the slope is in \([8.470557,8.470562]\times10^{27}\,\mathrm{GeV}^2\). The benchmark \(c=1/1000\) witnesses dependence on the operator coefficient without using a Higgs observable to choose it. The numerical check compares the closed formulas with the coefficients of the truncated Arb series of the determinant. All endpoints in the certificate are integers multiplied by the scale in the corresponding key.

The gauge kinetic counterterm shifts \(Y_i\). The anchor uses a fixed gauge prescription with zero additional common shift of \(Y_i\). The Higgs potential has independent local counterterms \(\delta m_H^2 x\) and \(\delta\lambda x^2\). For matching written \(m_{\rm low}^2=m_{\rm high}^2+\Delta m_H^2\), the explicit threshold logarithm accounts for the corresponding difference of low- and high-side beta functions at this order. The quartic obeys the same matching relation. The UV action or renormalization conditions must supply the finite Higgs coefficients. Comparing the two actions at the same scale and with equal renormalized local Higgs coefficients gives the displayed difference. Choosing different finite Higgs coefficients can instead cancel it. The mass figure refers to the quadratic coefficient about \(H=0\). A Higgs pole prediction requires the broken stationary point, normalization and on-shell self-energy in a matched theory. [Reference bosonic Higgs matching][locking]

## Scope within the four questions

- **Q1.** Zero-background one-loop gauge closure and the nine bridge masses leave the Higgs mass parameter and quartic undetermined, even for the same shell cubic and root. A common action still has to select the background and dimensions, fix the background-dependent interactions and finite Higgs coefficients, provide higher-order gauge and gravitational matching, and predict electroweak breaking, the pole mass and \(v_{\rm EW}/M_P\). [Gauge root][anchor]
- **Q2.** The Dirac bridge comparison supplies no interacting four-dimensional Weyl measure, mirror removal or unique selection of three light generations.
- **Q3.** The deformation concerns the heavy bridge masses. The light Yukawa and neutrino data and baryon-violating coefficient or exact selection rule still need a microscopic derivation. [Separate shell flavor calculation][flavor]
- **Q4.** The Lorentzian helicity-two limit, Newton normalization and non-circular positive vacuum term remain open. [Separate fixed-window gravity calculation][gravity] · [Original four questions][questions]

## Replay

Use Python 3.12 and python-flint 0.9.0. The program downloads the immutable gauge certificate and checks its SHA-256 digest. Pass `--anchor-certificate PATH` to use a local copy of those bytes. The upstream gauge replay independently reconstructs the root and all nine input mass intervals. [Upstream replay][anchor]

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

[anchor]: https://github.com/the-omega-institute/trureturing-experiments/blob/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses/README.md
[locking]: https://github.com/the-omega-institute/trureturing-experiments/blob/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-locking-higgs-quartic-matching/README.md
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/44565c709255232978daa86b7b553019b312918c/experiments/ch39-omega-research/standalone/ch39-cubic-shell-higgs-yukawa/README.md
[gravity]: https://github.com/the-omega-institute/trureturing-experiments/blob/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
