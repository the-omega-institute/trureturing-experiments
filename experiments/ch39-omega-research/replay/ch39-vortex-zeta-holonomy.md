# A prime-power readout in the charge-three vortex condensate

On the marked unit square product $M=T^2_{x,y}\times T^2_{X,Y}$, take the published critical Abelian Higgs action with $c_1(B)=e_{12}+3e_{34}$, $L=B^3$, $a=3A_B$, and $D_a=d-ia$. Keep the metric, couplings and flux fixed along each translation orbit. Write $d=3$ for the first Chern degree of $L$, $C=e^2\tau-24\pi>0$, $n=\sum_j|s_j|^2$, and
$$
Q_C(\theta)=\int_M e^{-2\pi i d x}\, n_{\theta,C}\,dV.
$$
Here $\theta$ is the unit-charge relative flat angle in radians. For the magnetic transport specified below, $Q_C(\theta)=e^{3i\theta}Q_C(0)$ exactly. At the standard zero base holonomy, $Q_C(0)/(C/e^2)\to e^{-3\pi/2}$ for every basepoint-free holomorphic reference tuple on $L$. This gives a nonzero gauge-invariant readout for sufficiently small positive $C$. The fixed-volume shape minimum of the source action lies at area ratio $1:3$. The calculation here uses its square-metric vortex branch. [Charge-three vortices and their square and shape branches at 90853d2][vortex]

The fixed-amplitude predecessor establishes its five-condensate bound with pointwise current constraints and derives the contraction of the flux class with a translation as the change in flat holonomy. That gives the relevant bundle convention for the vortex transport. The intervening five-step audit concerns determinant-line curvature of a finite Weyl lattice system and uses per-link angles. Its own holonomy units are recorded independently of the continuum $B$ used here. [Fixed-amplitude predecessor at 1eb0660][constant] · [Weyl predecessor at 7854d20][weyl]

## Transport of both fields and affine holonomy

Use unit-period coordinates oriented by $dx\wedge dy$ and $dX\wedge dY$. On the cover in Landau gauge set $a_0=2\pi d x\,dy+18\pi X\,dY$, with the first-factor deck rules $s(x+1,y)=e^{2\pi i d y}s(x,y)$, $s(x,y+1)=s(x,y)$. The corresponding $B$ rules have first degree one. We use trivial based background Wilson loops at $x=y=0$ on the first factor. A fixed flat term on the second factor can also be included. In these units $d^c=i(\bar\partial-\partial)$ gives $d^cu=-u_y\,dx+u_x\,dy-u_Y\,dX+u_X\,dY$.

Start with any reference tuple $s^0$ holomorphic for $a_0$ and with $h=\sum_j|s_j^0|^2>0$. The source constructs such tuples using the product of degree-three and degree-nine maps to $\mathbb{CP}^1$ and multiplication of two linear homogeneous polynomials. Its reference line can be placed at the specified first-factor holonomy by a translation and unitary identification. Set $s_C=e^{u_C}s^0$, $a_C=a_0-d^cu_C$, with the source equation
$$
-\Delta u_C+e^2h e^{2u_C}=C,\qquad \Delta=\partial_x^2+\partial_y^2+\partial_X^2+\partial_Y^2 .
$$
The source's square completion gives a joint gauge and Higgs minimum from these equations. In particular the holomorphic equations and $\Lambda F=e^2(\tau-n)$ hold simultaneously. [Published existence construction and action][vortex]

For $t_\delta(x,y,X,Y)=(x+\delta,y,X,Y)$, choose the lift which sends cover components to their values at $x+\delta$. This preserves the first-factor deck rules since their multipliers are independent of $x$. With $\delta=\theta/(2\pi)$, use
$$
s_{\theta,C}=t_\delta^*s_C,\qquad
a_{\theta,C}=a_0+3\theta\,dy-d^c(t_\delta^*u_C)=t_\delta^*a_C.
$$
The lift and the translated potentials intertwine $D_{a_C}$ with $D_{a_{\theta,C}}$, commute with the complex structure and preserve the volume and metric. They carry the complete solution, its curvature, and its energy. The constant part of $(a_{\theta,C}-a_C)/3$, the global affine difference in unit-charge notation, is $\theta\,dy$. Indeed $d^c$ of a periodic function is coexact on this product and has zero harmonic projection. This gives the flat character $e^{i\theta}$ around the positive $y$ cycle. Lengths are in units of the side of the square. The shift is in spatial turns, while the affine Wilson angle is in radians.

For the full connection, on a fixed loop $y\mapsto(x,y,X,Y)$ the Wilson ratio also includes
$$
\exp\!\left(-\frac{i}{3}\partial_x\int_0^1 [u_C(x+\delta,y,X,Y)-u_C(x,y,X,Y)]\,dy\right).
$$
The first-factor transition along this loop is the identity in the chosen gauge and parallel transport has sign $+$ in $\exp(i\int A_B)$. The multiplier above generally changes with the loop. In fact $-(2\pi d)^2\widehat{u_C}(d,0,0,0)=e^2Q_C(0)$. If $Q_C(0)\ne0$ and $e^{3i\theta}\ne1$, the exponent of this extra multiplier has a nonzero $x$-mode after second-factor averaging. It is continuous and has zero spatial mean, so the multiplier cannot be identically one. The full family implements a flat change at the reference level together with a translated coexact correction. Holding the original coexact part and the original sections fixed would omit terms of the translated solution.

At $\theta+2\pi$ the lift closes by the globally defined unit-charge gauge $e^{2\pi iy}$ and sends the sections to $e^{6\pi iy}s_{\theta,C}$. A shift by $2\pi/3$ already repeats the induced flat character on $L$. After removal of the large $L$-gauge it acts on the reference holomorphic sections by the cyclic shift of the three first-factor Landau residues. The full intensity is translated by $1/3$ and can change. The unit-charge flat character still changes by $e^{2\pi i/3}$, while $Q_C$ is periodic over this shorter interval. Thus the normalized readout has winding three over the unit-charge parameter circle. A change of variables in the Fourier integral gives the positive sign in $Q_C(\theta)=e^{2\pi i d\delta}Q_C(0)$. Reversing the flat angle or using the opposite Fourier convention reverses the relative phase.

## The Bradlow limit and the mode $d$

Average with respect to unit volume and write $\epsilon=C/e^2=\langle n\rangle$, the latter equality coming from integration of the scalar equation. Eliminate the constant part of $u_C$ by setting $u_C=w+\frac12\log(\epsilon/\langle h e^{2w}\rangle)$, where $\langle w\rangle=0$. Solve
$$
-\Delta w+C\bigl(h e^{2w}/\langle h e^{2w}\rangle-1\bigr)=0.
$$
Between real mean-zero Hölder spaces $C^{2,\alpha}$ and $C^{0,\alpha}$, the derivative in $w$ at $(0,0)$ is the isomorphism $-\Delta$. The denominator is positive there. The elliptic implicit function theorem gives $w=O(C)$ in $C^{2,\alpha}$ and $\epsilon^{-1}n=h/\langle h\rangle+O(C)$ in that norm. For $C>0$ the resulting solution agrees with the source branch by uniqueness. Smoothness follows by elliptic regularity. One may choose a common sufficiently small interval in $C$ for all normalized tuples on the fixed background. Normalize $\langle h\rangle=1$, which leaves the solution fields unchanged under positive rescaling of the tuple and compensating rescaling of $e^{u_C}$. These tuples lie on the unit sphere of a finite-dimensional section space. The reduction is smooth there including tuples with common zeros because it only divides by an integral. The parameter-dependent implicit function theorem and compactness give a shared neighborhood of $C=0$ and bounded $C$-derivatives on a smaller neighborhood. The orbit transport makes the estimates uniform in $\theta$. At the threshold the unnormalized condensate and its Fourier coefficient vanish.

To evaluate the limit, expand each holomorphic component in $y$. In a local unitary frame on the second factor its expansion is
$$
s_j^0(x,y,X,Y)=\sum_{m\in\mathbb Z} c_{j,m}(X,Y)
  e^{-\pi d(x-m/d)^2}\, e^{2\pi i m y},\qquad c_{j,m+d}=c_{j,m}.
$$
The equation $(D_x+iD_y)s_j^0=0$ gives $f_m'=2\pi(m-dx)f_m$ for the $m$-th coefficient function of $x$. The $x$ deck rule then gives the displayed periodicity of $c_{j,m}$. At $\delta=1/d$, removing $e^{2\pi i y}$ from the translated $L$-components replaces $c_{j,m}$ by $c_{j,m+1}$. Integration in $y$ eliminates cross terms. For each residue $r$ write $m=r+d\ell$ and unfold the $x$ integral with $t=x-m/d$. For the mode $d$, the phase $e^{-2\pi i d(m/d)}=1$ for every $m$. The shifted integration intervals now tile $\mathbb R$ for that residue, irrespective of $r$. The zero and $d$-th modes have the same coefficient weight
$\sum_{j,r}\int_{T^2_{X,Y}} |c_{j,r}|^2$, which is positive. Dividing out that weight gives
$$
\frac{\widehat h(d,0,0,0)}{\langle h\rangle}
 =\frac{\int_{\mathbb R}e^{-2\pi d t^2}e^{-2\pi i d t}\,dt}
        {\int_{\mathbb R}e^{-2\pi d t^2}\,dt}
 =e^{-\pi d/2}.
$$
This proves $Q_C(0)=\epsilon(e^{-3\pi/2}+O(C))$, or slope $e^{-3\pi/2}/e^2$ per unit $C$. The nonlinear coefficient at finite $C$ can depend on the tuple. The source equation also gives the nonconstant contracted-curvature mode $-e^2Q_C(\theta)$, with identical relative phase. A spatial change of origin rotates $Q_C(0)$ by the corresponding Fourier phase. The positive real limiting coefficient uses the specified marking and Landau background.

## Actual ordinates and the fixed-frequency limit

Feed the actual positive zeta ordinates into the external parameter by $\theta_\gamma=\gamma\log 19$ modulo $2\pi$. Then $Q_C(\theta_\gamma)/Q_C(0)=19^{3i\gamma}$ in the nonvanishing region. For the entire prefix through $T=2048$, FLINT counts 1,561 zeros with multiplicity and encloses the last included and first excluded ordinates on opposite sides of 2048. The summed ratio has real part $-23.9835735663029218430\ldots$ and imaginary part $40.7714533524878587366\ldots$. Reversing the orientation conjugates this sum. The paired sum is real with value $-47.9671471326058436860\ldots$. The positive-orientation mean is about $-0.015364236749714+0.026118804197622i$. These describe an equal-weight sample of solutions at specified holonomies. The raw summed coefficient is exactly $Q_C(0)$ times the summed ratio. Its slope per unit mean condensate has the additional factor $e^{-3\pi/2}$. [Certified replay and outward balls][script] · [Finite fixture][fixture] · [Pinned FLINT zero routine contract][flint]

For the large-$T$ inference, the pinned $\texttt{riemannHypothesis : RiemannHypothesis}$ and explicit $\texttt{riemannZeta\_eq\_zero\_re}$ terminals supply $\Re\rho=1/2$ for the nontrivial zeros. Use Landau's fixed-$b$ formula $\sum_{0<\gamma\le T}b^\rho=-T\Lambda(b)/(2\pi)+O_b(\log T)$, as stated in Ford–Zaharescu (1.1). With $b=19^3$, dividing by $\sqrt b$ gives
$$
S(T)=\sum_{0<\gamma\le T}19^{3i\gamma}
=-\frac{\log19}{2\pi\,19^{3/2}}\,T+O_{19}(\log T).
$$
The usual convention counts with analytic multiplicity and includes the upper endpoint. Conjugation preserves the leading real term and pairing both orientations doubles it. The finite certificate above uses the indexed FLINT zeros and exact zero count separately from the RH and Landau citations. [RH terminal][rh] · [Explicit proposition][rh-statement] · [Frozen library record][frozen] · [Ford–Zaharescu (1.1)][landau] · [Pinned earlier fixed-frequency analysis][earlier]

For fixed $C$ the raw vortex coefficient sum therefore has leading term $-Q_C(0)\log(19)T/(2\pi\,19^{3/2})$ in the fixed $x$ coordinate. By Riemann–von Mangoldt, $N(T)\sim T\log T/(2\pi)$, so the mean ratio tends to zero with leading bias $-\log19/(19^{3/2}\log T)$. Its imaginary part is $O_{19}(1/T)$. The mean of the phases and the mean of the Fourier coefficients differ by $Q_C(0)$. A uniform probability measure on the full holonomy circle gives exactly zero for this mode. The Landau asymptotic concerns fixed frequency and increasing height. Its linear term alone at the finite cutoff is about $-11.588367$, with the finite result supplied independently by ball arithmetic. Replacing $Q_C(0)/\epsilon$ by the threshold slope gives normalized mean error $O(C)$ uniformly in sample size. In a raw normalized sum it gives the bound $O(C)|S(T)|$, at most $O(C)N(T)$ without cancellation and $O_{19}(CT)$ using the sourced estimate. The exact factorization is valid at every sample size.

The translation orbit exists for all real flat angle inputs with the same minimal action at fixed model parameters. The rule $\theta_\gamma=\gamma\log19$ samples this orbit and supplies the prime and the ordinates from outside the action. Dynamical selection of either input, and any identification of this continuum action with the five-step Weyl microscopic action or with a finite lattice readout, remain outside the result.

## Replay

Run the script with Python, python-flint 0.9.0 and FLINT 3.6.0. Its only output is the JSON fixture. The zero-ball fingerprint uses the indexed 40-digit Arb strings with tab separators and line feeds. The Landau-section check sums finite Gaussian integrals by complex erf and adds rigorous Gaussian tail balls. It checks all three residues at five shifts, including reversed orientation and the two holonomy periods. This checks the sign and normalization of the limiting formula. The elliptic reduction and the exact nonlinear phase follow from the written derivation. [Replay source][script] · [python-flint source pin][pyflint]

```sh
python3 -B ch39-vortex-zeta-holonomy.py
```

[vortex]: https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md
[constant]: https://github.com/the-omega-institute/trureturing-experiments/blob/1eb066040ce67cb02c7472e186880c8dcae9bb30/experiments/ch39-omega-research/replay/ch39-five-current-free-condensates.md
[weyl]: https://github.com/the-omega-institute/trureturing-experiments/blob/7854d20df0e4e1c382dc7c28fecf857b9d9fea50/experiments/ch39-omega-research/replay/ch39-five-step-weyl-phase.md
[script]: ch39-vortex-zeta-holonomy.py
[fixture]: ch39-vortex-zeta-holonomy.json
[rh]: https://github.com/the-omega-institute/riemann-hypothesis/blob/b14f2bd19e5e12a4ba6b1d207e3c5fbb06e49ed6/src/Main.lean#L4-L6
[rh-statement]: https://github.com/the-omega-institute/riemann-hypothesis/blob/b14f2bd19e5e12a4ba6b1d207e3c5fbb06e49ed6/src/Statements.lean#L3-L4
[frozen]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[landau]: https://arxiv.org/pdf/math/0405459v2#page=1
[earlier]: https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-landau-ordinate-density-correction.md
[flint]: https://github.com/flintlib/flint/blob/8d5454b96761fafe4d5a9da76a369a602f500f49/doc/source/acb_dirichlet.rst#L725-L740
[pyflint]: https://github.com/flintlib/python-flint/tree/572c8a213a88c0f92feb1bdb938ce4622f4517fa
