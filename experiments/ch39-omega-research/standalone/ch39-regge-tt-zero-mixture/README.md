# A finite-box TT pole from all actual positive zeta ordinates

Use the prescribed sinc window to draw one zeta ordinate for the full transverse traceless (TT) block, and normalize the finite-box Gaussian conditional on that ordinate. In the fixed cubic-bridge prescription the exact dimensionless pole residue is
$$
R=\frac{\sum_{n\ge1}W(\gamma_n)/b(\gamma_n)}{\sum_{n\ge1}W(\gamma_n)}.
$$
It is finite and strictly positive. The bare Regge coefficient $K=b(\gamma_n)$ has a finite mean and infinite variance under this law. The two-point function and the connected four-point function involve the first two moments of $1/b$ instead. [Bare Regge coefficient and cubic bridge][bare] · [Prescribed window][window]

## Finite-box and source conventions

Write $W(t)=\operatorname{sinc}^4((t-1024)/128)+\operatorname{sinc}^4((t+1024)/128)$, where $\operatorname{sinc}x=\sin(x)/x$ and the value at zero is 1. Use one periodic box, one lattice, and the same TT projection, mode measure and source units for every ordinate. Fix the flat and gauge zero modes. On the positive TT block the hypothesis is
$$
S_n(h)=\tfrac12 b_n h^{\mathsf T}Ah,\qquad b_n=b(\gamma_n)>0,\qquad C_0=A^{-1}.
$$
Here $A>0$ is the common finite-block Hessian at $b=1$. The source uses a branch-specific matching scale in identifying the scalar $b_n$. The calculation inserts that scalar into the common kernel. Including any branch-dependent lattice geometry, determinant-induced stiffness or vacuum term would require a corresponding calculation of the Hessian.

In the convention $-M_P^2 b_n\int\sqrt g R_{\rm scal}/(16\pi)$ for the Euclidean Einstein term, let $h=g-\bar g$ and use the orthonormal TT tensor pairing. The quadratic TT kinetic term is $M_P^2 b_n\int(\partial h_{\rm TT})^2/(64\pi)$. At small momentum $A(k)=M_P^2[k_E^2+O(a^2|k_E|^4)]/(32\pi)$ on the retained TT modes, with $a$ the fixed lattice spacing. The exact finite-box covariance is $R C_0$, so the small-momentum symbol has Euclidean residue $(32\pi/M_P^2)R P_{\rm TT}$. The pole refers to that symbol since the finite box has discrete momenta. In the pinned dimensionless squared-edge convention, the scalar pole coefficient is $20R$. At a Lorentzian null momentum the conserved-source numerator reduces to $|T^{11}-T^{22}|^2/2+2|T^{12}|^2$, times the positive pole coefficient. Its rank is two in the linearized Wick continuation. [Regge conserved-source calculation][conserved] · [Euclidean sign and $M_P^2=G_{\rm meas}^{-1}$][sign]

## Bare and inverse moments

The bare coefficient obeys
$$
b(t)=c_\infty(t^2+d)
 \left[\frac{E_{\rm cub}(1-1/[2(t^2+1/4)])}{E_{\rm cub}(1)}\right]^{520/7},
 \qquad d=30+\tfrac14+\tfrac{2}{15}.
$$
The exponent follows by squaring the source matching relation $v/g_{\rm low}\propto E_{\rm cub}^{260/7}$. Here $c_\infty>0$ is fixed by the pinned central gauge inputs and $M_P=1.22089\times10^{19}$ GeV. The source's exact polynomial checks make the response positive and strictly increasing on the relevant interval. In particular $b(t)\sim c_\infty t^2$ and $b_n\ge b_1>0$. [Source normalization and monotonicity][bare]

For $t>1024$, put $x=(t-1024)/128$. The other sine argument is $x+16$. The sum-of-squares inequality and the addition formula give
$$
\sin^4x+\sin^4(x+16)
 \ge \tfrac12(\sin^2x+\sin^2(x+16))^2
 \ge \tfrac12(1-|\cos16|)^2>0.
$$
The strict inequality uses $5<16/\pi<6$. Replacing the two denominators by the larger one gives $W(t)\gg t^{-4}$, and $|\sin|\le1$ gives $W(t)\ll t^{-4}$. The zero-count asymptotic gives $\asymp U\log U$ zeros in each large dyadic interval $(U,2U]$, counting multiplicity. The contribution of that interval to the sum of $W b^p$ is $\asymp U^{2p-3}\log U$. Thus $\mathbb E b^p<\infty$ exactly for real $p<3/2$. The bare variance diverges and all inverse moments are finite. This argument counts real ordinates of actual zeros anywhere in the strip. [Explicit zero count, Corollary 1.2][count]

## Averaging and connected response

Write $p_n=W(\gamma_n)/\sum_m W(\gamma_m)$, $r=1/b$, and $s=J^{\mathsf T}C_0J$. Completing the square with $+J^{\mathsf T}h$ in the exponent and dividing out each $Z_n(0)$ gives
$$
Z(J)=\mathbb E e^{rs/2},\qquad
\log Z(J)=\tfrac12 R s+\tfrac18\operatorname{Var}(r)s^2+O(s^3).
$$
Here $R=\mathbb E r$ and $r$ is bounded, giving analyticity near zero. The Hessian of the averaged bare action $\mathbb E S_n$ is $mA$, with $m=\mathbb E b$. Its Gaussian has covariance $C_0/m$. The source logarithm has Hessian $R C_0$ and its Legendre transform has Hessian $A/R$. The exact Jensen discrepancy is
$$
\Delta=R-\frac{1}{m}=\frac{1}{m^2}\mathbb E\frac{(b-m)^2}{b}>0.
$$
The weighted square is integrable because its expectation expands into terms in $\mathbb E b$ and $\mathbb E(1/b)$. Strictness follows from the distinct positive-weight bare coefficients.

The connected four-point tensor is exactly
$$
\langle h_i h_j h_k h_l\rangle_c
=\operatorname{Var}(r)
  (C_{0,ij}C_{0,kl}+C_{0,ik}C_{0,jl}+C_{0,il}C_{0,jk}).
$$
For a real mode with common Hessian eigenvalue $A_k>0$, put $X=\sqrt{A_k}h_k$. Then $\mathbb E X^2=R$, $\kappa_4(X)=3\operatorname{Var}(r)$, and the excess kurtosis is $3\operatorname{Var}(r)/R^2$. For two orthonormal whitened modes, the covariance of their squares is $\operatorname{Var}(r)$. The common label produces pairwise momentum constraints in this tensor. A local interaction for that label would need its own dynamical derivation.

A related field-space average is $-\log \mathbb E[e^{-bq}]$ with $q=h^{\mathsf T}Ah/2$. Its field Hessian at zero is $mA$. Its correction to $mq$, divided by $q^2$, tends to $-\infty$. Indeed $(e^{-bq}-1+bq)/q^2=b^2\int_0^1(1-v)e^{-bqv}\,dv$ increases to $b^2/2$ as $q\downarrow0$, while the correction from taking the logarithm has a finite limit on that scale. Integrating this field-space average of exponentials and then normalizing tilts the label weights by $b_n^{-d_{\rm TT}/2}$, where $d_{\rm TT}$ is the retained real dimension. Conversely the density of the separately normalized Gaussian mixture is proportional to $\mathbb E[b^{d_{\rm TT}/2}e^{-bq}]$. Its value at $h=0$ diverges for $d_{\rm TT}\ge3$ by the moment criterion.

The even connected derivatives of $\log Z$ are invariant under $J\mapsto-J$. Integrating out $h$ contributes $-\log Z$ to the Euclidean source effective action. With $J=(T_{\rm TT}+S_{\rm TT})/2$, the quadratic cross term there is $-R T_{\rm TT}^{\mathsf T} C_0 S_{\rm TT}/4$. An imaginary source gives a negative quadratic and positive quartic term in the characteristic logarithm. Under the free mostly-plus Lorentzian convention the time-ordered TT pole has scalar factor $-i(32\pi/M_P^2)R/(k_L^2-i0)$ and positive spectral coefficient $(32\pi/M_P^2)R$. The local cosmological term has the independent sign convention in the heat-kernel source. [Volume and Einstein signs][sign]

## First 8,049 and all-ordinate bounds

The replay isolates 8,050 distinct critical-line boxes, checks $N(8192)=8049$, and matches the included ordinates against the pinned dyadic table. For $T=8192$, let $C_T=128^4[1+(1-1024/T)^{-4}]$, so $W(t)\le C_Tt^{-4}$ above $T$. For $p>1$ a bound on $\sum_{\gamma>T}\gamma^{-p}$ is
$$
L_p(T)=
\frac{T^{1-p}}{2\pi(p-1)}
\left[\log\frac{T}{2\pi}+\frac1{p-1}\right]
+T^{-p}\left[2\left(\tfrac25\log T+10\right)+\tfrac{2}{5p}\right].
$$
Stieltjes integration by parts gives the main integral and the error using $|N(t)-t\log(t/(2\pi e))/(2\pi)|\le\tfrac25\log t+10$. If $D_{\rm tail}$ is the omitted positive window mass, the unnormalized bare first-moment tail lies between $b(T)D_{\rm tail}$ and $C_T c_\infty(L_2+dL_4)$. The unnormalized inverse moment tails for $j=1,2$ lie between 0 and the smaller of $D_{\rm tail}/b(T)^j$ and $C_T[(T^2+d)/b(T)]^j L_{4+2j}(T)$.

For the full denominator, the pinned Guinand–Weil calculation gives the paired sum of $W$ at the complex zero parameters. It agrees termwise with the paired real-ordinate sum through $2^{40}$ by the finite line verification. Above that height the paired real tail is bounded by the source's $E$ and the complex tail by $2E$, using $\cosh(1/256)^4<2$ in the strip. Dividing the paired enclosure enlarged by $3E$ by two gives the full sum of positive actual ordinates. The replay also checks the count-only control on the omitted mass. [Window identity and $E$][window] · [Finite line verification][line] · [Actual ordinate boxes][heights]

| Quantity | First 8,049, rounded | All positive actual ordinates, outward bound |
| --- | ---: | ---: |
| $R=\mathbb E r$ | 53.5686043960 | $[53.56856583410,53.56856640063]$ |
| $1/\mathbb E b$ | 49.5614622198 | $[49.53673386571,49.55925154688]$ |
| $\Delta$ | 4.0071421762 | $[4.00931428722,4.03183253491]$ |
| $\operatorname{Var}(r)$ | 171720.5738692 | $[171720.45225937,171720.45232052]$ |
| $\kappa_4(X)$ | 515161.7216075 | $[515161.35677812,515161.35696156]$ |
| Excess kurtosis | 179.52416767 | $[179.52429520,179.52429907]$ |

For the single real mode $X$, let $\phi(t)=\mathbb E\cos(tX)=\mathbb E e^{-t^2r/2}$. At the fixed $t=1/4$ the model predicts the observable
$$
D=\phi(\sqrt2\,t)-\phi(t)^2=\operatorname{Var}(e^{-r/32}).
$$
Every centered single Gaussian gives $D=0$. The replay evaluates both cosine expectations by the exact conditional Gaussian integral. Each omitted contribution per unit weight lies between its value at $b(T)$ and 1. The prefix gives $D\in[0.004273383057753,0.004273383057754]$, and the full law gives $D\in[0.004273795248932,0.004273837127628]$. One bounded statistic with this mean is $\cos(\sqrt2 tX_1)-\cos(tX_2)\cos(tX_3)$, using three independently prepared boxes. These are checks of the model population observable. [Directed certificate](certificate.json)

## Relation to the four original questions

- **Q1, gauge and Higgs.** The result uses the one-loop cubic-bridge matching and measured central inputs. Microscopic charged thresholds, higher loops and the Higgs predictions remain open.
- **Q2, three chiral families.** The scalar label mixture provides no interacting Weyl measure or family selection. The shared-phase flux calculation uses its own prescribed equilibrium law. A common action would need to derive the phase measure and couplings and select three families uniquely. [Shared-phase flux construction][flux]
- **Q3, flavor and proton stability.** The shell response in $b$ uses the source heavy-Yukawa ratio. Light Yukawa spectra, mixing, neutrino operators and the proton selection rule still require the microscopic matrix elements.
- **Q4, gravity and vacuum energy.** The pole coefficient and the non-Gaussian signature are for a normalized positive TT block. The common kernel, probability law, absolute Newton normalization, interacting Lorentzian limit and radiatively stable positive vacuum energy still require derivations. The fixed-ordinate exclusion and the charged-resolution sign proof apply to local determinant coefficients under their stated hypotheses. [Fixed-ordinate exclusion][bare] · [Charged-resolution sign proof][sign] · [Original four questions][questions]

## Replay

Use Python 3.12.13, python-flint 0.9.0 with FLINT 3.6.0, SymPy 1.14.0 and NumPy 2.5.4. From this directory run

~~~sh
python3 -B replay.py | diff -u certificate.json -
~~~

The checker reads seven public inputs at fixed commits and verifies SHA-256 before executing source code. For a local-input replay give the pin directory as the argument to --pins, with the seven file names shown in the checker. The JSON endpoints are integers in units of $10^{-15}$. The evidence is a written derivation and an Arb interval certificate for the specified model.

[bare]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[heights]: https://github.com/the-omega-institute/trureturing-experiments/blob/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge/README.md
[sign]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e4ed143878eca989ef57b31f850d7e9e16f9584/experiments/ch39-omega-research/standalone/ch39-common-charged-resolution/README.md
[flux]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-flux-origin-integral.md
[conserved]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/replay/ch39-regge-conserved-source.py
[count]: https://arxiv.org/abs/2107.06506v1
[line]: https://arxiv.org/abs/2004.09765v1
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
