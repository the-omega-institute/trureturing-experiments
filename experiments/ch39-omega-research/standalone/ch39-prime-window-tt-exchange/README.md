# Conserved-source Newton exchange in the prime-19 Regge ensemble

The original common-height cubic bridge on the nineteen-point Behrend shell gives too large a free TT exchange under the fixed \(W\) and \(WP_{19}\) priors. The comparison assumes the common physical linear source normalization, a positive total stiffness in each realization, and a finite nonnegative **mean local volume coefficient** with zero bare volume term and zero absolute tree vacuum energy. Integrating the TT field in each realization gives \(G_{\rm meas}\mathbb E[1/K]\). Averaging the kinetic coefficients first gives \(G_{\rm meas}/\mathbb E[K]\). Both exceed the measured strength by a factor greater than 49.52 for the finite window through height 8192 and for the full priors. The evidence is a conditional written derivation and directed Arb bounds using the actual zero ordinates. [Common-height Regge model][regge] · [Prime-19 prior][prime] · [Certificate](certificate.txt)

## Pole normalization and averaging

At the specified four-dimensional flat Regge background \(g=I-J/5\) the ten metric directions are parameterized by squared edge-length variations. The other five directions have an invertible block at zero momentum. The light-heavy mixing starts at second order, so eliminating the five directions changes the metric symbol at fourth order. With the source convention and sign of \(-S_R''/\sqrt5\) in the original calculation, the leading algebraic exchange kernel at small **nonzero** Euclidean momentum is
\[
 \frac{20}{k^{\mathsf T}g^{-1}k}
 \left(T:S-\tfrac12\operatorname{tr}_gT\,\operatorname{tr}_gS\right).
\]
The source must annihilate the exact lattice displacement directions. A continuum transverse source can be projected onto their annihilator, with a correction of order \(|k|^2\) to the source. Gauge fixing gives the four-dimensional trace-reversal involution in the inverse. After the stipulated standard Wick continuation, conservation at \(k\propto(1,0,0,1)\) makes the equal-source null residue proportional to \(|T^{11}-T^{22}|^2/2+2|T^{12}|^2\). This has rank two and the circular combinations have helicities \(\pm2\). The positive Gaussian calculation below uses the TT sector. The unprojected Euclidean Hessian has a conformal trace sign, and the exact zero-momentum and gauge modes are excluded from the inversion. [Regge conserved-source derivation][fp] · [Exact cell and residue replay][fp-script]

The dimensionless factor 20 uses the cell Hessian and its unit source pairing. For physical normalization take \(M_P=G_{\rm meas}^{-1/2}\) and write the Euclidean Einstein term as \(-M_P^2K\int\sqrt g\,R/(16\pi)\), with \(K=b+K_{\rm ind}\). In metric units and an orthonormal frame, the quadratic TT action is \(M_P^2K\int\partial h:\partial h/(64\pi)\). The external stress tensor couples as \(\tfrac12\int h:T\), identically in every realization. Thus the TT Hessian is \(M_P^2Kp^2/(32\pi)\). Completing the square gives the cross coefficient between two sources \(8\pi G_{\rm meas}\,T:S/(Kp^2)\) in the connected Euclidean source generator. Equivalently, the full conserved-source pole has the same factor multiplying \(T:S-\operatorname{tr}T\operatorname{tr}S/2\). For static unit density sources the trace factor is \(1/2\). The kernel \(4\pi G_{\rm meas}/(K|\mathbf p|^2)\) gives the attractive potential \(-G_{\rm meas}/(Kr)\). The static traceful check uses the full conserved-source numerator. The TT readout measures the common residue ratio \(1/K\) without a static traceful source. Any one fixed linear coupling rescales both the model and the reference residue by the same squared factor. The microscopic derivation of the physical normalization and of the assumed flat pole remains open. [Einstein and vacuum conventions][heat]

Let \(\mathbb E\) be expectation under the assigned probability law. The height marginal is proportional to \(W(\gamma)\) or \(W(\gamma)P_{19}(\gamma)\), with multiplicity. Conditional cutoff laws can depend on the height. Here \(K\) refers to the stiffness in the realization whose TT Gaussian is solved. With a single cutoff at each height the realization is just that height. With a random cutoff it is a pair \((\gamma,Q)\). The response readout averages the conditional normalized responses. If one instead averages cutoff coefficients within each height before solving there, conditional Jensen places that residue between the two joint-law results.

At fixed nonzero momentum and fixed \(K>0\), the normalized Gaussian response inserts the inverse Hessian, proportional to \(1/K\). Its fixed-prior pole coefficient is therefore proportional to \(\mathbb E[1/K]\), with \(+\infty\) allowed if there is no finite mean response. A common field with the averaged quadratic action uses \(1/\mathbb E[K]\). Cauchy–Schwarz applied to \(\sqrt K\) and \(1/\sqrt K\) gives
\[
 \mathbb E[1/K]\ \ge\ 1/\mathbb E[K],
\]
with equality at finite mean exactly when \(K\) is constant almost surely. These formulas concern the free pole sector. An exchange limit that retains the full momentum-dependent lattice kernels would also need control of the averaged remainder. In the fixed-prior experiment each source generator is normalized by its own zero-source factor. Averaging unnormalized partition functions and then normalizing uses the prior multiplied by the zero-source partition function and renormalized. Determinants then enter the measure and would need independent bounds for the resulting height marginal. [A separate equilibrium average with a dynamical phase][flux]

## Uniform vacuum bound

In the fixed electroweak-symmetric locking census, put \(x=Q^2/M_P^2\), \(z_i=m_i^2/M_P^2\), and \(E_j(y)=\int_1^\infty e^{-yt}t^{-j}dt\). Write
\[
 B=x^2\sum_i c_i E_3(z_i/x),\qquad
 K_{\rm ind}=\frac{x}{2\pi}\sum_i\alpha_i E_2(z_i/x).
\]
The loop volume density is \(\rho_{\rm loop}=-M_P^4B/(32\pi^2)\). Zero offsets and a finite nonnegative mean density give \(\mathbb E[B]\le0\). A positive common Newton normalization preserves its sign when expressed as a cosmological coefficient. This hypothesis tests the mean coefficient on the specified background. The height-dependent ratio \(\mathbb E[-B/K^2]/(4\pi)\) is a distinct observable. [Signed determinant and curvature weights][heat] · [Census and treatment of arbitrary fermion masses][charge]

The signed volume weights sum to \(656-210=446\). For positive weights use \(0\le1/2-E_3(y)\le y\), obtained from \(1-e^{-yt}\le yt\). For the negative fermion weights use \(E_3(y)\le1/2\). Their masses need only be nonnegative and may vary with the realization. The positive scalar trace in units of \(v^2\) is \(1506\), including the Higgs color partner. The 12 massless gauge bosons have no trace cost. The positive vector trace before the Proca weight of three is \(72g_5^2+99g_{10}^2\) in units of \(v^2\). Indeed the two mixed 12-fold blocks have eigenvalue sum \(3g_5^2+g_{10}^2\), the unmixed 12-fold block contributes that sum again, and the last 75-fold block has eigenvalue \(g_{10}^2\). The pointwise bound is
\[
 B\ge 223x^2-Dx,\qquad
 D=\left[1506+3(72g_5^2+99g_{10}^2)\right](v/M_P)^2.
\]
The fixed-input one-loop match gives \(v<7.63\times10^{14}\ {\rm GeV}\) and \(0<g_5=g_{10}<1.25\). Taking these upper values gives \(D_{\max}<9.013\times10^{-6}\) uniformly. The quadratic lower bound precludes a finite nonpositive \(\mathbb E[B]\) if \(\mathbb E[x^2]=\infty\). For finite moments it gives \(223(\mathbb E[x])^2\le223\mathbb E[x^2]\le D_{\max}\mathbb E[x]\), hence \(\mathbb E[x]\le D_{\max}/223\). Since \(0\le E_2\le1\), the heat census bounds the curvature sum between \(-381/6\) and \(404/6\). Consequently
\[
 \big|\mathbb E[K_{\rm ind}]\big|
 \le \frac{404D_{\max}}{6\cdot2\pi\cdot223}
 <4.34\times10^{-7}.
\]
The same proper-time cutoff is used for every species within a realization. No independence between heights, masses and cutoffs enters the proof. [All-height matching and coefficient bounds][regge] · [Vector multiplicities and signed heat rows][heat]

## Actual-height readout and tail

The two weights use
\[
 W(t)=\operatorname{sinc}^{4}((t-1024)/128)+\operatorname{sinc}^{4}((t+1024)/128),
 \qquad P_{19}(t)=(145+17\cos(t\log19))/162 .
\]
Here \(P_{19}\in[64/81,1]\) follows from the grounded shell site return. The replay obtains the first 8,050 ordered disjoint critical-line boxes and separately checks the total zero count \(N(8192)=8049\) across the critical strip. The last included and first excluded boxes straddle 8192. Thus the finite sums include all ordinates at or below the cutoff with multiplicity. The calculation leaves the height marginal fixed. It uses actual heights even when the conditional spectrum or cutoff changes. [Grounded shell window and zero counts][prime] · [Independent dyadic height table][height-table]

Write \(b=C(\gamma)(\gamma^2+c_0)\) with \(c_0=30+1/4+2/15\). The bound \(C(\gamma)\le C_*\) follows from the fixed matching over the complete cubic response interval in the pinned calculation. At \(T=8192\), for \(\gamma>T\), each weight has upper bound \(L\gamma^{-4}\) with \(L=128^4[(1-1024/T)^{-4}+1]\). The prior mass tail and bare numerator tail are bounded by \(LZ_4(T)\) and \(LC_*[Z_2(T)+c_0Z_4(T)]\). Here \(Z_j\) bounds \(\sum_{\gamma>T}\gamma^{-j}\) over the real positive ordinates including multiplicities. For \(Z_4\) use the pinned rational count bound. For \(Z_2\), Stieltjes integration by parts gives \(-N(T)T^{-2}+2\int_T^\infty N(t)t^{-3}\,dt\). Inserting \(N(t)=t\log(t/(2\pi e))/(2\pi)+R(t)\) with \(|R(t)|\le0.4\log t+10\) gives the upper bound
\[
 Z_2(T)=\frac{\log(T/(2\pi))+1}{2\pi T}
       +\frac{2(0.4\log T+10)+0.2}{T^2}.
\]
The finite classification uses the certified finite boxes, and the tail bound counts all ordinates across the strip. [Explicit count, Corollary 1.2][zcount] · [Pinned tail method][prime]

With \(S_0,S_b\) the finite weight and bare numerator sums, the full bare mean lies between \(S_b/(S_0+LZ_4(T))\) and \((S_b+LC_*[Z_2(T)+c_0Z_4(T)])/S_0\). The replay verifies that the upper endpoint plus the induced cap is less than \(1/49.52\) for both priors. The stronger-exchange bound holds also for each truncated prior through \(8192\). In the bare case the two averaging orders can be measured separately. The finite \(\mathbb E[1/b]\) lies inside \([52.95,54.03]\) for \(W\) and \([52.91,53.99]\) for \(WP_{19}\). The certificate gives tighter enclosures. The table reports rounded bare values and certified lower bounds in the vacuum-constrained case. Both exchange orders satisfy those lower bounds.

| Height weight | Finite bare averaged inverse | Finite bare inverse of average | Finite vacuum-constrained lower bound | Full vacuum-constrained lower bound |
| --- | ---: | ---: | ---: | ---: |
| \(W\) | 53.568604 | 49.561462 | 49.55 | 49.52 |
| \(WP_{19}\) | 53.529111 | 49.557956 | 49.55 |

[Directed replay](replay.py) · [Certificate](certificate.txt)

## Scope within the four questions

1. **Gauge and Higgs.** The one-loop charged match and the scalar spectrum supply the uniform bounds. Their microscopic thresholds, higher-loop closure and the light Higgs scale require derivations.
2. **Chirality and families.** The signed field count assumes the prescribed Weyl and Dirac census. The interacting four-dimensional chiral construction and a unique three-family selection remain open.
3. **Flavor and proton stability.** The exchange inequality tolerates arbitrary nonnegative fermion masses at fixed census. Yukawa matrices, mixing, neutrino masses and the proton selection rule remain open.
4. **Gravity and vacuum.** The conditional free exchange excludes measured Newton strength together with nonnegative mean vacuum density for the stated priors and zero offsets. Deriving the physical source normalization, the probability law and regulator from the microscopic action, and controlling the interacting Lorentzian continuum and its vacuum remain open. [Original four questions][questions]

## Replay

Use Python 3.12.13, python-flint 0.9.0 (FLINT 3.6.0), NumPy 2.5.4 and SymPy 1.14.0. From this directory run

~~~sh
python3 -B replay.py > result.txt && diff - certificate.txt result.txt
~~~

The checker verifies the SHA-256 of the two immutable replay inputs before using them, and the pinned Regge verifier checks the five shell, matching and heat inputs it uses. For offline use, pass `--pins DIRECTORY` with the two source replays named `regge.py` and `prime.py`, plus the five pinned files named by the Regge verifier. Run Python with assertions enabled for the upstream exact checks. The original cell and conserved-source algebra can also be replayed independently using the three fixed scripts linked below. [Cell Hessian][cell] · [Fierz–Pauli symbol][fierz-pauli] · [Conserved-source replay][fp-script]

[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[prime]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[height-table]: https://github.com/the-omega-institute/trureturing-experiments/blob/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge/README.md#replay
[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[charge]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e4ed143878eca989ef57b31f850d7e9e16f9584/experiments/ch39-omega-research/standalone/ch39-common-charged-resolution/README.md
[fp]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#守恒源的长波传播子与两个洛伦兹螺旋度
[fp-script]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/replay/ch39-regge-conserved-source.py
[cell]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/replay/ch39-regge-flat-cell.py
[fierz-pauli]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/replay/ch39-regge-fierz-pauli.py
[flux]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-flux-origin-integral.md
[zcount]: https://arxiv.org/abs/2107.06506v1
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c2482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
