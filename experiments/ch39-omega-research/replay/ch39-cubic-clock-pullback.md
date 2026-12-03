# The cubic clock family has zero four-dimensional Berry charge

The positive spectral space of the grounded nineteen-point Behrend shell's reflection-odd cubic gives a rank-three family over a gapped two-clock region. Every smooth four-dimensional pullback has identically zero Berry curvature square. The local two-form itself is nonzero at the first actual zeta zero. With external two-plane unit flux, three copies of the charged Wilson block give index $-3$ on the specified $3^4$ lattice. The same flux integers on the $2^4$ lattice give index zero. The pullback is a written proof and the finite statements have outward interval certificates. [Shell cubic][cubic] · [Density-one signature][density] · [Certificate](ch39-cubic-clock-pullback.json)

## Smooth pullback

Let $A(a,b)$ be the fixed charge-one magnetic Laplacian restricted to the six-dimensional rotation character. Write $D_3(a,b)=A(a,b)^3-A(-a,-b)^3$ in the pinned reflection frame. The fixed antiunitary $T=JK$ satisfies $T^2=1$ and $TD_3T^{-1}=-D_3$. On a connected open subset $U$ of the clock torus where zero is outside the spectrum, eigenvalues pair with their negatives. Spectral calculus gives a smooth positive projector $P$ of rank three, locally expressed by a Riesz integral over the positive spectrum. The origin has $D_3=0$, so $U$ is a proper open surface.

For $E=\operatorname{im}P$, the projected connection is $\nabla s=P\,ds$. Differentiating $P^2=P$ gives $P\,dP\,P=0$, and applying $\nabla$ twice gives its anti-Hermitian curvature $F=P(dP\wedge dP)P$. In angular coordinates,
$$
F=P[\partial_aP,\partial_bP]P\,da\wedge db.
$$
For any smooth $\phi:X^4\to U$, the pulled-back curvature is $\phi^*F$. Its square vanishes pointwise because $\phi^*(da\wedge db)$ is decomposable. This identity holds before taking a trace or commuting any matrices. In particular the four-form $\operatorname{ch}_2(\phi^*E,\phi^*\nabla)=\tfrac12(i/2\pi)^2\operatorname{tr}(\phi^*F\wedge\phi^*F)$ vanishes identically.

A connected noncompact surface has the homotopy type of a graph. One can exhaust it by compact subsurfaces and fill all relatively compact complementary components at each stage. Each added piece has an outgoing boundary, so a relative surface handle decomposition needs only zero- and one-handles. Thus $H^2(U;\mathbb Z)=0$. A complex bundle on a graph is trivial because $U(3)$ is connected, equivalently here the only possible obstruction is $c_1$ in degree two. The complex bundle $E$ and its pullback are therefore trivial, with $\operatorname{tr}F$ exact in any global unitary frame. The connection may still have holonomy. For a closed spin four-manifold $X$ the twisted Dirac index is $3\langle\widehat A(TX),[X]\rangle$, the rank times the independent spin index. On the flat four-torus this is zero. The bundle argument also gives $\operatorname{ind}D^+_{\phi^*E\otimes V}=3\operatorname{ind}D^+_V$ for any independently supplied smooth gauge bundle $V$. [Atiyah–Singer Dirac index][index]

In a fixed $T$-real orthonormal frame $-iD_3$ is real skew-symmetric. Its Pfaffian has constant nonzero sign on each gapped connected component relative to the frame's orientation. An orientation reversal changes the sign. The antiunitary exchanges $E_+$ and $E_-$, so a real structure on the positive space would require extra data. A spacetime wall that crosses the gap-closing set leaves the hypotheses and requires its own operator, boundary or interface conditions, and spectral-flow calculation. Arbitrary rough four-dimensional links also leave the smooth-pullback hypotheses. A lattice claim for clock-induced links requires a relation between the implemented links, a gapped homotopy or a suitable continuum limit, and the Wilson spectrum. A real fermion Pfaffian over the space of gauge fields is a separate orientation problem.

## Curvature at the first actual zero

The replay constructs the original two-phase matrix and its derivatives. A directed edge with exponent $(\alpha,\beta)$ multiplies its entry by $i\alpha$ or $i\beta$ under differentiation. The cubic derivative uses $\partial(A^3)=A^2\partial A+A(\partial A)A+(\partial A)A^2$ with the chain rule on the reflected arguments. The replay verifies the first zero using Hardy $Z$ signs and full-strip endpoint counts $(0,1)$, encloses all six simple eigenvalues, and constructs each spectral projector $Q_i=\prod_{j\ne i}(D_3-\lambda_jI)/(\lambda_i-\lambda_j)$. Differentiating $[D_3,P]=0$ and $P^2=P$ gives
$$
\partial P=\sum_{i:\lambda_i>0}\ \sum_{j:\lambda_j<0}
\frac{Q_i(\partial D_3)Q_j+Q_j(\partial D_3)Q_i}{\lambda_i-\lambda_j}.
$$
The replay substitutes these derivatives into $F_{ab}$. With $a,b$ in radians, outward bounds give $0.0192324<\|F_{ab}\|_{\mathrm{Frob}}^2<0.0192326$ and $-0.132652<\operatorname{Im}\operatorname{tr}F_{ab}<-0.132650$. Thus even the determinant connection has nontrivial holonomy on sufficiently small clock rectangles around this first-zero phase. [Source](ch39-cubic-clock-pullback.py) · [Rational interval endpoints](ch39-cubic-clock-pullback.json)

## A charged Wilson background with a constant shell projector

Fix the actual first-zero projector on every four-dimensional lattice site and couple a prescribed representation with link matrices $U_\mu$ that act as the identity on the family factor. In particular the links preserve both family blocks and act identically on the three positive directions. Use Wilson parameter $r=1$ and the assigned family mass $M=2P-I$. On the positive block the scalar mass is $m=1$, and on the negative block it is $m=-1$. Write $H_m=\Gamma(K+W-mI)$, where $K^*=-K$, $W\succeq0$, and $(K+W)^*=\Gamma(K+W)\Gamma$. For an invertible block, the overlap $D=I+\Gamma\operatorname{sgn}H$ has index $I_{\Gamma}=n_+-n_-=-\tfrac12\operatorname{Tr}\operatorname{sgn}H$. This follows by pairing the nonreal eigenvalues of the unitary $D-I$ under $\Gamma$, whose full trace is zero.

The negative block is homotopic to $\Gamma$ via $\Gamma(I+t(K+W))$. Its Hermitian part before multiplication by $\Gamma$ is at least $I$, keeping the Wilson kernel invertible throughout. The corresponding overlap is invertible as well since $B+|B|$ is strictly accretive for $B=I+K+W$ and $D=(B+|B|)|B|^{-1}$. Additivity and the exact threefold tensor factor give $I_\Gamma=3 I_\Gamma(H_+)$. For other mass prescriptions that conclusion needs trivial negative blocks or their index contributions included. For a finite lattice the positive block must be gapped. Identifying its index with a smooth charge additionally needs a justified admissible sector, a suitable continuum-limit theorem, or an exact computation for the specified links. [Fixed normalized Wilson and flux conventions][flux]

The normalized periodic charge-one links have plaquette $e^{2\pi i/L^2}$ in planes $12$ and $34$ and identity in the other planes, including the periodic seams. The smooth line supplying these links has $\tfrac12\langle c_1^2,[\mathbb T^4]\rangle=1$. The replay checks the integer plaquette exponents, then certifies the scalar inertia by interval Hermitian Schur elimination with strictly signed real pivots. Shifting the matrix by the stated gap endpoints bounds the least absolute eigenvalue. The fixed scalar overlap congruence certificate checks that on $3^4$ there is exactly one zero mode, of negative $\Gamma$ chirality. The rank-three tensor factor gives exactly three such modes for this background.

| Periodic side $L$ | $m=1$ inertia $(+,-,0)$ | Full six-family index $n_+-n_-$ | Full Wilson gap |
| --- | --- | ---: | --- |
| $2$ | $(32,32,0)$ | $0$ | $(0.1715728751,0.1715728754)$ |
| $3$ | $(163,161,0)$ | $-3$ | $(0.3455097810,0.3455097812)$ |

The table uses $\Gamma=\gamma_1\gamma_2\gamma_3\gamma_4$. Unit links instead give balanced momentum-block inertia for either mass and index zero. In the $m=1$ block the free kernel has only the zero-momentum Dirac mode under periodic spin conditions. The $2^4$ case shows that a Wilson gap and principal plaquette flux integers alone do not enforce the continuum index on an arbitrary coarse lattice. [Replay](ch39-cubic-clock-pullback.py) · [Prior scalar-block overlap certificate][flux]

On the round four-sphere an external smooth charge-one weak $\mathrm{SU}(2)$ instanton has a fundamental chiral index of magnitude one by the Dirac index formula, with the sign fixed by charge and chirality conventions. Tensoring its weak doublet with the parallel rank-three family gives magnitude three per doublet under the same hypotheses on other blocks. The finite table checks the Abelian flux background above. An imposed weak sector on a four-torus can be handled with a suitable discretization of a smooth gauge bundle and a Wilson index theorem in its regime of validity. [BPST instanton][bpst] · [Adams's classical continuum-limit theorem][adams]

## Weyl projection and gauge measure

With $\widehat\Gamma=\Gamma(I-D)=-\operatorname{sgn}H$, the Ginsparg–Wilson identity gives $D\widehat\Gamma=-\Gamma D$. Choosing the negative Weyl chirality means using $D:\operatorname{im}\widehat P_-\to\operatorname{im}P_+$, with $\widehat P_-=(I-\widehat\Gamma)/2$ and $P_+=(I+\Gamma)/2$. This choice retains the three negative-chirality zero modes in the $3^4$ example. The positive mass projector and this chirality choice are inputs. The full overlap before the Weyl restriction describes a Dirac field.

A gauge-invariant Weyl path integral requires a gauge-equivariant fermion measure over the relevant admissible gauge-field space. The basis phases lie in a determinant line built from the Weyl projectors. Its local curvature includes the field-space form $i\operatorname{Tr}(\widehat P_-[\delta_1\widehat P_-,\delta_2\widehat P_-])$, and a measure must also satisfy the global integrability conditions around gauge-field loops. Both local anomaly cancellation for the full representation content and global gauge consistency are required. Three copies multiply the index and also multiply a single-copy local anomaly coefficient. An odd number of isolated fundamental weak Weyl doublets still has Witten's mod-two anomaly. In the Standard Model a complete generation contains four weak doublets when the three quark colors are counted separately. This weak doublet count is only one condition on the full measure. [Lüscher on non-Abelian measure curvature and integrability][luscher] · [Witten anomaly review][witten]

Original Q2 still requires a derivation of the mass and chirality assignments, the $\mathrm{SU}(2)_L\times\mathrm U(1)_Y$ links and representation from the same microscopic action, and the local gauge-covariant Weyl operator, measure and mirror exclusion across physical backgrounds. The cubic supplies the finite rank and the external background supplies the tested topological index. The calculation provides no threshold, flavor, proton or gravity derivation for the other three questions. [Original four questions][q2]

## Replay

Run the following in the replay directory with Python, NumPy 2.5.4 and python-flint 0.9.0. Keep the two pinned source scripts next to the new one. The replay checks their SHA-256 digests before use. [Pinned shell script][shell-script] · [Pinned Wilson script][flux-script]

~~~sh
python3 -B ch39-cubic-clock-pullback.py > clock-pullback-replayed.json &&
diff -u ch39-cubic-clock-pullback.json clock-pullback-replayed.json
~~~

[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/replay/ch39-magnetic-cubic-family-index.md
[density]: https://github.com/the-omega-institute/trureturing-experiments/blob/a4651d9548b1f6b9fd591f99fd4ca1e69c99de4f/experiments/ch39-omega-research/replay/ch39-cubic-signature-density.md
[shell-script]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/replay/ch39-magnetic-cubic-family-index.py
[flux]: https://github.com/the-omega-institute/trureturing-experiments/blob/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.md
[flux-script]: https://github.com/the-omega-institute/trureturing-experiments/blob/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.py
[index]: https://doi.org/10.2307/1970717
[bpst]: https://doi.org/10.1016/0370-2693(75)90163-X
[adams]: https://arxiv.org/abs/hep-lat/0009026v2
[luscher]: https://arxiv.org/abs/hep-lat/9904009
[witten]: https://arxiv.org/abs/1810.00844
[q2]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#L589
