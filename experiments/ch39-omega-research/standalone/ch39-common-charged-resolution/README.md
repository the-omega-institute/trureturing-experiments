# Charged-state proper-time resolution forces a negative local cosmological term

In the fixed electroweak-symmetric $SU(5)\times SU(10)$ locking model, a common hard proper-time cutoff $Q$ at or above every hypercharge-carrying mass gives $F>3.39063414961815$ by Jensen's inequality. If $Q$ resolves every state charged under the connected unbroken gauge group, the bound is $F>17.54089791812921$. With the individual tree scalar masses retained, the lower bounds rise to $10.63597322153072$ and $24.78623699004177$, respectively. At zero bare volume and zero absolute tree vacuum energy these bounds force a strictly negative local cosmological coefficient at finite positive Newton normalization. Neutral heavy modes may lie above $Q$. The evidence is a conditional written proof, exact Hessian and representation counts, and directed Arb inequalities. [Starting calculation][common] · [Locked spectrum and heat coefficients][spectrum]

## Hypotheses and scalar census

Use $V=C\oplus W$ with $\dim C=3$, $\dim W=2$, and $\rho=\wedge^2$ on $SU(5)$. Fix $X=vP,\ Y=v(I-P),\ h=0$ for $v>0$, where $P$ projects onto $\wedge^2 C$. Use the published sextic potential with coefficients $1,1,1,1,v^{-2}$, canonical kinetic terms and the portal $\tfrac12 h^\dagger T h$. The connected stabilizer is the graph $(a,\rho(a))$ over $H=S(U(3)\times U(2))$. It has dimension $12$. A state is called charged under $H$ here if its multiplet transforms nontrivially under at least one of hypercharge, color or weak isospin. The hypercharge-only version uses nonzero $Y_{\rm SM}$. Both refer to the electroweak-symmetric phase. The mass operators preserve $H$ and have nonnegative eigenvalues of mass squared. All fermion masses and all vector masses may vary within the stated field census, cutoff condition and determinant prescription. [Locking action, Hessian and Higgs portal][action] · [Weyl and Dirac pairing][pairs]

| Block | Physical real degrees or determinant weight | Squared masses in units of $v^2$ |
| --- | --- | --- |
| Locking scalars | $288$ massive and one massless | $2$ (66), $4$ (49), $5\pm\sqrt{13}$ (24 each), $6$ (96), $10$ (14), $12$ (14), $48$ (1), $0$ (1) |
| Matched fundamental Higgs | $10$ real | $1$ (six color partner modes), $0$ (four weak-doublet modes) |
| Unbroken gauge bosons | $12$ Maxwell fields of weight $+2$ | $0$ |
| Broken gauge bosons | $111$ massive fields of weight $+3$ | Variable |
| Three light families and their added partners | $45$ Weyl components of weight $-2$ and $30$ Dirac components of weight $-4$ | Variable within the census |

The scale $v$ is the locking scale. Each of $X,Y$ is a complex $10\times 10$ matrix. The $400$-real-component scalar Hessian has $112$ zero eigenvalues. The $111$ gauge-orbit directions are Goldstones, which join the one-form and ghost operators in the massive vector weight $4+1-2=3$. The remaining zero eigenvalue is the gauge-singlet common phase. The unbroken gauge weight is $4-2=2$. The $299$ physical scalars therefore include five massless modes. Their trace in units of $v^2$ is
$$
66\cdot2+49\cdot4+24\cdot10+96\cdot6+14\cdot10+14\cdot12+48+6=1506.
$$
The final $6$ is from the color partner. The exact index vectors of the $12v^2$ and $48v^2$ eigenspaces are $(10,0,4)$ and $(0,0,0)$, in order $U(1)_1,SU(2),SU(3)$. A positive index is a sum of squares of weights and detects nontrivial action. Thus the largest hypercharged scalar mass and the largest $H$-charged scalar mass are both $\sqrt{12}\,v$. The neutral $48v^2$ eigenvalue remains in the trace. The signed ultraviolet weights sum to $+656-210=446$. [Exact scalar spectrum][scalar] · [Weight and gauge-fixing conventions][spectrum]

## How many massive vectors must be resolved?

The generator $6Y_{\rm SM}$ on $V$ has weights $-2$ on $C$ and $3$ on $W$. On $\wedge^2 V$ they are $-4,1,6$ with multiplicities $3,6,1$. The adjoint weight of each ordered matrix unit is the difference of its two defining weights. Each unordered cross-block pair gives two real directions, as is also seen by complexifying the real Lie algebra and taking the two opposite weights. The nonzero-hypercharge dimensions are
$$
2(3\cdot2)=12,\qquad 2(3\cdot6+3\cdot1+6\cdot1)=54.
$$
The unbroken Lie algebra commutes with $Y_{\rm SM}$, so all $66$ directions are broken. An $H$-equivariant mass operator can mix equivalent representations from the two factors and preserves the dimension of the hypercharged subspace. Hence $198$ units of positive vector weight have $m\le Q$ when the cutoff resolves every hypercharged state. [Hypercharge embedding][charges] · [Vector representations][action]

For full $H$-charge resolution count the gauge singlets instead. The two nonisomorphic irreducible defining blocks $C,W$ supply one traceless block identity in $\mathfrak{su}(5)$. The three nonisomorphic irreducible exterior-square blocks $\wedge^2 C,C\otimes W,\wedge^2 W$ supply two in $\mathfrak{su}(10)$. Schur's lemma gives the centralizer dimension $1+2=3$. Exactly one of these directions is the unbroken hypercharge generator. Thus two of the $111=(24+99)-12$ massive generators are $H$-singlets and $109$ carry at least one $H$-charge. This yields $327$ positive massive-vector weights at $m\le Q$. The twelve massless gauge fields already have their exact separate weight of $24$, including the nonabelian gauge fields. [Unbroken graph and vector multiplicities][action]

## Uniform inequalities

Put $y=(Q/v)^2$, $c_i=(m_i/v)^2$, and
$$
E_3(s)=\int_1^\infty e^{-st}t^{-3}\,dt,\qquad
F(y)=\sum_i g_i E_3(c_i/y).
$$
The integral gives $E_3(0)=1/2$, monotonic decrease, positivity for finite $s\ge0$, and convexity on the closed nonnegative half-line by pointwise convexity of $e^{-st}$. All $210$ units of negative fermion weight together give at least $-105$, including any extra massless components within that weight. For $B=66$ or $109$ resolved massive generators, the vector lower contribution is $12+3B E_3(1)$. The $12$ is the entire massless gauge contribution. Any unresolved positive weights can be discarded in the lower bound. Jensen then gives, with $S=\sum_{\rm scalars}c_i$,
$$
F(y)\ \ge\ 299 E_3\!\left(\frac{S}{299y}\right)+12+3B E_3(1)-105.
$$
At the source scalar trace $S=1506$, charged resolution implies $y\ge12$. Setting $y=12$ on the right gives the directed Jensen enclosures reported below. Evaluating the individual scalar rows at $y=12$ gives the stronger fixed-spectrum bound. [Replay](replay.py) · [Directed output](certificate.txt)

| Resolved charges | Jensen lower-bound constant | Fixed scalar spectrum lower-bound constant |
| --- | --- | --- |
| Hypercharge | $(3.39063414961815,\ 3.39063414961817)$ | $(10.63597322153072,\ 10.63597322153073)$ |
| Hypercharge, weak isospin and color | $(17.54089791812921,\ 17.54089791812922)$ | $(24.78623699004177,\ 24.78623699004179)$ |

At fixed scalar spectrum the stronger constants are infima in the relaxed family with independently variable symmetry-preserving fermion and vector eigenvalues. Set $y=12$, put each required massive vector at $Q$, send the remaining vector masses to infinity, and let all negative-weight masses tend to zero. These assignments respect the charged-mass inequalities and are a limit of allowed spectral inputs to the bound. They carry no claim of realization by the two canonical gauge couplings, the source Yukawa action, or the matching equations.

For modified scalar eigenvalues with the same multiplicities and weights, the general Jensen inequality still applies. At $y\ge12$ sufficient trace caps in units of $v^2$ are $S\le1617$ for hypercharge-only resolution and $S\le2159$ for full $H$-charge resolution. For each case the zero of the Jensen expression as a function of $S$ lies strictly between the stated integer and the next one, by continuity, strict decrease and the replayed opposite signs. Equivalently these are bounds on $S/y$, obtained by dividing the integer caps by $12$, so a different lower bound on $y$ can be used with the ratio directly. This condition quantifies the allowed change to the scalar masses. Unrestricted mass corrections fall outside it. For example, in the abstract determinant set all $294$ massive scalars and all $111$ massive vectors at $Q$, leaving the five scalar zero modes and all fermions massless. Every mass is resolved and $F=627 E_3(1)+5/2+12-105<-21$. The example is a changed scalar spectrum, with no claim about radiative corrections from the locked action. Corrections to the absolute vacuum energy or to the operators entering the determinant require a separate coefficient computation. [Directed output](certificate.txt)

## Sign, positive cutoff laws and the four questions

In the source Euclidean convention the local terms are
$$
\int\sqrt{g}\left[\rho_{\rm loop}-\frac{M_P^2 K}{16\pi}R\right],\quad
\rho_{\rm loop}=-\frac{Q^4 F(y)}{32\pi^2},\quad
K=b+K_{\rm ind},\quad M_P^2=G_{\rm meas}^{-1}.
$$
With zero bare volume and zero absolute tree-vacuum energy the Einstein normalization gives $G_{\rm eff}=1/(M_P^2K)$ and
$$
\Lambda G_{\rm eff}=8\pi G_{\rm eff}^2\rho_{\rm loop}
=-\frac{(Q/M_P)^4 F(y)}{4\pi K^2}<0\qquad (0<K<\infty).
$$
Measured Newton calibration sets $K=1$. A constant bare Einstein term can change $K$, and the sign is strict at every finite positive $K$. An additive volume term would enter $\rho$ directly. The displayed computation concerns the coefficient on the fixed background and uses the source's parity-even, one-loop, local proper-time determinant. A loop-shifted or curved saddle and an interacting Lorentzian continuum limit have their own equations. [Absolute volume and Newton conventions][spectrum]

For a common positive probability law on $Q$ at fixed spectrum, average the matter coefficients before imposing the Newton normalization. If the law is supported almost surely on resolving cutoffs and $L>0$ is any certified constant lower bound, then $Q^4 F(y)\ge LQ^4$. Consequently the averaged density is strictly negative for finite $\mathbb E Q^4$, with the same sign at any finite positive calibrated $K$. Indeed $|F|\le(656+210)/2$ and $\mathbb E Q^2<\infty$ then also makes the one-loop Einstein contribution finite by $E_2\le1$. If $\mathbb E Q^4=\infty$, the volume moment is $+\infty$ and gives no finite coefficient. Positive laws with weight below resolution require a different analysis. [Common-source mixture prescription][mixtures]

The bound depends only on the spectrum and the charged-resolution inequality. It is uniform in the choice of actual Riemann zero, clock phases and monic cubic, for every choice that yields these hypotheses at the fixed locking background. No zero enumeration, fit of any fermion mass, or finite gauge matching equations enter the proof. The pinned $\overline{\rm MS}$ equations use a matching scale and retain heavy threshold logarithms in a mass-independent scheme. A physical common cutoff in the proper-time integrals is an additional hypothesis. The sign proof applies to any spectrum satisfying that hypothesis even if selected by another gauge prescription, and a charged state with $Q=m$ still has a damped threshold response. [Source matching and finite gauge prescription][common]

1. **Gauge and Higgs.** The proof uses the source representations and matched Higgs portal. It gives a sign consequence when a single physical cutoff resolves their charged thresholds. It supplies no microscopic threshold, two-loop closing condition, Higgs mass or electroweak scale.
2. **Chiral families.** The fermion weight uses three input families and three sets of partners. An interacting chiral measure and unique selection of three families still require derivation.
3. **Flavor and proton stability.** The negative weight bound includes every fermion mass assignment with the fixed census. The light Yukawas, CKM and PMNS data, neutrino masses and the proton selection rule remain open.
4. **Gravity and vacuum energy.** Positive Newton normalization and positive local vacuum coefficient are incompatible under the common charged-resolution and zero-offset hypotheses. A microscopic cutoff law, the absolute volume and Einstein terms, the massless Lorentzian spin-two limit and control of the curved vacuum are required for the original question. Since positive cosmological sign is a required part of Q4, the fixed prescription cannot simultaneously satisfy all four original requirements. [Original four questions][questions]

## Replay

Use Python 3.12 with python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0. Run the replay from this directory.

~~~sh
python3 -B replay.py
~~~

The program checks the SHA-256 of the immutable source before running its exact block Hessian calculation. It independently counts vector directions, recomputes the signed weights and uses 55-decimal Arb working precision for each strict enclosure and the trace-cap sign tests. The optional argument **--scalar-source PATH** reads the same pinned bytes locally for an offline run. [Executable certificate](replay.py) · [Recorded output](certificate.txt)

[common]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ebb6f8fe2e16a76e997f43403ac4cb47ae7f898/experiments/ch39-omega-research/standalone/ch39-common-heavy-regulator-window/README.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[action]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#%E4%BF%9D%E7%95%99%E5%A3%B3%E4%B8%89%E9%87%8D%E7%9B%B8%E4%BD%8D%E7%9A%84%E8%89%B2%E5%BC%B1%E7%9C%9F%E7%A9%BA%E4%B8%8E%E5%85%AD%E6%AC%A1%E5%8A%BF
[scalar]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-locking-scalar-spectrum.py
[pairs]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-three-family-locking-masses.py
[charges]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md
[mixtures]: https://github.com/the-omega-institute/trureturing-experiments/blob/463fbc72bd77337bfe6e10a98a7b35d2c4b36620/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/cutoff-mixtures.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
