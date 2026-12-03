# Two unit-flux magnetic shift pairs require dimension 81

The charge-one covariant one-site shifts on the periodic $3^4$ lattice in the fixed Wilson–overlap fixture form two commuting Weyl pairs with primitive ninth-root phase. Every nonzero finite-dimensional complex realization of these relations has dimension divisible by $81$. The coordinate space attains $81$. The arithmetic active space $E_{11}\oplus E_{17}\oplus E_{19}$, the full or grounded shell, and the rank-three mass sector each have too few dimensions to carry this action on their own. The dimension result is a written proof. The accompanying finite replay checks the exact shifts and rational shell data. [Fixed Wilson–overlap fixture][flux]

## One-site transport on the periodic lattice

Write $x\in(\mathbb Z/3)^4$ with representatives $0,1,2$, and let $\zeta=e^{2\pi i/9}$. In each ordered plane $(a,b)\in\{(1,2),(3,4)\}$ the fixture uses the links
$$
 U_a(x)=\zeta^{-x_b},\qquad
 U_b(x)=\zeta^{3x_a\,\mathbf 1_{\{x_b=2\}}},\qquad
 (T_\mu f)(x)=U_\mu(x) f(x+\hat\mu).
$$
Composition gives
$$
 T_aT_b=M_{U_a(x)U_b(x+\hat a)/(U_b(x)U_a(x+\hat b))}\,T_bT_a ,
$$
where $M_g$ denotes multiplication by the site function $g$. For $x_b<2$, the exponent of the ratio is $1$. At $x_b=2$, the forward step in $b$ returns to $0$. The exponent is then $-2+3[(x_a+1)\bmod 3]-3x_a\equiv1\bmod9$, including the corner. Directions from different planes have disjoint coordinate dependence, so their plaquette ratio is $1$. Each plane has nine plaquettes of principal angle $2\pi/9$ on each slice. The two integer fluxes are $k_{12}=k_{34}=1$, and the external charge in the normalization of the fixture is $k_{12}k_{34}=1$. [Pinned links, conventions and index][flux]

The scalar link values $U_\mu(x)$ act as multiples of the identity on the internal shell. The scalar multiplication operators $M_{U_\mu}$ commute. The Weyl phase comes from evaluating a link at the shifted site in a two-step transport. Under a sitewise gauge change $g(x)$, the links become $g(x)U_\mu(x)g(x+\hat\mu)^{-1}$ and the shifts become $M_g T_\mu M_g^{-1}$. This preserves the Weyl relations.

The winding loops give $T_a^3=M_{\zeta^{-3x_b}}$ and $T_b^3=M_{\zeta^{3x_a}}$ in each plane. These are nonconstant diagonal operators, and the ninth powers are identity. Thus the exact generators have order nine even though their underlying coordinate permutations have order three. A projective representation of $(\mathbb Z/3)^4$ with scalar phases would have scalar cubes. In addition, a translation with a gauge lift preserving this fixed connection would preserve every based winding loop, since abelian loop values are gauge invariant. The two winding functions in each plane force both components of any such displacement to vanish modulo three. The shifts here act as covariant transport in the Wilson kernel. Using a Heisenberg action as a symmetry of a chiral kernel would require generators preserving that kernel.

## Divisibility and sharpness

Let $F=\mathbb C$ or $\mathbb Q(\zeta)$. Suppose $X_1,Y_1,X_2,Y_2$ are invertible linear maps on a nonzero finite-dimensional $F$-space, with $X_iY_i=\zeta Y_iX_i$ and every cross-pair commutator trivial. Extend scalars to an algebraic closure, which leaves dimension unchanged. The commuting $X_1,X_2$ give a direct sum of simultaneous generalized eigenspaces $V_{\lambda,\mu}$. Indeed, first decompose for $X_1$, then for the restriction of $X_2$ to each summand. The pair relations and invertibility give isomorphisms
$$
 Y_1:V_{\lambda,\mu}\longrightarrow V_{\zeta\lambda,\mu},\qquad
 Y_2:V_{\lambda,\mu}\longrightarrow V_{\lambda,\zeta\mu}.
$$
For example, $(X_1-\zeta\lambda I)^nY_1=\zeta^nY_1(X_1-\lambda I)^n$, and $Y_1$ commutes with $X_2$. Both eigenvalues are nonzero. Primitivity makes all $9^2$ pairs in each orbit distinct, and their spaces have the same dimension. Summation over the orbits gives $81\mid\dim_F V$. The proof also applies to different primitive ninth roots in the two planes. Invertibility suffices for this argument. For finite Weyl pairs with $X_i^9=Y_i^9=I$, choose a basis of $V_{1,1}$ and apply $Y_1^jY_2^k$ to each basis vector. This exhibits the direct sum of the usual $81$-dimensional clock-and-shift modules for the fixed central character. Cross-pair commutation is essential to the two independent eigenvalue moves. [Earlier single order-three Heisenberg pair][heis]

For the sharp model over $K=\mathbb Q[t]/(t^6+t^3+1)$, take the exact shifts above on $K^{(\mathbb Z/3)^4}$, with $\zeta$ represented by $t$. The cyclotomic polynomial is irreducible by Eisenstein at $3$ after substituting $t\mapsto t+1$. Its roots have order nine. In the embedding $t\mapsto e^{2\pi i/9}$, the monomial shifts are unitary. Let $f_0(x)=\mathbf 1_{\{x_2=x_4=0\}}$. The first and third generators fix $f_0$. The vectors $f_{j,k}=T_2^jT_4^k f_0$ for $0\le j,k<9$ are nonzero with $T_1,T_3$ eigenvalues $(\zeta^j,\zeta^k)$. They form a basis of the actual coordinate space, with $T_2 f_{j,k}=f_{j+1,k}$ and $T_4 f_{j,k}=f_{j,k+1}$ cyclically. Hence the standard clock-and-shift matrices in this basis implement the original seam-bearing covariant shifts.

For a rational linear model, represent the central phase by multiplication by $t$ on the six rational coordinates of $K$. In the basis $1,t,\ldots,t^5$, replace $t^{6+r}$ by $-t^r-t^{r+3}$ for $0\le r\le2$, with exponents first reduced modulo nine. Each shift then has integer matrix entries on $486$ rational coordinates. This rational dimension is sharp for a common commuting central operator $Z$ with $\Phi_9(Z)=0$. Such a $Z$ gives the rational space a $K$-vector space structure, so the same proof forces $6\cdot81$ to divide the rational dimension.

## Shell application and the order-three control

The grounded Laplacian $B$ is formed from the original nineteen-point shell by deleting the pole $(17,17,17)$ and retaining the original degrees. The corrected finite actual-zero readout supplies the three retained windows $11/1,17/1,19/1$. For each selected $p$, $E_p=\ker(B-pI)$ has dimension three. Its coordinate three-cycle fixed line has an integer generator $u_p$. The generators are mutually orthogonal with squared norms $6,6,90$, and the mass is $M=2P-I$ for $P=\sum_p u_pu_p^{\mathsf T}/\|u_p\|^2$. The replay reconstructs these shell dimensions and this projector by rational elimination from the pinned geometry and fixed-line data. The zero selection and Wilson spectral intervals use their upstream certificates. [Actual-zero selection][zeros] · [Rational mass][mass] · [Mod-37 character matching at the prior pin][mod37]

The dimensions $9,18,19$ rule out even allowing all linear shell operators. If an internal action were also required to preserve the rank-three positive mass sector, its restriction there would have to satisfy the same relations. The fixture instead uses $\mathbb C^{81}\otimes\mathbb C^4\otimes\mathbb C^{18}$, with the shifts acting on the first factor and $P$ on the last. The lattice coordinates already supply a representation, and the link variables can act on the shell fibers as scalars. The earlier index $-3$ is for this prescribed Wilson–overlap background. The index pertains to the overlap operator on the combined space. [Finite index proof][flux]

On nine states $e_{j,k}$, $j,k\in\mathbb Z/3$, let $X_1,X_2$ multiply by $\omega^j,\omega^k$, and let $Y_1,Y_2$ increment $j,k$, respectively, with $\omega=\zeta^3$. These are two order-three clock pairs, and the same proof with orbit length three gives the sharp divisor nine. They can be transported to the active space by a choice of basis. Their central phase $\omega$ would give $k_{12}=k_{34}=3$ for constant plaquettes with unit charge on the original $3^4$ grid. Cubing the links of the original fixture gives this phase, interpreted either as those new unit-charge fluxes or as the charge-three transport on the existing background. Cubing both shift operators of one original pair instead gives commuting winding loops. The earlier connection-preserving three-torsion lift came from an actual Chern connection in a different compact geometry. Its single pair has phase $e^{2\pi i n/9}=\omega^{n/3}$ under $3\mid k,n$ and curvature invariance. At its $(k,m,n)=(3,8,3)$ witness the order-three pair acts on a three-dimensional chiral kernel. The mod-37 character match at the given prior pin is also conditional and uses three-cycle characters. [Three-torsion conditions and witness][heis] · [Mod-37 lift][mod37]

## Common-action scope

This tests a specific route in question 2, in which a single invariant internal shell space would implement both exact one-site pairs of the fixed external unit-flux background. A derivation from the original microscopic action still needs the lattice or other carrier of charge-one transport, the connection and its dynamical flux selection, the coupling to the arithmetic mass sector, and a gauge-covariant Weyl measure with the required representation-by-representation multiplicities and anomaly checks. Those requirements also apply if the shifts emerge on a combined space. The bound leaves the original four questions open. Gauge and Higgs matching, Yukawa and proton selection, and the Lorentzian gravity and vacuum normalization require their own common-action derivations. [Original four questions][four]

## Exact replay

Place the replay program, its JSON certificate, and the three small pinned inputs in one directory. Run with Python 3.12 and its standard library. The checker reads the original geometry and the two original pure shift functions. It verifies 486 oriented plaquettes, winding holonomies, both Weyl relations and all four cross-pair relations, the 81-vector joint eigenbasis, and 2,916 relation checks on rational matrix columns. It also verifies the order-three clocks and the cubed-link control. [Program](ch39-unit-flux-translation-rank.py) · [Expected JSON](ch39-unit-flux-translation-rank.json) · [Shell geometry][shell-raw] · [Arithmetic input][mass-raw] · [Shift source][flux-raw]

~~~sh
python3 -ISB ch39-unit-flux-translation-rank.py > replayed.json &&
diff -u ch39-unit-flux-translation-rank.json replayed.json
~~~

[flux]: https://github.com/the-omega-institute/trureturing-experiments/blob/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.md
[heis]: https://github.com/the-omega-institute/trureturing-experiments/blob/68fa4bce2914f1ea2a8ac89e7cb3f8faca70815b/experiments/ch39-omega-research/replay/ch39-finite-heisenberg-three-mode.md
[mod37]: https://github.com/the-omega-institute/trureturing-experiments/blob/68fa4bce2914f1ea2a8ac89e7cb3f8faca70815b/experiments/ch39-omega-research/replay/ch39-prime37-regular.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/replay/ch39-grounded-shell-prime-transitions.md
[mass]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md
[four]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[shell-raw]: https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[mass-raw]: https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json
[flux-raw]: https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.py
