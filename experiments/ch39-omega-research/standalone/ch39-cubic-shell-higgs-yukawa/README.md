# A single-orbit cubic Higgs response on the nineteen-site shell

On the fixed oriented Behrend shell, a local Higgs insertion first reaches rank three in a degree-three block polynomial. This holds on the arithmetic flavor lines and on the positive spectral spaces of the directed cube, for each charged sector at five actual Riemann zeta zeros. With canonical free kinetic terms and a direct 1 TeV comparison, all six within-sector mass ratios, three CKM angles, and CKM CP invariants lie outside their benchmark intervals for every tested prescription. The rank upper bounds and the arithmetic-space CP obstruction are algebraic. The rank lower bounds and observable comparisons use outward complex and real balls. [Replay](replay.py) · [Certificate](certificate.json)

## Shell, background and kinetic term

Use the nineteen sites in the published order, squared radius $867$, pole $(17,17,17)$, and 135 unit-weight undirected edges. For an edge $i\to j$, the table gives $(a,b;(u,v))$. Set

$$
 \alpha_d=\arccos(1-d/1734),\qquad
 U_{ij}(\gamma)=
 \frac{u+i\sqrt3 v}{\sqrt{u^2+3v^2}}
 \exp\!\left(i\gamma[a(\alpha_{724}-\alpha_{244})+b(\alpha_{804}-\alpha_{244})]\right).
$$

Set $(H_q)_{ji}=-U_{ij}^q$, with conjugate reverse entry, and $(H_q)_{ii}=\deg(i)$ using the full graph. The matrix sends the source amplitude at $i$ to the destination at $j$. The exponent is $q=6Y$, taken once, with sign. The geometric rotation character is a separate label. In all-left notation the ordered charge pairs are $(1,-4)$ for $Q,u^c$, $(1,2)$ for $Q,d^c$, and $(-3,6)$ for $L,e^c$. The split gauge result uses the physical bridge charges $(-4,1,6)$ for its threshold projection. This experiment takes the shell and charges from those inputs and uses the flavor pencil below. [Oriented shell and locking][geometry] · [Magnetic links][magnetic] · [Split gauge threshold][gauge]

Write $Re_{(x,y,z)}=e_{(y,z,x)}$, $Je_{(x,y,z)}=e_{(y,x,z)}$, $\omega=e^{2\pi i/3}$ and $C=(I+\omega^{-1}R+\omega^{-2}R^2)/3$. The pole is absent from $\operatorname{im}C$, which has dimension six. The arithmetic frame $F$ consists of the normalized $3C(e_0-e_2),3C(e_9-e_{10}),3Ce_6$, in the published zero-based site order. These are the $11,17,19$ lines from the neutral grounded shell. The other prescription takes $E_q$ to be an isometry onto the strict positive space in $\operatorname{im}C$ of

$$
 D_{3,q}=C\bigl(H_q^3-J\overline{H_q^3}J\bigr)C.
$$

All five species give three positive and three negative eigenvalues at each tested zero. The antiunitary $S=J\mathsf K$, with $\mathsf K$ site conjugation, preserves $\operatorname{im}C$. The shell table gives $J\overline{H_q(\gamma)}J=H_q(-\gamma)$, so $S D_{3,q}S^{-1}=-D_{3,q}$ and $S$ exchanges the positive and negative spaces. At $\gamma_1$, the six-mode determinant for $q=1$ lies in $(-1.094595,-1.094594)\times10^{-6}$. [Arithmetic frame and prior zero-window selection][geometry]

The kinetic term used here is $\sum_f\psi_f^\dagger i\bar\sigma^\mu D_\mu\psi_f$ with site metric $I$, in the free momentum expansion with the weak doublet current acting by site identity. For an internal Wilson mass $2P-I$ in the published free overlap kernel, the light symbol on $\operatorname{im}P$ is $i\gamma\cdot p+O(|p|^2)$, with coefficient one, and the complement has $D_-(0)=2I$. Using $P=FF^\dagger$, or choosing the sign of $D_{3,q}$ on the six modes as that Wilson mass and negative sign elsewhere, gives the unit kinetic coefficient at each light pole. This use of the free kernel is a model input. The two members of $Q$ have the same projected frame and retain the same weak current in each calculation. [Free overlap and low-momentum normalization][kinetic]

## Cubic response to a local Higgs source

Fix the locking background and take a real coordinate $h$ along its neutral light Higgs direction. With $x=3Ce_6$, the all-left local map is $B=-5\operatorname{diag}(x)$ in the two quark vertices and the down-type charged-lepton vertex, suppressing the overall coupling and vacuum factors. On the source orbit the locked $Y$ profile is $-5$ and the light Higgs profile is $\bar x$. The down-type vertex uses its conjugate. The second charged profile in the up-type vertex also gives $\bar x$, and $\bar x^2=x$ on the orbit. [Locked vertices][geometry]

On the row dual and column spaces take the Hermitian pencil

$$
 \mathcal H_\gamma(h)=
 \begin{pmatrix}H_{q_L}(\gamma)^T&hB\\ hB^\dagger&H_{q_R}(\gamma)\end{pmatrix}.
$$

Differentiating the cube at $h=0$ yields the upper block

$$
 W_\gamma=(H_{q_L}^T)^2 B+H_{q_L}^T B H_{q_R}+B H_{q_R}^2.
$$

All three placements enter with equal coefficient before projecting to three families or taking singular values. The directed prescription conjugates and applies $J$ on both blocks of the whole cube, then subtracts. Since $J\bar BJ=B$, its derivative is $W_\gamma-W_{-\gamma}$. At fixed frames the directed upper block is exactly $h(W_\gamma-W_{-\gamma})$. The reflected subtraction cancels the $h^3 BB^\dagger B$ term. The undirected readout below uses the derivative at zero. A field-dependent projection would add derivative terms.

Use a basis $U$ of the six modes with columns $\sqrt3 Ce_j$ for one site per rotation orbit, including $e_6$. Then $U^T B U=-5ee^T$ for its coordinate vector $e$. Any single-orbit $\omega$ profile gives rank at most one on the six modes. In these reduced row and column coordinates put $L=H_{q_L}^T$, $T=H_{q_R}$. The undirected derivative $LB+BT$ and any linear combination with $B$ have rank at most two after any compression. For the reflection-fixed source the directed quadratic is $(L-L')B+B(T-T')$, with primes denoting the opposite height. The same bound holds and the directed linear term vanishes. In the undirected cube the available directions are $e,Le,L^2e$ on the left and $e^T,e^TT,e^TT^2$ on the right. The replay encloses positive absolute minors of orders one, two and three for the undirected sequence, and orders two and three for the directed one, in every stated projection. Thus degree three is the minimum for full rank in these tests.

The all-left family coefficient is $Y=E_L^T W E_R$, using $F$ on both ends or the charge-specific positive frames and using the stated forward or directed $W$. The physical Dirac right frame conjugates the all-left right frame, including its rotation character and its charge. In the convention $-\bar q_L M_Dq_R+\mathrm{h.c.}$, $M_D=\bar Y$. The left projectors are those of $\bar Y Y^T$. The first-zero certificate gives the paired Dirac eigenvectors in the earlier $F$ basis on the left and $\bar F$ on the right. It fixes the phase of a left component and gets the right vector by $M_D^\dagger v_L/m$. Right basis rotations leave the left projectors fixed. A common left coordinate change preserves the weak overlap. Independent left coordinate changes require the corresponding change of the weak current. Selecting the positive spaces changes the subspaces themselves.

The identity weak current gives $|V_{ij}|^2=\operatorname{Tr}(P_i^uP_j^d)$ and $J_{\rm CKM}=\Im\operatorname{Tr}(P_uP_dP_cP_s)$, with flavors ordered by mass. The arithmetic space is $S$-invariant because $S$ preserves its separate $\omega$ lines of the real neutral Laplacian. Choose $S$-real coordinates. The two derivatives at opposite heights are conjugate and their difference is purely imaginary. Both left squared-mass matrices are real, giving $J_{\rm CKM}=0$ whenever their spectra are simple. This applies to the directed response of any real polynomial in this pencil on $F$. On the positive spaces $S$ exchanges the computations on the positive and negative spaces, so a nonzero $J_{\rm CKM}$ is possible.

## Readouts at actual zeros

The reference label 35, gauge control label 48,067 and prior gauge and chirality holdout 16,802,803 come from fixed public tests. Their use here is a post-reveal test of the fixed Yukawa formula. Zeros 1 and 2 anchor the low end. The replay checks consecutive full-strip counts at dyadic endpoints and opposite Hardy $Z$ signs, then evaluates at a tighter Arb height enclosure. It isolates the eigenvalues of the Hermitian restrictions, reconstructs spectral projectors by Lagrange interpolation and checks the signs and ranks with outward enclosures. [Reference and control][control] · [Prior holdout][holdout]

At zero 1 the undirected response on $F$ gives singular values $(0.000312998,15.1586,4918.78)$ for up and $(0.000296813,9.25589,4910.87)$ for down, in ascending order and model units. The table gives the directed response on positive spaces. The mass columns give ratios to the heaviest mass of each sector. The angles are in radians. The certificate includes $|V|$, $\delta$, $J_{\rm CKM}$ and all four combinations of projection and response at all five zeros. [Interval readouts](certificate.json)

| Zero index | $u/t$ | $c/t$ | $d/b$ | $s/b$ | $e/\tau$ | $\mu/\tau$ | $(\theta_{12},\theta_{23},\theta_{13})$ | $J_{\rm CKM}$ |
|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 1 | $1.30\times10^{-7}$ | 0.000126 | $1.87\times10^{-8}$ | 0.0000834 | $1.58\times10^{-7}$ | 0.00108 | (0.01212, 0.001839, 0.00003388) | $-5.76\times10^{-11}$ |
| 2 | $1.57\times10^{-7}$ | 0.00285 | $5.66\times10^{-8}$ | 0.000970 | $3.61\times10^{-7}$ | 0.00112 | (0.000671, 0.008841, 0.00002478) | $4.95\times10^{-11}$ |
| 35 | $7.32\times10^{-7}$ | 0.00462 | $2.95\times10^{-7}$ | 0.00335 | $8.68\times10^{-8}$ | 0.000165 | (0.004264, 0.02091, 0.0001223) | $-5.20\times10^{-10}$ |
| 48,067 | $1.19\times10^{-6}$ | 0.00331 | $7.28\times10^{-7}$ | 0.00265 | $1.88\times10^{-6}$ | 0.00205 | (0.001838, 0.004164, 0.00001794) | $1.89\times10^{-11}$ |
| 16,802,803 | $4.95\times10^{-8}$ | 0.000144 | $3.01\times10^{-8}$ | 0.000281 | $3.90\times10^{-7}$ | 0.000494 | (0.01223, 0.003107, 0.00001222) | $-3.91\times10^{-10}$ |

The comparison uses the Standard Model $\overline{\rm MS}$ running Yukawas and CKM parameters at 1 TeV. The printed marginal intervals enter only after computing the matrices. For example, the benchmark has $u/t>6.94\times10^{-6}$ and $0.04233\le\theta_{23}\le0.04317$. Both discrepancies persist under any overall rescaling within a sector. The certificate's intersector ratios $b/t$ and $\tau/t$ assume equal post-locking couplings. The microscopic action still needs to fix the relative coefficients of the gauge completions and supply scale matching or running to identify these tree-level readouts with the 1 TeV parameters. [Antusch, Hinze and Saad, Table 2][data]

## Scope within the four questions

- **Q1.** The test uses a specified locked Higgs ray. The scalar potential, weak scale, Higgs pole mass and gauge matching still need a common microscopic derivation.
- **Q2.** Each charged species has three positive modes in this finite test. The choice of their sign for the internal Wilson regulator is a model input. An interacting four-dimensional chiral operator, consistent Weyl measure and unique three-family index remain to be derived.
- **Q3.** The nonlocal cubic derivative lets one orbit couple all three families. The specific monomial and canonical weak current fail the benchmark in both projections. The microscopic action still has to determine the Higgs kernel and kinetic matching, neutrino masses and mixing, and baryon-violating amplitudes or an all-order selection rule.
- **Q4.** The calculation fixes the shell and the outer free kinetic geometry. The helicity-two limit, $G_N$, and the sign and size of the vacuum term remain open. [Original four questions][questions]

## Replay

Run from a clone of the experiments repository containing the fixed input commits. The replay checks both copies of the shell source against the pinned SHA-256. It was run with Python 3.12.13, python-flint 0.9.0 and FLINT 3.6.0.

~~~sh
python3 -m pip install python-flint==0.9.0
lab=experiments/ch39-omega-research/standalone/ch39-cubic-shell-higgs-yukawa
python3 -B "$lab/replay.py" --repo . | diff - "$lab/certificate.json"
~~~

[geometry]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[magnetic]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/147d16cf5cd8504b153b691644b08d0f0e5a0ef7/experiments/ch39-omega-research/standalone/ch39-prime19-annealed-gauge/README.md
[kinetic]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md
[control]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-free-reference-joint-witness.md
[holdout]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-heldout-16802803-reference-domain.md
[data]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
