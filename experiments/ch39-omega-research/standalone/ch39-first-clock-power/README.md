# First visible clock modes and the quadratic quark spectrum

For each of $q=-4,2$ and each of $X,Y,XY^{-1}$, the least nonnegative power $r$ with nonzero compressed Fourier coefficient in $E^*H_q^rE$ is **2**. Fourier coefficients are taken on the two-clock torus at fixed native spoke weight. The original height law contributes a separate, clock-independent term at $r=1$. The quadratic spectra and mixing below use both actual-zero ordinals in the published five-return doublet with the original weights and Gram frame. [First-power obstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/b3ca6ae5985e46538f0cae2a09a488868bb994e2/experiments/ch39-omega-research/standalone/ch39-all-heights-monotone-quark-mass/README.md)

## Fixed model and phase convention

Use the signed pole gauge with the native site ordering. The retained sites are $S=(p,r_0,r_1,r_2)=(14,8,7,6)$ with coordinates $(17,17,17),(23,13,13),(13,23,13),(13,13,23)$. Write $B_k=(H_q^k)_{S,S}$, taking powers on all 19 sites. Let $P$ embed the four sites into the shell. The four-by-three isometry $F$ spans the arithmetic Cholesky rows $g_1,g_2,g_3$. Use $E=PF$, so $E^*H_q^kE=F^*B_kF$. Write $G=LL^\mathsf T$ for the arithmetic Gram matrix with positive Cholesky diagonal and $g_j=(L_{j0},\ldots,L_{j3})^\mathsf T$. The three pole edges to $0,3,4$ have common weight $1-\delta$, and the other edges have weight one. Freeze $\delta\in[0,1)$ for the Fourier expansion. This includes unit weights at $\delta=0$. [Native Laplacian and rays](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-three-ray-chiral-boundary.py) · [Arithmetic Gram frame](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-three-gram-source-flavor.py)

For $d=724,804$, let $\theta_d=\arccos(1-d/1734)$. Write $X=\exp(iq(\theta_{724}-\theta_{244})\gamma)$ and $Y=\exp(iq(\theta_{804}-\theta_{244})\gamma)$, treating them as independent unit variables when extracting coefficients. The ascending site address uses positive clock exponents. If $(a,b)$ is an oriented primitive phase pair, write $T(a,b)=((a+b\sqrt{-3})/\sqrt{a^2+3b^2})^q$. For the two even charges, $T(a,b)$ belongs to $\mathbb Q(\sqrt{-3})$. Geometric transport includes the published sign on length-200 edges. [Signed integer edge construction](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py) · [Clock convention](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py)

## Exact expansion

The exponent $0$ is the only one in $B_0=I_4$. All 12 clock edges run from one of $0,\ldots,5$ to one of $6,7,8$, so the only exponent in $B_1$ is also $0$. Its pole and ray diagonal entries are $18-3\delta$ and $18$, its pole-to-ray entries are $-1$, and its cyclic forward ray-to-ray entries are $-T(-99,1)$. The reverse entries are conjugates.

The exact $B_2$ entries follow from four representatives. Rotate the ray labels as $8\to7\to6\to8$ and conjugate reversed entries, inverting $X,Y$ in the Laurent polynomial.

| Entry | Full Laurent polynomial |
| --- | --- |
| Pole diagonal | $342-114\delta+12\delta^2$ |
| Ray diagonal | $342$ |
| $14\to8$ | $C_p+[T(30,-1)+(1-\delta)T(30,1)]X+[(1-\delta)T(69,-2)+T(69,2)]Y$ |
| $8\to7$ | $C_r+T(53,-2)(X+X^{-1})+T(122,-3)(Y+Y^{-1})+T(16,1)(XY^{-1}+X^{-1}Y)$ |

The constants in the off-diagonal entries are

$$
\begin{aligned}
 C_p &= -35+3\delta-\delta T(228,-1)
       +2\sum_{(a,b)\in P}\Re T(a,b),\\
 P &= \{(228,1),(99,1),(159,1),(69,1),(123,2),(501,5)\},\\
 C_r &= 1-36T(-99,1)+T(1633,33)+T(793,23)
       +2[T(133,3)+T(271,1)+T(69,-1)+T(419,-11)].
\end{aligned}
$$


To derive the expansion, sum $H_{im}H_{mj}$ over the 19 intermediate sites $m$. A diagonal step has exponent zero and uses the weighted degree. For two off-diagonal steps, the two Laplacian signs multiply to $+1$. Multiply the geometric phase pairs and add the exponents. For $14\to8$, the $X$ paths use $m=2,3$, and the $Y$ paths use $m=0,1$. Of these four, the spokes to $0,3$ are softened. For $8\to7$, the respective intermediates for $X,X^{-1},Y,Y^{-1},XY^{-1},X^{-1}Y$ are $5,3,4,1,0,2$. In particular $8\to0\to7$ yields $T(16,1)XY^{-1}$. The replay enumerates all other paths as well and checks the full coefficients of every entry against the table in $\mathbb Q(\sqrt{-3})[\delta]$.

## Survival in the arithmetic frame

Let $A_X,A_Y,A_{XY^{-1}}$ be the four-site coefficient matrices at the indicated exponents. Since $g_1=(L_{10},L_{11},0,0)^\mathsf T$, the scalar $g_1^*A_Xg_1$ is $L_{10}L_{11}$ times the $X$ coefficient of entry $14\to8$. The reverse entry has only negative exponents, and the two diagonal entries are constant. The same argument gives the $Y$ coefficient. The Gram bins imply $0<L_{10}<1$ and $L_{11}=\sqrt{1-L_{10}^2}>0$. For these two scalar coefficients the real parts, after dividing by $L_{10}L_{11}(2-\delta)$, are as follows. [Exact Gram bins](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-finite-rh-pivot-mass.py)

| Charge | $X$ | $Y$ |
| --- | ---: | ---: |
| $-4$ | $88201/90601$ | $2480497/2531281$ |
| $2$ | $299/301$ | $1583/1591$ |

Therefore $F^*A_XF$ and $F^*A_YF$ are nonzero. The mixed coefficient has zero pole row and column, and its ray block contains the unit coefficient $T(16,1)$. The restrictions of $g_1,g_2,g_3$ to the three rays form an invertible matrix by triangularity and positivity of the Cholesky pivots. Hence the mixed coefficient also survives congruence in the arithmetic span. Adjointness gives survival of the inverse modes. In the uncharged clock variables the exponent pairs are $(0,0),\pm(q,0),\pm(0,q),\pm(q,-q)$. The corresponding six signed height frequencies are distinct. The derivative of $\theta_d$ with respect to $d$ is $1/\sqrt{d(1734-d)}$, strictly decreasing on $[244,804]$. Hence $0<\theta_{804}-\theta_{724}<\theta_{724}-\theta_{244}<\theta_{804}-\theta_{244}$.

For the mixed mode, the $8\to7$ coefficient is $(60937-16192\sqrt{-3})/67081$ at $q=-4$ and $(253+32\sqrt{-3})/259$ at $q=2$. The replay also encloses the squared Frobenius norms of the actual compressed coefficients for the full native deficit range.

| Charge | $X$ | $Y$ | $XY^{-1}$ |
| --- | ---: | ---: | ---: |
| $-4$ | $>10.66$ | $>10.80$ | $>2.27$ |
| $2$ | $>11.04$ | $>11.08$ | $>2.37$ |

## Native height dependence and the actual-zero doublet

The native deficit is $\delta(\gamma)=(23/25)2^{-20}/(\gamma^2+1823/60)$, bounded by $69/2389442560<3\cdot10^{-8}$ for real $\gamma$. The first-moment difference from unit weights is $-3\delta(\gamma)F^*e_pe_p^*F$. It varies with positive height since $e_p^*g_1=L_{10}>0$ and the deficit strictly decreases. As a cross-check on pure clock dependence, at unit weights the first two positive zeta zeros give disjoint intervals for the trace of $E^*H_q^2E$ at each charge. The traces move from $1020.90494677406$ to $1020.84881328527$ for $-4$, and from $1021.77852392823$ to $1021.27009469577$ for $2$. [Pinned deficit and spokes](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/en/appendix-a-transfer-spectrum.md#sec-ou-appa-three-charge-transport)

At the two fixed doublet ordinals the checker evaluates $\gamma$ with FLINT, verifies containment in the census's respective dyadic isolation windows, restores the native deficit, and multiplies the full $19\times19$ Hermitian matrix before taking the four-site block and applying $F$. All sixteen entries of that block also agree by interval evaluation with the exact Laurent expansion. Each eigenvalue has an Arb enclosure and a separate strict dyadic bracket certified by opposite characteristic-determinant signs. The two ordinates were determined by the pre-existing five-return census. [Doublet and counted height intervals](https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.json)

Let $Q_q=E^*H_q^2E$, and assign the ordered eigenvectors of $Q_{-4}$ and $Q_{2}$ to rows $u,c,t$ and columns $d,s,b$. With a common identity current in the specified family space, the mixing matrix is $V=U_{-4}^*U_2$. The code obtains $|V_{ij}|^2=\operatorname{tr}(P_iR_j)$ from the spectral projectors, and $J=\operatorname{Im}\operatorname{tr}(P_1R_1P_2R_2)=\operatorname{Im}(V_{11}V_{22}\overline{V_{12}V_{21}})$. It independently checks $|J|$ against $|\det[Q_{-4},Q_2]|/(2\prod_{i<j}(\lambda_{u,j}-\lambda_{u,i})(\lambda_{d,j}-\lambda_{d,i}))$. Values below are rounded. The certificate gives the full $3\times3$ moduli, eigenvalue brackets and interval radii. [Basis and mixing conventions](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-three-gram-source-flavor.py) · [Interval certificate](replay-output.json)

| Ordinal | Spectrum of $Q_{-4}$ | Spectrum of $Q_2$ |
| --- | --- | --- |
| 2,852,211,511 | $(285.747443890,\ 365.661809672,\ 369.723055216)$ | $(287.408338985,\ 365.948741174,\ 367.934689283)$ |
| 766,838,725,799 | $(285.747464015,\ 365.661795803,\ 369.723051065)$ | $(287.408328163,\ 365.948747548,\ 367.934692707)$ |

| Ordinal | $s_{12}$ | $s_{23}$ | $s_{13}$ | Signed $J$ | Standard phase in radians |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2,852,211,511 | $0.040686249$ | $0.998115568$ | $0.038546337$ | $-4.85269160\cdot10^{-5}$ | $-0.530981013$ |
| 766,838,725,799 | $0.040686286$ | $0.998115552$ | $0.038546336$ | $-4.85262600\cdot10^{-5}$ | $-0.530970008$ |

The projected pair has nonzero $J$ at both ordinals in the stated charge and current convention. All three sines miss the fixed CKM comparison intervals with centers $(0.22501,0.04183,0.003732)$ and half-width $0.000055$ used in the earlier Gram calculation. Every one of the nine mixing moduli exceeds $0.038$ at both heights, which rules out agreement with $|V_{ub}|$ under any row or column relabeling. The within-sector mass ratios $m_{\max}/m_{\min}$ obtained by taking square roots are approximately $1.13749$ for the up sector and $1.13145$ for the down sector at both heights. [Fixed CKM comparison input](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-shell-clock-ckm-blocks.py)

## Quadratic mass bound and physical scope

For this shell law the mass-ratio failure holds at every real height. The magnetic edge energy is $w_{ij}|f_i-U_{ij}f_j|^2$, with $|U_{ij}|=1$ and $0<w_{ij}\leq1$, so $0\le H_q\le 36I$ by the degree bound 18. On the four retained sites each row has three off-diagonal entries of modulus one and the diagonal is at least $18-3\delta$. Thus $E^*H_qE\ge(15-3\delta)I$ by Gershgorin's theorem and compression. The identity

$$
Q_q=(E^*H_qE)^2+E^*H_q(I-EE^*)H_qE
$$

has a positive semidefinite second term. Therefore $(15-3\delta)^2 I\le Q_q\le36^2I$, and the within-sector ratio for masses proportional to $\sqrt{\lambda(Q_q)}$ is at most $36/(15-3\delta)<5/2$ for either sector. The 1 TeV reference intervals give $y_t/y_u>136000$ and $y_b/y_d>1000$. Independent positive sector scales cancel in both comparisons. [Antusch, Hinze and Saad, *Updated Running Quark and Lepton Parameters at Various Scales*, Table 2](https://arxiv.org/html/2510.01312v2#Sx1.T2)

$Q_q=(H_qE)^*(H_qE)$ gives the squared singular values of the projected-to-full-shell map $H_qE$. Calling $Q_q$ a physical left mass Gram would require deriving the family space, kinetic normalization, Higgs-dependent chirality-changing maps and common charged current from the microscopic action. This calculation tests the conditional quadratic law in Question 3. The lepton and neutrino operators and the $\Delta B$ selection rule in that question remain unresolved. The other shared-action obligations are gauge and Higgs matching (Question 1), interacting four-dimensional chirality and unique three-family selection (Question 2), and the Lorentzian spin-two limit, $G_N$ and cosmological-constant normalization (Question 4). All four common-action questions remain open. [Original four questions](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## Replay

The evidence consists of a written finite-shell proof, exact rational path enumeration and a 256-bit Arb check. The standalone checker embeds the pinned Gram bins and the two census windows. Save [replay.py](replay.py) and run with Python 3.10 or later. The full run uses python-flint 0.9.0 and runs offline after dependency installation. The exact part uses the Python standard library only. [Recorded replay output](replay-output.json)

~~~sh
python3 -B replay.py --exact
python3 -m pip install python-flint==0.9.0
python3 -B replay.py
~~~
