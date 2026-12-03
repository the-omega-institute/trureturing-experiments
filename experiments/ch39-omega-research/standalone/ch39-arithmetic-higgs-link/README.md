# Charge-covariant Higgs difference on the grounded arithmetic families

The fixed rank-three sector of the four-dimensional Wilson construction gives a finite test of a proposed chirality-changing vertex. With the native abelian connection and the common left current, the vertex has three distinct nonzero singular values per sector throughout each of the two pinned zero boxes. It gives nonzero signed CP violation with the opposite sign to the 1 TeV Standard Model comparison. For every real height, the middle mass exceeds one quarter of the heaviest in both sectors. The observed ratios are about $0.00361$ and $0.0191$. Independent positive scales for the two sectors leave this obstruction intact.

## Charged Laplacians and the Higgs link

The shell consists of the 19 nonnegative integer triples of squared norm $R=867$, with an edge for squared chord length $d\le804$ and pole $p=(17,17,17)$. Start from the full magnetic Laplacian with diagonal entries $\sum_j w_{ij}$ and off-diagonal entries $-w_{ij}U_{ij}^q$. The three spokes from $p$ to the cyclic orbit of $(1,5,29)$ have weight $1-\delta$, where $\delta=(23/25)2^{-20}/(h^2+1823/60)$. The other 132 edges have weight one. Delete the pole row and column to form the principal submatrix $H_q$ on the 18 live sites. The diagonal entries still count the spokes. [Native weight law and two clocks at ab1b74d6][native]

For matrix row $x$ and column $y$, use the original ascending native address $(x,y)$ and conjugate when reversing it. Define $\operatorname{unit}(z)=z/|z|$. The native charge-one gain on the ascending entry is

$$
 U_{xy}=
 (-1)^{[d=200]}\operatorname{unit}
 \left(R+p\cdot x+x\cdot y+y\cdot p-i\,\det(p,x,y)/\sqrt R\right)
 \begin{cases}
  e^{ih(\theta_d-\theta_{244})}, & d=724,804,\\
  1, & \text{otherwise},
 \end{cases}
 \qquad \theta_d=\arccos(1-d/1734).
$$

The native order starts with the sorted permutations of $(1,5,29)$, then those of $(13,13,23)$, then the remaining sites in lexicographic order. The 12 clock edges go from the outer orbit to the inner orbit in this address convention. A matrix transports a vector from its column fiber to its row fiber. All 18 spokes have $U_{ip}=1$ in this gauge. The explicit $U_{xy}$ equals $-H_{1,xy}/w_{xy}$ for live edges. Use the signed even or odd integer power of this charge-one gain, including the conjugate for negative charges. The normalized Berry numerator and the exact primitive integer pair implementation give the same phase, including the six negative branches at squared chord length 200. For example, on the oriented ray entry $(8,7)$ the geometric gain is $(-99+i\sqrt3)/\sqrt{9804}$. A principal square root of the squared gain on this edge would give its negative. Even-charge data alone lose these signs. The published charge-one gains fix the abelian lift for this test. [Original charge-one transport][charge-one] · [Exact signed Berry pairs][pairs] · [Charged Laplacian with unit spokes][charged]

Use the pole-star prescription $S_q=\operatorname{diag}(U_{ip}^q)$, the unitary map from 18 copies of the pole fiber to the live fibers. Its value in the native gauge is $I_{18}$. A change of site frames acts as $S_q'=G_qS_qg_{q,p}^\dagger$ with $H_q'=G_qH_qG_q^\dagger$. Give the pole Higgs component $v_R$ the law $v_R'=g_{1,p}v_Rg_{q_R,p}^\dagger$. Then $\Phi_R=S_1v_RS_{q_R}^\dagger$ and $H_1\Phi_R-\Phi_RH_{q_R}$ both transform with $G_1$ on the left and $G_{q_R}^\dagger$ on the right. Fix $v_R=1$ in the pole frame. The quadratic mass block pairs this map with its adjoint in the reverse chirality block. The replay also checks the compressed difference in site gauges with nonidentity spoke matrices. [Pole-star construction at 329ee86c][star]

The convention is $Q_{\rm em}=T_3+Y$, $q=6Y$. The physical right-handed color triplets have $Y(u_R)=2/3$, $Y(d_R)=-1/3$, so $(q_L,q_{uR},q_{dR})=(1,4,-2)$. The left-handed charge-conjugate fields carry $(-4,2)$. With a Higgs doublet of $Y=1/2$, the gauge contractions are $\bar Q_L\widetilde H u_R$, with $q(\widetilde H)=-3$, and $\bar Q_L H d_R$, with $q(H)=+3$. Both satisfy $q_H=1-q_R$. In the standard neutral orientation $\langle H\rangle=(0,v/\sqrt2)^{\mathsf T}$ and $\langle\widetilde H\rangle=(v/\sqrt2,0)^{\mathsf T}$ with $v\simeq246.22\ \mathrm{GeV}$. This replay sets the corresponding component to one and suppresses $v/\sqrt2$ and any overall positive sector factors. Scalar charge covariance tests the abelian part of those contractions. The weak doublet and singlets, color representations and spin-chirality projectors are separate data of an electroweak Weyl construction. [Physical and conjugate hypercharges][hypercharge] · [Standard Model electroweak and Higgs conventions][ew]

## Fixed families and closed form

The neutral grounded Laplacian $B$ uses the full unweighted degrees. Evaluate $E=(u_{11}/\sqrt6,u_{17}/\sqrt6,u_{19}/\sqrt{90})$ in the pinned site order and signs. Each integer vector generates the coordinate-three-cycle fixed line at its indicated eigenvalue of $B$. Thus $E^\dagger E=I$ and $EE^\dagger=P$ for the exact arithmetic mass projection of the free Wilson construction. Each charged embedding has the form $S_qE$. Compressing the chirality-changing vertex gives

$$
 K_q=E^\dagger(S_1^\dagger H_1S_1-S_q^\dagger H_qS_q)E,\qquad q=4,-2.
$$

This uses the native charged shell Laplacians, whose loops can have curvature. The star-dressed copies $S_qBS_q^\dagger$ alone would give zero in this difference. [Prime selection and Wilson kernel at c2391d01][arithmetic] · [Exact integer generators][vectors]

In the pole frame the weighted degrees cancel. This includes the three diagonal shifts from the softened spokes, so the result is independent of the deficit for all $h$. To give the closed form, let $F_q$ be the constant $3\times3$ matrix obtained by summing $-T(a,b)^q E_{i,\cdot}^{\mathsf T}E_{j,\cdot}$ over live directed edges without a clock factor. Here $(a,b)$ is the signed primitive numerator of the geometric gain and

$$
 T(a,b)=\frac{a+i\sqrt3 b}{\sqrt{a^2+3b^2}} .
$$

Put $C_q=F_1-F_q$, $X_d=e^{ih(\theta_d-\theta_{244})}$, $t_{724}=T(30,1)$ and $t_{804}=T(69,-2)$. The entries are those of $C_q$ except for

$$
\begin{aligned}
 (K_q)_{13} &=(C_q)_{13}
 + i\frac{30}{\sqrt{540}}\sum_{d=724,804}
    [\operatorname{Im}(t_d)X_d-\operatorname{Im}(t_d^q)X_d^q],\\
 (K_q)_{33} &=(C_q)_{33}
 +\frac23\sum_{d=724,804}
    [\operatorname{Re}(t_d)\operatorname{Re}(X_d)-
     \operatorname{Re}(t_d^q)\operatorname{Re}(X_d^q)] .
\end{aligned}
$$

The $(3,1)$ entry is the conjugate of $(1,3)$. In each clock class, three ascending edges connect the row $(1,0,1)$ of the unnormalized family vectors to $(0,0,-5)$ with geometric gain $t_d$, and three connect $(-1,0,1)$ to $(0,0,-5)$ with gain $\bar t_d$. Summing these six edges and their reverses gives the displayed coefficients.

Write $K_q=\begin{pmatrix}a&b&z\\b&d&w\\\bar z&\bar w&c\end{pmatrix}$ with real $a,b,c,d$. The eigenvalues are the roots of

$$
 (a-\lambda)(d-\lambda)(c-\lambda)
 -(a-\lambda)|w|^2-(d-\lambda)|z|^2-(c-\lambda)b^2+2b\operatorname{Re}(w\bar z).
$$

The geometry and the pinned frame fix every coefficient. Both sectors use the same left isometry.

## Real-height spectra and symmetry

The coefficient triangle bounds in the replay give $c>0.8$, $d<-1.99$, and all signed eigenvalues in $(-2.1,7)$ by Gershgorin's theorem. On the principal $(1,3)$ block the lower Gershgorin bound exceeds $-0.8$. On the $(1,2)$ block the upper bound is below $0.02$. Interlacing and the Rayleigh quotients of the second and third coordinate vectors therefore give

$$
 -2.1<\lambda_-<-1.99,\qquad -0.8<\lambda_0<0.02,\qquad 0.8<\lambda_+<7 .
$$

The bounds also hold with independently chosen unit clock phases. For ordered singular values $\sigma_i$ the lightest is $\sigma_1=|\lambda_0|$ and the other two are $|\lambda_-|$ and $\lambda_+$ in increasing order. Hence $\sigma_2/\sigma_3>\min(1.99/7,0.8/2.1)>1/4$. The signed eigenvalues are simple for every height. The only possible singular-value degeneracy is $\lambda_+=-\lambda_-$. In each sector the replay verifies $\lambda_0>0$ and $\lambda_++\lambda_->0$ at $h=0$, with both signs reversed at $h=7$. Continuity gives at least one massless point and at least one equality of the two heavier singular values in $(0,7)$ in each sector. These are real-height statements.

All three families carry the trivial $C_3$ character, so the rotation puts them in the same symmetry block. The coordinate exchange $x\leftrightarrow y$ on sites acts on the family frame by $D=\operatorname{diag}(-1,-1,1)$. It conjugates the geometric gains while preserving the directed clock exponents. Although it interchanges the softened and unsoftened outer spokes, their degree contribution has canceled. Thus $K_q(-h)=D\,\overline{K_q(h)}D$ for both sectors. At $h=0$, or at real values of both clock phases on the two-clock torus, the same conjugation fixes $K_q$, giving a simultaneous real basis and $J=0$ when the masses are nondegenerate. At reflected heights the moduli agree and the signed $J$ reverses. The nonzero box enclosures below exclude a CP-vanishing symmetry for all heights.

## Actual zeros and common-source mixing

Use the fixed ordinal boxes $2{,}852{,}211{,}511$ and $766{,}838{,}725{,}799$ from the published five-return census. Arb evaluates $\zeta$ zero ordinates by index and verifies strict containment in each of the original dyadic isolation intervals. The replay encloses the matrix observables on the entire two intervals. It also evaluates the first positive zero as a comparison at low height. The empirical column uses 1 TeV $\overline{\mathrm{MS}}$ central values and marginal $1\sigma$ intervals from Table 2 with 2022 PDG input. Quark ratios use the Yukawa entries at this common scale. For the CKM comparison, the replay uses the sine of each tabulated angle and propagates the angle and phase intervals to all nine moduli. [Counted zero boxes at ff96ff0f][boxes] · [Antusch, Hinze and Saad, Table 2][flavor-data]

| Input | $m_u/m_t$ | $m_c/m_t$ | $m_d/m_b$ | $m_s/m_b$ |
| --- | ---: | ---: | ---: | ---: |
| 1 | 0.00828550 | 0.422991 | 0.000798223 | 0.530766 |
| 2,852,211,511 | 0.00355545 | 0.563694 | 0.000688418 | 0.600073 |
| 766,838,725,799 | 0.00355559 | 0.563694 | 0.000688381 | 0.600073 |
| 1 TeV reference centers | $7.13881\times10^{-6}$ | 0.00360956 | 0.000963597 | 0.0191292 |

The common weak current in the shell factor is the identity on the shared charge-one left isometry $S_1E$. The left mass Grams are $K_4K_4^\dagger=K_4^2$ and $K_{-2}K_{-2}^\dagger=K_{-2}^2$. Order their eigenvectors by increasing singular mass. Denote their column matrices by $U_{uL},U_{dL}$ and take $V=U_{uL}^\dagger U_{dL}$ with row and column labels $(u,c,t)$ and $(d,s,b)$. With the PDG convention $V_{ub}=s_{13}e^{-i\delta_{\rm CKM}}$, use $J=\operatorname{Im}(V_{ud}V_{cs}\overline{V_{us}V_{cd}})$. The replay evaluates $|V_{ij}|^2=\operatorname{tr}(P_iR_j)$ and $J=\operatorname{Im}\operatorname{tr}(P_1R_1P_2R_2)$ from left spectral projectors $P_i,R_j$. It checks the signed result using $\det[K_4^2,K_{-2}^2]/(2i\Delta_u\Delta_d)$, with $\Delta_u,\Delta_d$ the positive Vandermonde factors of the squared masses. Conjugating the oriented shell phases conjugates $V$ up to rephasings and flips $J$. This test uses the fixed, published charge-one orientation. [PDG CKM parametrization][ckm]

| Input | $s_{12}$ | $s_{23}$ | $s_{13}$ | Signed $J$ |
| --- | ---: | ---: | ---: | ---: |
| 1 | 0.00422911 | 0.0172631 | 0.0663424 | $-3.31659\times10^{-6}$ |
| 2,852,211,511 | 0.00265627 | 0.0192236 | 0.0153763 | $-7.00855\times10^{-7}$ |
| 766,838,725,799 | 0.00265595 | 0.0192236 | 0.0153673 | $-7.00468\times10^{-7}$ |
| 1 TeV reference centers | 0.225094 | 0.0427370 | 0.00376999 | $+3.23\times10^{-5}$ |

Both boxes and the first zero give disjoint intervals from the 1 TeV reference for the four mass ratios and all nine CKM moduli. The certificate gives the six singular values, the lightest-to-middle ratios, the full modulus matrices, independent characteristic-root brackets and signed $J$. [Interval certificate](replay-output.json)

## Evidence and scope

The vertex $H_1\Phi_R-\Phi_RH_{q_R}$ is a dynamical hypothesis added to the arithmetic Wilson family test. Its covariance follows from the star construction. Its selection, the coupling scale, and the identity weak current with canonical chiral kinetic terms would require derivation from the microscopic action. The evidence is a written finite-matrix derivation, exact integer checks for the neutral frame and edge data, and 256-bit Arb enclosures. The result excludes this specific quark mass law in Question 3, even at arbitrary real heights. The finite CP readout uses the fixed abelian orientation and common-current assumption. Lepton and neutrino operators and the $\Delta B$ selection law remain open. The other questions still require gauge thresholds and Higgs normalization, an interacting 4D electroweak Weyl construction with unique three-family selection, and the Lorentzian gravity and vacuum normalization. [Original four questions][questions]

Run offline after installing the sole numerical dependency, using Python 3.10 or later with assertions enabled. The replay prints the interval certificate to standard output.

~~~sh
python3 -m pip install python-flint==0.9.0
python3 -B replay.py | diff -u replay-output.json -
~~~

[native]: https://github.com/the-omega-institute/trureturing-experiments/blob/ab1b74d61c9b273ca38d062d3972a1902b4694a5/experiments/ch39-omega-research/standalone/ch39-first-clock-power/README.md
[charge-one]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py#L17
[pairs]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py#L42
[charged]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-three-ray-chiral-boundary.py#L29
[star]: https://github.com/the-omega-institute/trureturing-experiments/blob/329ee86c82fd7bacc64d12a31bcc58795fdbe12b/experiments/ch39-omega-research/replay/ch39-pole-star-dressing.md
[hypercharge]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s25-axiom-omega-five-tier-deduction-cascade.md#L128
[ew]: https://pdg.lbl.gov/2024/reviews/rpp2024-rev-standard-model.pdf
[arithmetic]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md
[vectors]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json
[boxes]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.json
[flavor-data]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[ckm]: https://pdg.lbl.gov/2024/reviews/rpp2024-rev-ckm-matrix.pdf
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
