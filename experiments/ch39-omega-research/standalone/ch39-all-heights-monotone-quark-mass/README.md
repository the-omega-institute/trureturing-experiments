# All-height obstruction for positive monotone quark mass readouts

For the fixed 19-point magnetic shell and charges $q_u=-4,\ q_d=2$, both the three arithmetic Gram sources and the three principal ray sites give the ascending order
$$
d_1<u_1<u_2<d_2<d_3<u_3
$$
at every real height, including every positive ordinate of a nontrivial Riemann zeta zero. The order and the measured hierarchy exclude a common positive nondecreasing or nonincreasing function of the compressed operators, even with arbitrary independent positive sector factors. The evidence is a written proof with 256-bit Arb interval and exact rational certificates. This extends the first-zero result for the two spatial compressions. [First-zero proof](https://github.com/the-omega-institute/trureturing-experiments/blob/1f0edf1e6e1d5178197989b53aa837c555e2d90a/experiments/ch39-omega-research/replay/ch39-first-zero-monotone-quark-mass.md)

## Four-site restriction

Use the pinned 135-edge graph on the nonnegative integer solutions of $x_1^2+x_2^2+x_3^2=867$, keeping edges of squared chord length at most 804. Write $P$ for the coordinate isometry from the four sites below into the full shell. The first site on each ray is the nearest site to the pole on that ray, selected by the equality of the other two coordinates and the ratio bound between the larger and smaller coordinates. The order of the ray sites corresponds to the first, second and third axes. [Shell geometry and clock support](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py#L7-L33) · [Ray rule and charged Laplacian](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-three-ray-chiral-boundary.py#L13-L43)

| Role | Zero-based site | Coordinates |
| --- | ---: | --- |
| Pole | 14 | $(17,17,17)$ |
| First ray | 8 | $(23,13,13)$ |
| Second ray | 7 | $(13,23,13)$ |
| Third ray | 6 | $(13,13,23)$ |

All six internal edges occur. The three pole-to-ray spokes have squared chord length 68 and unit phase. The three edges between ray sites have squared chord length 200 and carry the fixed geometric link. The two height-dependent clocks act only at squared chord lengths 724 and 804. A magnetic edge contributes its real weight to each endpoint degree, independently of its phase. Each retained site has unweighted degree 18 in the full graph. [Shell link formula](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py#L14-L33)

The softened spokes have endpoints 0, 3 and 4 opposite the pole, at $(1,5,29),(5,29,1),(29,1,5)$. Each loses the weight
$$
\delta(h)=\frac{23}{25}\frac{2^{-20}}{h^2+1823/60},
\qquad
0\leq\delta\leq\delta_{\max}=\frac{69}{2389442560}<3\cdot10^{-8}.
$$
Here $1823/60=1/4+30+2/15$. For the bound we include the limiting value $\delta=0$. Each softened neutral spoke restricts to the pole basis vector $e_0$, so subtracting its weighted incidence outer product changes only the pole degree. With $B_q$ the unsoftened four-site block,
$$
P^*H_q(h)P=B_q-3\delta(h)e_0e_0^*.
$$
The unsoftened block has diagonal 18, pole-to-ray entries $-1$ and ray-to-ray entries given by the negatives of the charged geometric links. For an edge $i<j$ the geometric link is the unit normalization of
$$
867\bigl(867+p\cdot x_i+x_i\cdot x_j+x_j\cdot p\bigr)
-i\sqrt{867}\det(p,x_i,x_j)
$$
with the pinned factor $-1$ at squared length 200. Here $p$ is the pole and $x_i,x_j$ are the site coordinates. The $q$-th power, with conjugate orientation in the reverse entry, gives the charged link. [Soft spoke orbit](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-neutral-clock-star-threshold.py#L8-L14) · [Exact height offset](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-high-zero-planck-window.py#L8-L13)

## Uniform spectral bounds

For the Gram projection, let $G=LL^{\mathsf T}$ be the original real four-source Gram matrix and use its Cholesky factor with positive diagonal. The source $g_j$ has coordinates $L_{ji}$ in the four-site basis. Use an isometry $E$ onto the span of $g_1,g_2,g_3$, with indices starting at zero. For the principal ray projection use the isometry $E=[e_1,e_2,e_3]$. In both cases
$$
A_q(h)=E^*P^*H_q(h)PE.
$$
The Gram certificate covers the full six-dimensional product of 96-bit dyadic input bins with unit diagonal. A Taylor-series calculation for the Riemann $\xi$ function also verifies that its six arithmetic entries lie inside the bins. [Gram bins](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-finite-rh-pivot-mass.py#L5-L16) · [Arithmetic calibration](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-finite-rh-pivot-calibration.py#L9-L20) · [Original Gram projection](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-three-gram-source-flavor.py#L17-L30)

For the unsoftened reference $A_q^{(0)}=E^*B_qE$, use $F=[g_1,g_2,g_3]$ or $F=[e_1,e_2,e_3]$. The replay checks positive Cholesky pivots, then strict opposite signs at the two endpoints of each rational bracket for
$$
\det\bigl(F^*B_q F-xF^*F\bigr).
$$
This real cubic has the eigenvalues of $A_q^{(0)}$ as roots because $F$ has full column rank. Each of the three disjoint brackets per charge contains one root by continuity. Ordering all six brackets gives the claimed order for both projections, eigenvalues above 15 and the strict adjacent gap floors below. [Exact decimal brackets and output](replay-output.json)

The Gram perturbation is negative semidefinite with norm $3\delta\|E^*e_0\|^2\leq3\delta$. Weyl's inequalities give the one-sided bounds
$$
\lambda_j(A_q^{(0)})-3\delta\ \leq\ \lambda_j(A_q(h))\ \leq\ \lambda_j(A_q^{(0)}).
$$
Thus each ordered gap, including cross-charge gaps, loses at most $3\delta$. For the ray projection the perturbation vanishes, since $E^*e_0=0$.

| Projection and softening | Lower bound on all five adjacent gaps |
| --- | ---: |
| Gram at $\delta=0$ | $0.000859$ |
| Gram on the full native range $0\leq\delta\leq\delta_{\max}$ | $0.0008589$ |
| Gram on the larger interval $0\leq\delta\leq1/4096$ | $0.000126$ |
| Principal rays on both ranges | $0.00367$ |

All bounds in the table are strict. The entire native height law, including $h=0$, lies in the smaller range. The extension to $1/4096$ changes only the weight loss on the three designated spokes. The proof allows arbitrary unit clock phases on the designated long edges and uses no enumeration, zero spacing bound or Riemann hypothesis input. [Replay](replay.py)

## Flavor consequence

Take the charge convention $q=6Y$ for $u^c$ and $d^c$. The targets are positive running Standard Model Yukawa eigenvalues at $1\,\mathrm{TeV}$ in the $\overline{\mathrm{MS}}$ scheme. The comparison uses the full Cartesian product of the printed marginal intervals with exact decimal endpoints. A common positive conversion to mass units cancels in the ratios. [Antusch, Hinze and Saad, *Updated Running Quark and Lepton Parameters at Various Scales*, Table 2](https://arxiv.org/html/2510.01312v2#Sx1.T2)

| Flavor | Central value and printed error | Closed interval |
| --- | ---: | ---: |
| $u$ | $0.00000615\pm0.00000014$ | $[0.00000601,0.00000629]$ |
| $c$ | $0.00311\pm0.00005$ | $[0.00306,0.00316]$ |
| $t$ | $0.8616\pm0.0043$ | $[0.8573,0.8659]$ |
| $d$ | $0.0000135\pm0.0000002$ | $[0.0000133,0.0000137]$ |
| $s$ | $0.000268\pm0.000003$ | $[0.000265,0.000271]$ |
| $b$ | $0.01401\pm0.00009$ | $[0.01392,0.01410]$ |

Suppose the ordered targets are the eigenvalues of $C_u f(A_{-4})$ and $C_d f(A_{2})$, with $C_u,C_d>0$ independent and $f$ positive and common on the six nodes. For nondecreasing $f$, the mass ranks follow the eigenvalue ranks. Positivity and $d_1<u_1<u_2<d_2$ give
$$
\frac{y_c}{y_u}=\frac{f(u_2)}{f(u_1)}
\leq\frac{f(d_2)}{f(d_1)}=\frac{y_s}{y_d}.
$$
The input bounds yield $y_c/y_u\geq306000/629>486$ and $y_s/y_d\leq2710/133<21$.

For nonincreasing $f$, the mass ranks reverse, so the same nesting gives
$$
\frac{y_t}{y_c}=\frac{f(u_1)}{f(u_2)}
\leq\frac{f(d_1)}{f(d_2)}=\frac{y_b}{y_s}.
$$
The input bounds yield $y_t/y_c\geq42865/158>271$ and $y_b/y_s\leq2820/53<54$. These comparisons include monotone functions with plateaux. For a positive squared-mass law, taking the square root preserves monotonicity and absorbs the square root of the sector factor.

The obstruction concerns the six quark masses in Question 3 and applies to functional calculus after the specified spatial compression. Applying $f$ to the full shell before compression, or using the full-shell spectral cut below 9, requires separate arguments. CKM and CP predictions and proton stability remain separate in Question 3. Questions 1, 2 and 4 still require gauge and Higgs matching, an interacting four-dimensional chiral construction, and gravitational and cosmological calibration. A derivation of all four from one microscopic action without post-hoc fitting remains open. [Original questions](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/en/README.md)

## Replay

Save only [replay.py](replay.py) and run with Python 3.10 or later and python-flint 0.9.0. With the dependency installed, the replay runs offline and prints [the certificate](replay-output.json). The certified arithmetic is finite for every height because the clock phases disappear from the restricted block and the Weyl bound controls the only varying entry.

~~~sh
python3 -m pip install python-flint==0.9.0
python3 -B replay.py
~~~
