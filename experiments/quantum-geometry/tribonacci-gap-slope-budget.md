# A square-summable budget for first-order Tribonacci gap widths

This is a supplementary derivation for the actual hopping family in [the near-uniform limit note](tribonacci-periodic-limit-gaps.md), originally archived at commit [fbe3b6bb9edde4b40f90001464642b159397b957](https://github.com/the-omega-institute/trureturing-experiments/blob/fbe3b6bb9edde4b40f90001464642b159397b957/experiments/quantum-geometry/tribonacci-periodic-limit-gaps.md). It uses its Theorem 1(iv) and Sections 1 and 2.2, rather than a geometrical diffraction identification or a generic gap-opening theorem.

## Statement

Let $t=\beta^{-1}$, where $t+t^2+t^3=1$, and retain the fixed word $W$, the weights $k=(2,1,0)$, and $e(u)=e^{2\pi i u}$ of the original note. The label set is the set of fractional parts $\nu_{a,b}=\{at+bt^2\}$ for $(a,b)\in\mathbb Z^2\setminus\{(0,0)\}$. Distinct pairs give distinct nonzero labels, and no label is $1/2$. Define $g_\nu(\rho)$ as the width of the unique bulk gap with IDS $\nu$, or zero if that gap is absent. By Theorem 1(iv), for each fixed label,
$$
s_\nu=\lim_{\rho\uparrow1}\frac{g_\nu(\rho)}{1-\rho}
=4|\widehat c(\nu)|,\qquad
\widehat c(\nu)=\lim_{N\to\infty}\frac1N\sum_{j<N} k(W_j)e(\nu j).
$$

**Proposition (global slope budget and density decay; derivation).**
$$
\sum_{\nu}s_\nu^2\le B,\qquad B=16(6t+t^2-3).
$$
For one representative of each mirror pair $\{\nu,1-\nu\}$, the sum of squared slopes is at most $B/2$. In particular, at most $\lfloor B/\eta^2\rfloor$ labels have $s_\nu\ge\eta$, for every $\eta>0$. More strongly, for every fixed $\varepsilon>0$,
$$
\#\{(a,b)\ne(0,0): |a|,|b|\le R,\ s_{\nu_{a,b}}\ge \varepsilon/R\}=o(R^2)
\quad(R\to\infty,\ R\in\mathbb N).
$$
Thus the slopes of density-one many labels are nonzero (by the earlier Theorem 6), but $R s_\nu$ converges to zero in density in the expanding label boxes. The latter means convergence in proportion of labels in each box, not uniform convergence over that box.

## Proof

The original note gives letter frequencies $(t,t^2,t^3)$ and the Cesàro limits for every label. Set $\mu=2t+t^2$, $y_j=k(W_j)-\mu$, and $E_\nu(j)=e(-\nu j)$. Write
$$
\langle u,v\rangle_N=\frac1N\sum_{j<N}u_j\overline{v_j}.
$$
The geometric-series identity gives $\lim_N\langle E_\nu,E_\lambda\rangle_N=\mathbf1_{\nu=\lambda}$ for any two labels, and $\lim_N N^{-1}\sum_{j<N} e(\nu j)=0$ for each label. In particular $\lim_N\langle y,E_\nu\rangle_N=\widehat c(\nu)$.

For any finite set $F$ of labels, expand the nonnegative residual energy
$$
0\le \frac1N\sum_{j<N}\left|y_j-\sum_{\nu\in F}\widehat c(\nu) E_\nu(j)\right|^2.
$$
Taking the limit for this *fixed* finite set and applying the Gram limits yields
$$
0\le 4t+t^2-(2t+t^2)^2-\sum_{\nu\in F}|\widehat c(\nu)|^2 .
$$
Indeed the first three terms are the mean squared centered letter weight. From $t^3=1-t-t^2$ and $t^4=2t-1$ one gets $(2t+t^2)^2=3-2t$, so the variance equals $6t+t^2-3$. Taking the supremum over finite sets proves the square budget after multiplication by 16. This is Bessel's inequality proved directly for the literal fixed word. It applies without change to general real letter weights $w$, with the right-hand side for $\sum|\widehat c_w|^2$ equal to
$$
\sum_{i} f_i w_i^2-(\sum_i f_i w_i)^2
= \sum_{i<j}f_i f_j(w_i-w_j)^2,\qquad f=(t,t^2,t^3),
$$
provided the corresponding coefficient limits exist (as in the earlier note). Only the actual weights $(2,1,0)$ have been used in the gap-width theorem here.

The coefficients of mirror labels are conjugates because the bond weights are real. Since labels have no fixed point under reflection, the half-budget follows. If $m$ slopes are at least $\eta>0$, their squares contribute at least $m\eta^2$ to the budget, proving the count (and similarly for mirror representatives).

For the density assertion, fix $\delta>0$. Square summability gives a finite set $F$ with $\sum_{\nu\notin F}s_\nu^2<\delta$. Among labels outside $F$ inside the $R$-box, each selected slope contributes at least $\varepsilon^2/R^2$; thus there are at most $\delta R^2/\varepsilon^2$ such labels. The total count is at most $|F|+\delta R^2/\varepsilon^2$. Divide by $R^2$, let $R$ tend to infinity, and then let $\delta$ tend to zero. This proves the result. The label box has $(2R+1)^2-1$ elements, hence the stated density interpretation.

## Consequences and boundary

Theorem 3 of the original note exhibits infinitely many nonzero slopes. The square budget therefore rules out a common positive lower bound on the first-order width coefficient even when restricted to those opening labels. In contrast, the density-one statement of Theorem 6 controls the number of exact zeros. These statements are compatible: nonzero gaps may have very small slopes.

The bound concerns fixed-label first-order widths, followed by a sum over labels. It neither interchanges the infinite sum with the limit in $\rho$, nor bounds the total finite-$\rho$ widths; it does not prove that every label is nonzero, or refute a uniform threshold for gap existence. No Parseval equality is asserted; a spectral-completeness identification for the literal symbolic fixed word would be needed for that upgrade. This is a written derivation, independently checked against the actual source theorem, not a Lean formalization or a claim of priority for Bessel's inequality.
