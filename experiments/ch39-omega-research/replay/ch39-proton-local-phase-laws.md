# Local interaction marginals certify a global triality symmetry

Let $p$ be a strictly positive density against product Haar measure on the $N$ visible phase angles. Write $\tau\theta=\theta+(2\pi/3)\mathbf 1$, $q=p\circ\tau^{-1}$. Assume the **observed** log density has the form $\log p=c+\sum_{A\in\mathcal H} f_A(\theta_A)$ for a fixed finite collection of subsets, with real bounded potentials. The interaction graph can contain cycles. Then $p=q$ almost everywhere if and only if $p_A=q_A$ on each listed subset. Every marginal can be tested using charged and neutral static copies at the sites of that subset. [Available joint harmonics](ch39-proton-joint-phase-triality.md)

Indeed $\log p-\log q=\sum_A(f_A-f_A\circ\tau_A^{-1})$. Integrating against $p-q$ gives the sum of relative entropies in both directions. Every term on the right integrates to zero if the indicated marginals agree. Since $(u-v)(\log u-\log v)\ge0$, with equality exactly at $u=v$, the full densities agree. Necessity follows by marginalization. For interactions on at most $k$ sites, $k$ simultaneous charged sites are sufficient. The bound is sharp over arbitrary bounded potentials whenever the family allows a $k$-site term: put the log of the positive cosine perturbation from the joint-phase example on such a subset, with every component of its frequency indivisible by three and their sum indivisible by three.

## Error in an approximate visible interaction law

Allow a bounded residual $R$ in $\log p$ and define $\Delta f_A=f_A-f_A\circ\tau_A^{-1}$, $\Delta R=R-R\circ\tau^{-1}$. Put
$$
 L=\sum_A\operatorname{osc}(\Delta f_A)\operatorname{TV}(p_A,q_A),
 \qquad \delta=\operatorname{osc}(\Delta R),
$$
where oscillation is the essential supremum minus the essential infimum and $\operatorname{TV}(p,q)=\tfrac12\int|p-q|$. If $t=\operatorname{TV}(p,q)$, the preceding relative-entropy identity gives $J=\int(p-q)(\log p-\log q)\le L+\delta t$. The pointwise inequality $(u-v)\log(u/v)\ge2(u-v)^2/(u+v)$ and Cauchy–Schwarz give $J\ge4t^2$. Consequently
$$
 t\le\min\!\left(1,\frac{\delta+\sqrt{\delta^2+16L}}{8}\right).
$$
For any bounded complex reading $F$ with $F\circ\tau=\omega^jF$, $\omega=e^{2\pi i/3}$, $j=1$ or $2$, this bounds $|\mathbb E_p F|\le 2\|F\|_\infty t/\sqrt3$. Applying the estimate requires upper bounds on the marginal total variations and the omitted log interaction. A finite list of Fourier residuals alone does not supply those upper bounds.

## Integrating hidden variables can remove the local test

Take one hidden variable $H$ uniform on sign vectors in $\{-1,1\}^N$ with $\prod_i H_i=1$, for $N\ge2$. Conditional on $H$, the visible phases are independent with densities $1+sH_i\cos\theta_i$ against Haar, $0<s<1$. This defines strictly positive pair factors between the single hidden variable and each visible one. Every nonempty proper product of distinct signs has mean zero. Integrating out $H$ therefore gives the visible density $1+s^N\prod_i\cos\theta_i$. All proper marginals are independent uniform phases. The density differs at zero and at a simultaneous third-turn of zero and is continuous, so the joint law breaks the symmetry. The same obstruction holds on the three-point phase circle, where rational enumeration gives an independent check. [Positive hidden-variable construction](ch39-proton-local-phase-laws.py)

A microscopic action with pairwise factors thus needs an additional argument about the effective law of its observed phases before local triality tests can decide that law's symmetry. Whether the primary arc measure has such an effective interaction bound remains open.
