# Physical volume changes little across the dominant Regge boundary layer

In the boundary chart of the periodic $4^4$ fat Regge lattice, take $b$ on the fatness boundary with maximum squared edge one. Define $V(s)=V(b+s\mathbf1)$ and $X=V(s)/V(0)$. In physical squared-edge coordinates this is the volume ratio between a configuration and its first admissible point along the same all-edge translation line. Their common scale cancels. Conditional on the chart's direction, the probability density of $s\ge0$ is proportional to $V(s)^{-1920}$. The boundary directions themselves retain their chart weights. [Squared-edge cutoff measure and boundary Jacobian](ch39-regge-boundary-shift.md)

Let $G$ be the simplex Gram matrix and $H=(I+\mathbf1\mathbf1^{\mathsf T})/2$ the Gram shift. Write $\lambda_1,\ldots,\lambda_4$ for the positive eigenvalues of $H^{-1/2}G H^{-1/2}$. Adding $s$ to every squared edge adds $s$ to each eigenvalue. With $Q$ the largest current squared edge in that simplex, the trace identity gives $\sum_i\lambda_i\le4Q$, while fatness gives $\prod_i\lambda_i\ge Q^4/5$ since $\det H=5/16$. For $w_\sigma=\sqrt{V_\sigma}$ and $\alpha=(5/16)^{1/4}/\sqrt{24}$ this yields
$$
 \alpha\le w_\sigma'=\frac{\alpha}{4}
        \left(\prod_i\lambda_i\right)^{1/4}\sum_i\lambda_i^{-1}
 \le 5^{3/4}\alpha .
$$
The lower inequality is the arithmetic-geometric mean bound on the four reciprocals. For the upper one, the sum of triple products of the $\lambda_i$ is at most $4(\sum_i\lambda_i/4)^3\le4Q^3$ by Maclaurin's inequality. Divide by $4(\prod_i\lambda_i)^{3/4}$.

Set $C=5^{3/4}$. Since $V'=2\sum_\sigma w_\sigma w_\sigma'$ and all $w_\sigma$ increase, $V'(s_2)\ge V'(s_1)/C$ whenever $s_2\ge s_1$. In the variable $x=V(s)/V(0)$ the conditional density is proportional to $x^{-1920}h(x)$, where $h(x)=1/V'(s(x))$. Thus $h(ax)\le C h(x)$ for $a,x\ge1$. Substitute $x=ay$ in the tail integral:
$$
 \Pr(X>a\mid b)\le\min(1,Ca^{-1919}),\qquad
 \mathbb E[X-1\mid b]\le\frac{1919}{1918}\,C^{1/1919}-1 .
$$
The last bound integrates the tail on either side of $C^{1/1919}$. In particular the chance of a volume increase exceeding one percent is below $1.705\times10^{-8}$, and the mean relative increase is below $0.001151$, uniformly in the boundary direction. These bounds also hold after integrating the directions with their physical weights.

The derivative $V'$ itself can decrease. Set the squared length of every four-step body diagonal to $2/15$ and every other squared edge to one. Each simplex has this same shape. Its Gram determinant is $19/300>1/16$. The relative eigenvalues are $2/15,38/25,1,1$, so $V''/V=(\sum_i1/\lambda_i)^2/4-\sum_i1/\lambda_i^2/2=-1280/361$ at zero shift. Multiplying all squared lengths by $1/16$ puts the shape inside $V\le1$ and preserves the negative sign of $V''$. Accordingly, replacing the derivative comparison by a monotonicity assumption would fail on admissible physical configurations. The sign of the boundary-weighted curvature integral still requires control of $S_R$, in addition to the volume estimate. [Exact Gram and tail calculation](ch39-regge-boundary-volume-excess.py)
