# Independent review of the two-stage fine-block construction

**The claimed remainder improvement follows from the R595 hypotheses.** For every sufficiently small positive $\eta$, the two reserved groups reach terminal phase $y_{\rm opt}+O(\eta^{20/3})$. On the minimizing native suffix, the R595 loss expansion then gives an upper remainder $O(\eta^{13})$ for both loss conventions. Combining this with the uniform R595 lower bound gives the same remainder for the infimum. [Two-stage argument](../8453-two-scale-phase.Oc4t5w6o/PROOF.md) · [R595 inputs](../sshx-r595-twelfth-and-resources.N8BHkKug/twelfth-order-variational/PROOF.md)

## Cancellation on the fixed grid

Write $K=\Theta(\eta^{-1})$, $x_i=-1+i/K$ and $L$ for either group length. The outer group ends immediately before the inner group. For the two chosen lengths $J$ and $M$, the ratio $J/M$ tends to zero. Thus all ideal angles in either group have $|x_i|\le C L/K$. The index offset of size $O(\eta)$ is uniform. R595 gives a replacement gain
\[
G_i=\eta^5 f(y_i)+\eta^6g(y_i)+O(\eta^7),
\quad y_i=x_i+O(\eta),
\quad f(y)=64\operatorname{sech}^2y.
\]
The actual $y_i$ may depend on the configuration. Since $f'(0)=0$ and $f''$ is bounded near zero, the mean-value estimate gives $|f(y_i)-f(x_i)|=O(\eta L/K+\eta^2)$ uniformly. The bounded derivative of the common $g$ gives $g(y_i)-g(x_i)=O(\eta)$. Consequently
\[
G_i=\eta^5f(x_i)+\eta^6g(x_i)+O(\eta^6 L/K+\eta^7)
\]
holds for every configuration. This allows the two packed sums to telescope from the same all-baseline group even when the successive inlets differ.

Let $r=\lfloor L/2\rfloor$. Pair the leftmost $r$ sites with the rightmost $r$ sites in increasing order. Both odd and even $L$ give the identical separation $\delta=(L-r)/K=\Theta(L/K)$. The contribution from the difference of the two sums of $g(x_i)$ is at most $O(\eta^6r\delta)=O(L^2\eta^7)$. The summed replacement errors have the same bound. The frozen grid is needed here because separate uniform $O(\eta^6)$ errors would give $O(J\eta^6)$, larger than the inner group's desired positive span.

For the leading sum, fix a pair $x_\ell,x_r$ with $x_r-x_\ell=\delta$. Its right endpoint is at most $C_0\eta$ under either slot indexing convention. Since $L\to\infty$, for small enough $\eta$ the first half of the segment lies at $x\le-\delta/4$. There, $f'(x)\ge c|x|$ follows from $f''(0)=-128$. That half therefore contributes at least $c\delta^2/8$ to $f(x_r)-f(x_\ell)$. The remaining negative portion contributes nonnegatively, and the possible positive portion has total cost $O(\eta^2)=o(\delta^2)$. Adding the $r=\Theta(L)$ pairs gives a leading gain bounded below by a positive multiple of $\eta^5 L(L/K)^2=\Theta(L^3\eta^7)$. For both groups the ratio of the full error to this lower bound is $O(1/L)\to0$. Every constant is independent of the choices outside the group.

## Spans and remainder

With both groups left-packed, the initial and omitted complete-span contributions are each $O((M+J)\eta^5)=o(\eta^4)$. The R595 initial deficit lies between $\eta^4/64$ and $(17/64)\eta^4+O(\eta^5)$, while the full fine span is at least $(16/51)\eta^4-O(\eta^5)$. The endpoint margins have positive leading constants $1/64$ and $16/51-17/64=157/3264$. They persist after reservation and a target change of size $O(\eta^6)$. Each ordinary single selection is positive for small enough $\eta$ because $f$ has a positive minimum on the compact interval. Stopping before the target leaves deficit $O(\eta^5)$.

| Group | Span lower bound | Bound per adjacent exchange |
| --- | --- | --- |
| $M=\lfloor\eta^{-3/4}\rfloor$ | $\Omega(\eta^{19/4})$ | $O(\eta^{25/4})$ |
| $J=\lfloor\eta^{-1/3}\rfloor$ | $\Omega(\eta^6)$ | $O(\eta^{20/3})$ |

The exchange bound is $O(\eta^6L/K+\eta^7)$ by the R595 adjacent formula and $f'(0)=0$. In each path, stop at an equality or pick the predecessor of the first strict crossing. This works without sign control on individual exchanges. The outer span dominates the initial residual. After fixing the chosen outer pattern, the inner span still dominates the outer residual because $\eta^{25/4}=o(\eta^6)$ and the inner bound is uniform. Fixed block lengths, common native products and the original terminal suffix keep the construction in the same word family.

Now $H=(y-y_*)/\eta^6=253/2048+O(\eta^{2/3})$. The R595 quadratic contribution $\eta^{12}(H-253/2048)^2/8$ is $O(\eta^{40/3})=o(\eta^{13})$. The retained $O(\eta^{13})$ Taylor and mass-transfer remainder is therefore the bound on this upper construction. A coefficient at degree thirteen would additionally require the corresponding local expansion and admissible suffix attachment.
