# Total variation of a third-turn defect from finite hidden mixtures

Suppose the $N$ phases are conditionally independent given at most $r$ hidden values. The one-site conditional laws may vary with the site and may have atoms. Let $\Delta=\mu-T_*\mu$ for the simultaneous third-turn and let $\epsilon$ be the maximum total variation discrepancy of the marginals of these two laws on at most $d=\min(N,2r-1)$ sites. Then
$$
 \operatorname{TV}(\mu,T_*\mu)\le
 \min\left(1,\epsilon\sum_{j=1}^d \binom{N}{j}(2^j-1)\right).
$$
If $d=N$ the joint discrepancy is itself one of the given readings. For fixed $r$ the displayed bound grows at most polynomially in $N$. It bounds the discrepancy of every event. A bounded complex observable of supremum norm one changes by at most twice this bound. [Finite hidden support and the exact marginal criterion](ch39-proton-finite-hidden-support.md)

Write $\Delta=\sum_{h=1}^m c_h\bigotimes_i P_{hi}$ with $m\le2r$ and $\sum_h c_h=0$, using the components of both $\mu$ and $T_*\mu$. Process the sites in order and initially use component 1 as reference. At a site, expand $P_{hi}=P_{ai}+(P_{hi}-P_{ai})$ at the current reference $a$. Keep the same reference in the first term and advance to $a+1$ in the difference term. A path taking $m$ differences vanishes for each $h$ because one difference uses $a=h$. Thus only subsets $J$ of at most $m-1$ difference sites survive. For a fixed $J$ the reference at site $i$ is $1+|J\cap\{1,\ldots,i-1\}|$, independent of $h$.

Expand the differences on $J$. Each resulting signed measure is a marginal $\Delta_K$, $K\subseteq J$, tensored with probability measures on all other sites. The signs are $(-1)^{|J|-|K|}$ and the empty marginal is zero. Tensoring with probabilities preserves the variation norm. A term for $|J|=j$ therefore costs at most $(2^j-1)\epsilon$ in half-variation norm. Summing over subsets gives the bound, also for signed differences of mixtures on general product Borel spaces. [Exact finite-alphabet expansion](ch39-proton-hidden-stability.py)

## A rare marked phase enforces growth with the number of sites

For $3\nmid r$ and $N\ge2r-1$, choose $h$ uniformly among $0,\ldots,r-1$. At each site emit a mark independently with probability $1/N$. An unmarked phase is uniform on the three cube roots. A marked phase has density $1+\tfrac12\cos(\theta-2\pi h/r)$ relative to Haar. Atoms and continuous emissions make the mark observable almost surely, and the mark event is rotation invariant.

Given the marked locations, the joint law with fewer than $r$ marks is third-turn invariant. Indeed, each marked frequency is $0$ or $\pm1$ in a potentially nonzero Fourier moment, and averaging over the hidden roots forces their sum to be divisible by $r$. With fewer than $r$ marks this sum must be zero. The independent unmarked readings add only multiples of three. On at most $d=2r-1$ sites the probability of at least $r$ marks is at most $\binom{d}{r}N^{-r}$ by a union bound, giving this upper bound for $\epsilon$.

On the full array, test the event of exactly $r$ marks with the product of their unit complex phases, taking the observable to be zero otherwise. Its conditional expectation on that event is $4^{-r}$ and rotation multiplies it by $e^{2\pi i r/3}$. Hence the full total variation discrepancy is at least
$$
 \frac{\sqrt3}{2\,4^r}\binom{N}{r}N^{-r}(1-1/N)^{N-r}.
$$
At fixed $r$ the probability of exactly $r$ marks tends to $e^{-1}/r!$. Thus no uniform linear bound in $\epsilon$ can have coefficient $o(N^r)$ for these $r$. If $3\mid r$, the same class with at most $r$ hidden values includes the example with $r-1$ states, giving growth at least of order $N^{r-1}$ also for tests through $2r-1$ sites. The optimal power for general $r$ remains open. These estimates presume access to marginal total variation. Finite samples or finitely many harmonics require additional estimation hypotheses.
