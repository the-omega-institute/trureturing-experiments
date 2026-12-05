# How many independently renewed native pulses preserve route discrimination at growing height?

Use the signed base-2/base-3 native clock model on the address splice $14,65,910$. Choose direct or split once with equal priors. At angular Fejér order $M$, draw a fresh signed ordinate and a new pair of octant labels for each of $n$ independent preparations. Within each preparation allow three parallel ordinary calls to the same terminal gate. They recover its hidden terminal label exactly. The full classical label experiment bounds any terminal processing of these pulses, since subsequent processing conditional on the labels is independent of the route. The number $n$ counts independent draws; this decoder uses $3n$ gate calls. [Persistent-pulse decoder](native-pulse-persistence.md).

Let $\epsilon_H=H/N(H)$, with $N(H)$ counting the positive ordinates through height $H$ with multiplicity. Let $P,Q$ be the one-label laws on the two routes. Both tend to $u=1/64$ in every cell. At fixed $M$, the frozen fixed-base Landau limit gives $(P_{ij}-Q_{ij})/\epsilon_H\to d^M_{ij}=D_2^M(i)+D_3^M(j)$. Take height to infinity first and angular order to infinity afterwards. Write $d_{ij}=\lim_M d^M_{ij}$. [Bin coefficients and fixed-order derivation](native-persistent-landau.md).

## The independent-draw scale

If $n=n(H)$ and $n\epsilon_H^2\to\lambda\in(0,\infty)$, the ordered limiting optimal success is
$$
\Phi\!\left(\frac{\sqrt{\lambda J}}2\right),\qquad
J=64\sum_{i,j}d_{ij}^2\in(0.10119091080,0.10119091082).
$$
Here $\Phi$ is the standard normal cumulative distribution. If $n\epsilon_H^2\to0$, success tends to one half. If $n\epsilon_H^2\to\infty$, it tends to one. Thus the independent sample size giving a nondegenerate limit has order $(N(H)/H)^2$.

For fixed $M$ put $z=(P-Q)/Q$ cell by cell and $J_M=64\sum_{ij}(d^M_{ij})^2$. The alphabet is finite, $Q\to u$, $\max|z|=O(\epsilon_H)$ and $\mathbb E_Q z=0$ exactly. Under $Q$ a single log-likelihood increment $\log(1+z)$ has mean $-\epsilon_H^2 J_M/2+o(\epsilon_H^2)$ and variance $\epsilon_H^2 J_M+o(\epsilon_H^2)$. Under $P$ its leading mean changes sign and the variance is the same. The increments are uniformly $O(\epsilon_H)$, so the independent triangular-array central limit theorem gives limiting log-likelihood laws with means $\pm\lambda J_M/2$ and variance $\lambda J_M$ when $J_M>0$. Threshold zero yields the stated success on sending $M$ to infinity. For the two extreme scales, the one-draw affinity $\sum\sqrt{PQ}=1-\epsilon_H^2 J_M/8+o(\epsilon_H^2)$ multiplies over independent draws. Bounding total variation above by the square root of one minus the squared affinity and below by one minus the affinity gives the two limits. The large-order coefficient is strictly positive.

## What does the observer have to retain?

For a fixed partition of the terminal labels into reported cells $S$ with limiting mass $u_S=|S|/64$, replace $J$ in the formula by $\sum_S(\sum_{x\in S}d_x)^2/u_S$. Cauchy–Schwarz gives equality with the full coefficient exactly when each reported class has constant $d_x$. Independent sign reflections $i\mapsto7-i$, $j\mapsto7-j$ preserve the ordered coefficients. The sixteen pairs $(\min(i,7-i),\min(j,7-j))$ have strictly separated coefficients by interval arithmetic. Thus four bits per draw preserve all ordered local information, and every fixed deterministic compression doing so needs at least sixteen report values. This is a statement about the limiting statistical experiment.

For one bit let $S$ denote its positive class of size $k$. The coefficient is $(\sum_S d_x)^2/[(k/64)(1-k/64)]$. At fixed $k$ the largest and smallest possible sums are attained at the top and bottom $k$ coefficients. Complementation reduces the search to the 63 upper prefixes of the sorted list. There is a unique maximizer up to exchanging the bit names. It reports the 24 positive cells, namely $j\in\{2,5\}$ or $i\in\{2,5\}$ and $j\notin\{0,7\}$. Its coefficient is in $(0.06936897466,0.06936897468)$, about 68.55 percent of the full information. Randomizing the fixed bit encoding cannot improve this maximum: each term $v^2/t$ of the coefficient is jointly convex in signed difference and mass, and a stochastic encoding mixes deterministic ones.

The single-call terminal coordinate projector on base 3 instead has limiting Bernoulli mass $1/4$ and signed click coefficient near $-0.0470490571$, giving information $16d_{\mathrm{click}}^2/3$ near $0.01180594$ per independent draw. The full-label and one-bit decoders above have a different gate-call cost. These estimates describe the chosen independent-pulse protocol and ordered limits; a finite-height error guarantee requires a quantitative remainder.

Run **python3 native_renewal_information.py zeros1** with python-flint for the scores, strict ordering, optimal class, information coefficients and click comparison.