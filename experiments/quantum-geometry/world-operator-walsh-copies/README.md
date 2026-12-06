# Repeated Walsh readout near complete pinching

Draw one label $a$ uniformly from $\{0,\ldots,7\}$. Give the observer $n$ independent preparations of the reduced output conditional on $a$, all at the same pinching rate $\eta$. The readout estimates this shared classical label. Quantum state recovery would require reconstructing an arbitrary input and its correlations with an entangled reference from the channel output.

## Replay

Run with Python 3.9 or newer and its standard library.

    python3 world_operator_walsh_copies.py
    python3 world_operator_walsh_copies.py --copies 3 --delta 1/2

The default run compares exact probabilities against exhaustive enumeration of $8^n$ ordered words for $n=0,\ldots,4$ at five rational parameter values. It checks the pair bounds in 15 cases with rational overlap and the uniform-reference bound in all 25 exhaustive cases. With $\delta=1/2$, the exact success for $n=0,1,2,3,8$ is $1/8,\ 9/16,\ 9/16,\ 351/512,\ 62279361/67108864$. The finite-copy calculation uses integers and fractions. The sample thresholds are rounded decimal values.

## Exact optimum under arbitrary joint measurements

Write $\delta=1-\eta$. The reduced state has Walsh-basis law $P_a$, with $p=(1+7\delta)/8$ at outcome $a$ and $q=(1-\delta)/8$ at each other outcome. Every $n$-copy state is diagonal in the same product Walsh basis. For joint measurement effects $M_b$, let $m_b(y)=\langle y|M_b|y\rangle$ for an ordered Walsh word $y$. These entries are nonnegative and satisfy $\sum_b m_b(y)=1$. The success probability is

$$
\frac18\sum_y\sum_a P_a^{\otimes n}(y)m_a(y)
\;\le\;
\frac18\sum_y\max_a P_a^{\otimes n}(y).
$$

Measuring each copy in the Walsh basis and choosing any maximum-likelihood label attains the bound. A fixed ordering of labels resolves ties.

If $c_j$ counts outcome $j$ and $m=\max_j c_j$, the largest likelihood is $p^m q^{n-m}$. The exact optimum is

$$
S_n=\frac18\sum_{\substack{c_0,\ldots,c_7\ge0\\ \sum_j c_j=n}}
 \frac{n!}{\prod_j c_j!}\,p^{\max_j c_j}q^{n-\max_j c_j}.
$$

For $n=0$, the empty word gives $S_0=1/8$. Complete pinching gives $S_n=1/8$ for every $n$. With zero pinching, $S_n=1$ for $n\ge1$.

The replay groups terms by $m$. Define $F_m(k,t)$ as the number of length-$t$ words on $k$ labels, with each label used at most $m$ times. Start with $F_m(0,0)=1$ and $F_m(0,t)=0$ for $t>0$. Choosing the positions of the last label gives

$$
F_m(k,t)=\sum_{j=0}^{\min(m,t)} \binom{t}{j} F_m(k-1,t-j).
$$

The number of words with maximum count exactly $m$ is $F_m(8,n)-F_{m-1}(8,n)$, with $F_{-1}(8,n)=0$. Multiplying by the largest likelihood and summing gives the same type formula. For fixed alphabet size, this recurrence uses $O(n^3)$ integer arithmetic operations and $O(n^2)$ stored integers, including the binomial coefficients.

## Error and copy bounds

For distinct labels $a,b$, the single-copy Bhattacharyya coefficient is

$$
B=\sum_j\sqrt{P_a(j)P_b(j)}
  =2\sqrt{pq}+6q
  =1-(\sqrt p-\sqrt q)^2
  =1-2\delta^2+O(\delta^3).
$$

Since $p-q=\delta$ and $(\sqrt p+\sqrt q)^2=1/2+O(\delta)$ near zero, rationalizing the difference of square roots gives the stated expansion. For $0<\delta<1$, the commuting Chernoff expression at parameter $s$ is $p^s q^{1-s}+q^s p^{1-s}+6q$. The first two terms have product $pq$, so their sum is minimized at $s=1/2$ and the minimum is $B$. Every pair has the same coefficient, so the fixed-$\delta$ asymptotic error exponent with natural logarithms is $-\log B$. [Audenaert et al., The Quantum Chernoff Bound](https://arxiv.org/abs/quant-ph/0610027) · [Ke Li, Discriminating Quantum States](https://arxiv.org/abs/1508.06624)

Let $E_n=1-S_n$. Under hypothesis $a$, confusion with any fixed $b\ne a$ requires $P_b^{\otimes n}(y)\ge P_a^{\otimes n}(y)$. On that event $P_a^{\otimes n}(y)\le\sqrt{P_a^{\otimes n}(y)P_b^{\otimes n}(y)}$. Summing and taking a union over the seven competitors gives $E_n\le7B^n$.

For a lower bound, restrict the total error sum to one pair $a,b$. The sum of its two conditional errors is at least $1-\mathrm{TV}(P_a^{\otimes n},P_b^{\otimes n})$, from optimal binary testing with equal priors. Factoring $|P-Q|=|\sqrt P-\sqrt Q|(\sqrt P+\sqrt Q)$ and applying Cauchy–Schwarz bounds total variation by $\sqrt{1-B^{2n}}$. Each label has prior $1/8$, giving

$$
\frac{1-\sqrt{1-B^{2n}}}{8}\;\le\;E_n\;\le\;7B^n.
$$

For $0<\delta<1$, a second lower bound on the copy requirement applies to every fixed target $0<e<7/8$. Relative to the uniform single-copy law $Q$, one has $\chi^2(P_a\Vert Q)=7\delta^2$, since the probability deviations are $7\delta/8$ and seven copies of $-\delta/8$. Independence gives $1+\chi^2(P_a^{\otimes n}\Vert Q^{\otimes n})=(1+7\delta^2)^n$. Under $Q^{\otimes n}$, averaging the probabilities assigned to the eight guesses gives $1/8$. The improvement under the true laws is at most their total variation from $Q^{\otimes n}$, which is bounded by half the square root of the chi-squared divergence. Hence achieving $E_n\le e$ requires

$$
n\;\ge\; \frac{\log\!\left(1+4(7/8-e)^2\right)}{\log(1+7\delta^2)}.
$$

The pair lower bound also requires $B^{2n}\le16e(1-4e)$ when $e<1/8$. The upper error bound supplies the sufficient threshold $n\ge\log(7/e)/(-\log B)$. Both the necessary and sufficient copy thresholds grow on the order of $\delta^{-2}$ as $\delta\downarrow0$ for any fixed $e$ in this range.

For $e=1/100$, taking integer ceilings of the reported thresholds gives the following bounds. The necessary threshold uses the stronger of the two lower bounds.

| Remaining coherence $\delta$ | Necessary copies | Sufficient copies |
| --- | ---: | ---: |
| $1/10$ | 59 | 413 |
| $1/100$ | 4,822 | 33,723 |
| $1/1000$ | 469,754 | 3,285,351 |
