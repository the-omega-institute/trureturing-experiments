### The three-draw threshold for simulation at every prior

Consider three independent draws in the native marked-ray rank model with ordered groups of $32,26,6$ equally likely words. One depth gives the forward order and the other reverses it. Each observed binary tag is flipped independently with known probability $\eta\in[0,1/2]$. The parity experiment Blackwell-dominates **every** deterministic binary tag exactly for
$$
\eta=0\quad\text{or}\quad 9/850\le\eta\le1/2.
$$
For $0<\eta<9/850$ the unique exception up to complement is the tag marking just the six words in the final group. Here a Blackwell comparison means that one randomization rule, independent of the depth, reproduces the target tag's observation under either depth. It concerns every prior and decision loss. The equal-prior three-draw optimum remains parity throughout $0\le\eta<1/2$.

**Binary comparison.** Write $P,Q$ for the forward and reverse noisy word laws of a tag. Under their half-sum, the signed posterior bias $Z=(P-Q)/(P+Q)$ has symmetric distribution, since reversal interchanges the two laws. Its mean absolute value is their total variation distance. For parity, direct enumeration of the eight words gives $|Z_*|\in\{0,b_*\}$. At $0<\eta<1/2$ its maximum likelihood ratio, with $x=\eta/(1-\eta)$, is $R_*=(x+3)/(x(3x+1))>1$, so $b_*=(R_*-1)/(R_*+1)$.

For such a three-valued symmetric source, the Blackwell comparison is equivalent to $\mathbb E|Z|\le\mathbb E|Z_*|$ and $\max|Z|\le b_*$. Necessity uses the convex tests $|z|$ and $(|z|-b_*)_+$. For sufficiency symmetrize any convex test and call its restriction to the positive axis $H$. It is convex and nondecreasing. The chord on $[0,b_*]$ bounds $H(|Z|)$ above; for $|Z_*|$ this chord is exact. The first-moment inequality now gives the required convex order on posteriors and the usual finite binary Blackwell simulation criterion. The incumbent all-noise equal-prior integer result gives the first-moment inequality for every native tag. By reversal symmetry the second condition is exactly $P(y)/Q(y)\le R_*$ for every $y$.

**Exact finite comparison.** Write $p_y=\sum_s m_s x^{d(s,y)}$, where $m_s$ are the tag's clean forward integer masses out of $64^3$ and $d$ is Hamming distance. All ratios use these unnormalized polynomials. Let $p_H^*,p_L^*$ be parity's favored and reversed likelihood polynomials for the informative pair. Their ratio is $R_*$. For every competitor and word $y$ form $F=p_H^* p_{Jy}-p_L^*p_y$, where $J$ reverses the observed word. The $3,118$ complement classes and eight words give exactly $24,944$ comparisons. All have $F(1)=0$. Convert $F/(1-x)$ to degree-five Bernstein form. Every coefficient is nonnegative except in the following two comparisons, both on word $011$ in forward bit order. The counts record ones in the three groups.
$$
\begin{array}{c|l}
(0,0,5)&F=98304(1-x)(1+x)^2(5x^3+188319x^2-445x+25),\\
(0,0,6)&F=20447232\,x(1-x)(1+x)^2(841x-9).
\end{array}
$$
The quadratic in the first line is strictly positive by its negative discriminant, and $5x^3\ge0$. The second line is negative exactly when $0<x<9/841$. Converting odds to probability gives the boundary $9/850$. At $\eta=0$ parity simulates every tag because its two constant words carry the least possible common mass $2^{1-3}$. At $\eta=1/2$ every bit is uninformative. These two endpoints complete the comparison.

Run this from the same directory as the four- and six-draw all-priors certificate and the original clean-word mass routine.

```sh
python3 -B noisy_rank_three_threshold.py
```

[Exact odds certificate for four and six draws](https://github.com/the-omega-institute/trureturing-experiments/blob/c68fa706469704b0fec21386285146ac4aedafef/experiments/ch39-omega-research/replay/native-axis-order/noisy-rank-all-priors.md) · [Strict three-draw example at one percent noise](https://github.com/the-omega-institute/trureturing-experiments/blob/12f3609361fbfd8e20b0b3f0c757255638e7b4ec/experiments/ch39-omega-research/replay/native-axis-order/noisy-rank-prior.md)
