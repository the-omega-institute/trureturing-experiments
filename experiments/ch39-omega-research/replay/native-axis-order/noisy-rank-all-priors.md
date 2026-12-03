### At four and six draws parity simulates every deterministic native binary tag

In the two-depth native six-sign sorted rank experiment with $k=4$ or $k=6$ draws and any common independent flip probability $0\le\eta\le1/2$, the observed parity-tag experiment Blackwell-dominates each other deterministic binary tag on the same observations. Thus for any two-depth prior and decision loss, random postprocessing of the parity observation can attain whatever performance that tag permits. The concentration and noise assumptions are those of the limiting rank model. At two draws this follows by a direct erasure and random sign flip. At three draws a nonuniform prior can separate a rare-group tag from parity in the opposite direction.

**Checking all priors at a fixed channel.** For two orientations with probability vectors $P,Q$ define $H(t)=\sum_y(P(y)-tQ(y))_+$, $t\ge0$. The binary Blackwell criterion is $H_{\rm parity}(t)\ge H_{\rm tag}(t)$ at all $t$. Indeed under equal orientation priors the posterior $U=P(y)/(P(y)+Q(y))$ has mean $1/2$, and $\mathbb E(U-a)_+=(1-a)H(a/(1-a))/2$. Inequalities for all these calls are the finite one-dimensional convex-order criterion. A martingale coupling from a less informative posterior to a more informative posterior gives the simulator by taking its conditional law of the weaker posterior given the observed stronger posterior, then randomizing over outcomes with that posterior under the mixture. The martingale property gives the weaker experiment's correct posterior in either orientation. Equivalently this is the finite binary Blackwell theorem.

For $0<\eta<1/2$ every orientation likelihood is positive. At each parity likelihood-ratio knot $t_z=P_*(z)/Q_*(z)$, check $H_*(t_z)\ge H(t_z)$. Between consecutive knots the left side is linear and the right side convex. At zero both start at one and at the largest knot the left side is zero; the right side is nonincreasing beyond it. Thus these finitely many comparisons suffice separately for each noise level, without assuming a fixed ordering of the knots as the noise changes.

**Checking the whole noise interval by integers.** Write $x=\eta/(1-\eta)\in[0,1]$. For each word $y$, use the unnormalized polynomial $p_y(x)=\sum_s m_s x^{d(s,y)}$, where $m_s$ is its tag's clean forward integer mass and $d(s,y)$ is Hamming distance. The common denominator is $64^k(1+x)^k$, and the reversed polynomial is $p_{Jy}$. The parity knot uses the pair $(p_z^*,p_{Jz}^*)$. After multiplying the call comparison at this knot by common positive factors, compare sums of positive parts of
$$
D_y(x)=p^*_{Jz}(x)p_y(x)-p^*_z(x)p_{Jy}(x).
$$
All $D_y(1)=0$; dividing through by $1-x>0$ gives degree at most $2k-1$. Partial sums of the ascending coefficients of $D_y$ are the coefficients of the quotient. Convert to Bernstein coefficients of degree $D=2k-1$ using $b_i=\sum_{j\le i}\binom ij a_j/\binom Dj$, multiplied by the common integer $\operatorname{lcm}_j\binom Dj$.

For parity itself, choose once the words with positive quotient at $x=1/2$. At every $x\in[0,1]$, the sum of their quotients bounds the sum of positive parity quotients below. For a competitor, the positive part of a Bernstein polynomial is bounded above by the same convex combination of the positive parts of its coefficients. Consequently it suffices that each Bernstein coefficient of the chosen parity sum is at least the sum of the positive competitor coefficients at that index. If the root interval is inconclusive, bisect using de Casteljau's triangle, multiply both half-interval coefficient sets by $2^D$ to stay integral, and choose the parity words anew at the respective midpoints. Every child interval retains the same sign inequalities and the two children cover the parent.

| Draws | Competing complement classes | Distinct parity polynomial pairs | Comparisons | Maximum bisection depth |
|---:|---:|---:|---:|---:|
| 4 | 3,118 | 10 | 31,180 | 0 |
| 6 | 3,118 | 35 | 109,130 | 4 |

At $\eta=1/2$ all words are uniform. At $\eta=0$ parity reveals orientation except on its two constant words, with combined probability $2^{1-k}$. The other tag's constant words give shared mass $p^k+(1-p)^k\ge2^{1-k}$; use this shared mass on the parity erasure and the residual appropriate to each known orientation elsewhere. The certificate covers $k=4,6$. The comparison at $k=2$ and the failure for every odd $k\ge3$ at suitable priors and noise rates have separate algebraic proofs. The general assertion for all even draw counts remains open.

Run the certificate from this directory, alongside the existing `noisy_binary_tag_all_noise.py` clean-mass implementation.

```sh
python3 -B noisy_rank_all_priors.py 4
python3 -B noisy_rank_all_priors.py 6
```

[Two-draw simulation and three-draw strict counterexample](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7365128654) · [Odd-draw prior comparison](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7365219882)
