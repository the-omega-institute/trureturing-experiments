# Recovering a large coupling from a signed partition ratio

On the periodic $4^4$ lattice, use the normalized Lebesgue measure of squared edge lengths with the simplex fatness condition and $V\le1$. Put $S=S_R$, $T=S/\sqrt V$, $R=\sqrt V$ and $Z_\pm(s)=\mathbb E e^{\pm sS}$. The scale $R$ is independent of $T$ and has distribution $\Pr(R\le r)=r^{3840}$ on the unit interval. The global upper bound is $T<a=(5/4)\sqrt{6144}$, so $S<a$ as well. The table uses certified bounds $\Pr(T<-b)>p$. [Geometry and radial measure](https://github.com/the-omega-institute/trureturing-experiments/blob/f286ebf96dae257e440bb54f0c407585ef1a8d67/experiments/ch39-omega-research/replay/ch39-regge-first-odd-moment.md) · [Parity box and projected normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/feedc5df869f72b9cba5b51a3383f87f64a2c0b9/experiments/ch39-omega-research/replay/ch39-regge-first-odd-moment.md)

| All $s\ge s_0$ | Lower bound $\eta$ for $[\log (Z_-/Z_+)]'(s)$ | Depth $b$ | Tail probability bound $p$ |
| ---: | ---: | ---: | ---: |
| 360.52 | 0.001 | 133.867 | $1.61\cdot10^{-5622}$ |
| 361 | 0.048 | 133.867 | $1.61\cdot10^{-5622}$ |
| 400 | 3.54 | 133.867 | $1.61\cdot10^{-5622}$ |
| 1000 | 25.03 | 137.59358 | $4.22\cdot10^{-6334}$ |
| 5000 | 38.52 | 144.02 | $10^{-16314}$ |

To prove a row, fix $r_0=1-1/(s_0b)$, $c=a+\eta$ and $g=br_0-c$. On the event $T<-b$ and $R\ge r_0$, the variable $Y=-S$ exceeds $br_0$. This event has probability greater than $p(1-r_0^{3840})$. The function $u\mapsto u e^{su}$ increases on $u\ge0$ and its global minimum is $-1/(es)$. Since $g>0$,
$$
 \mathbb E[(Y-c)e^{s(Y-c)}]>p(1-r_0^{3840})g e^{sg}-1/(es).
$$
The right side is positive at $s_0$ in each row and increases with $s$. Dividing by the positive normalizer gives $(\log Z_-)'(s)>c$. For the positive sign, $(\log Z_+)'(s)$ is a tilted average of $S<a$. The shape is bounded, so both differentiations under the integral hold. Subtracting proves the slope bound. [192-bit interval comparison](ch39-regge-response-slope.py)

Consequently the ratio determines the coupling uniquely on $[360.52,\infty)$. On each tabulated half-line the inverse of the log ratio on its image has Lipschitz constant at most $1/\eta$. For instance, if $s\ge400$ and the measured log ratio has absolute error at most $\epsilon$, all consistent couplings on that half-line lie in an interval of diameter at most $2\epsilon/3.54$. The near-zero slope still depends on the low signed moments of the physical shape.
