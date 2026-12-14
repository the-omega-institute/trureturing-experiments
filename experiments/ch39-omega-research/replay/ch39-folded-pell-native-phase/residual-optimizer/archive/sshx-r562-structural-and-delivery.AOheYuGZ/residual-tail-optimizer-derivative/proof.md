# Matched optimizer displacement for the fixed Pell endpoint

At the full accepted depth-tail crossing $\tau$, the `2322` suffix pair is strictly below the squared threshold $T=196/25$ at every covered depth $d\ge74$. The `1322` pair is strictly below $T$ through depth 87, extending the previous depth-83 exclusion. At greater depths there are two necessary preceding contexts and a strict log-ratio radius of $2.1\cdot10^{-50}$ about either admitted comparator optimizer described below. The two remaining classes have positive upper score bounds, so finite endpoint attainment at depth 88 or greater remains open.

The fixed Pell seed has chart $(R,s^2,t,h)=(3/4,0,0,0)$. The proof uses one retention per word, native root tag 0 and the fixed sheet-blind Bell readout. The literal suffixes starting `1322` and `2322` are even-depth orientations at tag 4. Exchanging rows 1 and 2 gives the odd-depth orientations at tag 10, preserves score and terminal ratio, and reverses $h$.

Both earlier native attempts reported successful carrier termination and completion. I reproduced both earlier arithmetic receipts byte for byte. R560 seat 3 supplies inclusive localization to two suffixes and the original closed terminal interval $J^+$. R561 supplies the 18 preceding nine-row contexts for `1322` from depth 84 and the preceding periodic comparator. The R561 batch report was empty when inspected, so I verified its native status, result, carrier exit, completion sentinel and artifact hashes directly. The replay inherits the invariant chart, log-ratio derivative caps, matched transfer, exact-tag admission and strong log-score curvature. [R560 result](../../sshx-r560-real-gap.Mix1LIfX/native-run-root/6b1fd3e3cd8818f8724c8da7/attempt-1/result.json) · [R561 result](../../sshx-r561-freeze-and-structure.9wk3sANQ/native-run-root/6b1fd73ab48fba3e1149d5f7/attempt-1/result.json)

## Transport of matched derivatives

Put $x=\log R$, $u=(s^2,t,h)$, $v=u_x$, and $w=u_{xx}$. The row update lifts to a rational map in $(R,u,v,w)$. Let $y$ be the new log ratio and put $A=y_x$ and $B=y_{xx}$. On a side row set $q=\sigma e/(1+\sigma e h)$, so $A=1+qh_x$ and $B=qh_{xx}-(qh_x)^2$. A center has $A=1$ and $B=0$. Differentiate the transverse row output $\widetilde u$ in the old coordinate and use the chain rule.

$$
 \widetilde u_y=\widetilde u_x/A,\qquad
 \widetilde u_{yy}=(\widetilde u_{xx}-B\widetilde u_y)/A^2 .
$$

A pure inlet has constant transverse coordinates. For an arbitrary older prefix the inherited caps in $(s,t,h)$ imply $|v|\le(0.073,0.006,0.001)$ and $|w|\le(0.152632,0.010,0.0019)$ componentwise. The $s^2$ second derivative cap follows from $2(s')^2+2ss''$. Positive log-ratio speed makes every finite matched guide a graph across positive ratios.

For each shared row, the two-point divided difference is exact. Each elementary expression has two endpoint values and a linear functional of the inlet difference. Products use endpoint means. For a quotient $Y=U/V$, the difference is $\Delta Y=(\Delta U-\bar Y\Delta V)/\bar V$. Write the row matrix in blocks $m,a,b,C$ for the ratio coordinate and the other nine coordinates. The terminal ratio difference is zero. A relation $\Delta R'=p'\Delta(u,v,w)'$ and a terminal functional $l'\Delta(u,v,w)'$ pull back as follows.

$$
 p=(p'C-a)/(m-p'b),\qquad l=l'C+(l'b)p .
$$

The replay checks positivity of every divisor. This relation transports the squared score and the first two log-score derivatives. In the derivative differences, the explicit ratio factor cancels at the matched terminal ratio. Backward ratio bounds and forward state bounds restrict the boxes before applying the secants.

The finite reference guide also carries a third derivative. On a side row, $y_{xxx}=qh_{xxx}-3q^2h_xh_{xx}+2(qh_x)^3$. On a center, $y_{xxx}=0$. The third-order chain rule gives

$$
 \widetilde u_{yyy}
 =\big(\widetilde u_{xxx}-3\widetilde u_{yy}AB-\widetilde u_y y_{xxx}\big)/A^3 .
$$

The rational formula for the third log-score derivative yields $|(\log H)'''|<1/10$ on the entire closed ratio window and strength bracket for the finite reference. The calculation only uses first and second derivative caps for arbitrary older prefixes.

## Optimized comparison and displacement

The new admitted comparator $P$ has period `31` and ending `132231132231` followed by the even suffix starting `1322`. The period fixes tag 0 and the ending sends 0 to 4. For the exchanged profile, row 2 reaches tag 2 from the root, period `32` fixes tag 2, and the exchanged ending sends 2 to 10. The replay checks these routes. Its pure finite guide $G$ has 300 periods before the ending. The matched transfer bound is $E=5(5/8)^m(17/40)^n<10^{-190}$ for $m$ side rows and $n$ center rows. The squared score of $G$ lies strictly between 7 and 8 throughout the window. Its matched squared-score advantage over the long finite guide for R561's comparator lies between $3626584872$ and $3626584873$ in units of $10^{-105}$. The two transfer errors preserve the strict advantage for the admitted profiles.

Write $g=\log H_G$ and let $x_0$ maximize $g$. Write $f$ for the log score of a candidate's pure guide, obtained by varying the inlet ratio. A rooted word is evaluated at its actual terminal ratio on that graph. The edge slope signs place $x_0$ and the compared optimizers inside $\log J^+$. Define

$$
 \Delta=f'(x_0)-g'(x_0),\quad K=-g''(x_0),\quad
 D\ge \sup|f'-g'|,\quad M\ge\sup|f''-g''|,\quad
 L\ge \sup|g'''|.
$$

The suprema are over the matched window at common strength. Use $k\le\inf(-g'')-M$ with $k\ge3/10$. If $x_f$ maximizes $f$, integrating candidate curvature gives

$$
 d=|x_f-x_0|\le D/k,\qquad
 \left|x_f-x_0-\frac{\Delta}{K}\right|
 \le \frac{Md+Ld^2/2}{K},\qquad
 0\le f(x_f)-f(x_0)\le D^2/(2k).
$$

The middle bound integrates the Hessian difference and the change of the reference Hessian between the two optimizers. For the original R560 guide with 300 periods, the signed slope difference from $G$ is positive, its optimizer lies less than $7\cdot10^{-88}$ to the right of $x_0$, and the error in the linear displacement formula is less than $8\cdot10^{-172}$.

If $V$ bounds the matched squared-score difference from above at $x_0$, then $\log(1+z)\le z$ gives $f(x_0)-g(x_0)\le V/8$ for $V<0$ and $V/7$ for $V\ge0$. At $\tau$, admission gives $H_P(\tau,R)\le T$ and hence $g(x_0)-\log T\le E/T$. A strict negative upper after adding $D^2/(2k)$ excludes the entire candidate class, including equality. For a retained class and $x\in\log J^+$,

$$
 f(x)-\log T\le V/7+E/T+D|x-x_0|-k|x-x_0|^2/2 .
$$

The replay checks that this upper is negative at the reported radius and strictly decreases for larger distances.

To transfer the center, let $x_P$ maximize $H_P$. Both maxima are in $(\log(1/2),\log 2)$ by the inherited optimizer theorem. Matched transfer gives $H_G(x_P)\ge H_G(x_0)-2E$. The finite guide's curvature of at least $1/50$ in magnitude on that interval implies

$$
 |x_P-x_0|^2\le100\log\!\left(\frac{H_G(x_0)}{H_G(x_0)-2E}\right)
 \le\frac{200E}{7-2E}<30E .
$$

This also applies to the original R560 comparator and its long finite guide. Both guide-to-tail optimizer shifts are less than $10^{-96}$. The resulting weak-hit radius is $2\cdot10^{-50}$ about $x_0$ and $2.1\cdot10^{-50}$ about either the new or original admitted optimizer. The replay pads the exact R561 enclosure of the original admitted optimizer and rounds outward to a closed rational ratio window. If its endpoints are $J_-,J_+$, the closed phase condition is

$$
 J_- q_0^K\le (3/4)g_0^d F_w\le J_+ q_0^K,\qquad
 g_0=(1-e)^{-1},\quad q_0=g_0/(1-\eta).
$$

Here $K$ is the actual center count and $F_w$ the chronological product of side factors $1+\sigma e h_{\rm in}$.

There is also a depth-dependent bound about a surviving rooted word's own optimizer $x_{*,w}$. Prepend infinitely many root loops `31` to the physical word. The itinerary is admitted at the same final tag, so matched transfer gives $\max H_w^{\rm guide}\le T+E_w$, where $E_w=5(5/8)^{m_w}(17/40)^{n_w}$ uses the whole word. At a weak hit in the covered window, candidate curvature yields $|\log R_w-x_{*,w}|^2\le20E_w/(3T)$.

## Exclusions

The bare `2322` word is excluded by its rooted interval. With one preceding row, the largest upper on optimized log score minus $\log T$ is below $-1.46\cdot10^{-88}$, including the quadratic correction for re-optimization. This covers arbitrary older prefixes for that pair.

| Depth | `1322` contexts tested | Contexts retained for greater depths |
| ---: | ---: | --- |
| 83 | 18 | `131132231`, `231132231` |
| 84 | 6 | `1231132231`, `2231132231` |
| 85 | 6 | `32231132231` |
| 86 | 3 | `132231132231`, `232231132231` |
| 87 | 6 | `1132231132231`, `2132231132231` |

Every retained context is excluded as a whole rooted word at its tested depth by a strict score upper or closed ratio disjointness. At depth 87, all six tests have $D<5.34\cdot10^{-99}$, $M<4.50\cdot10^{-98}$ and a linearized displacement error below $8.41\cdot10^{-196}$. The last two contexts remain necessary at all greater depths, with the stated closed phase and strict optimizer conditions. At odd physical depths exchange 1 and 2 in each context and suffix.

The replay uses outward integer arithmetic for the entire closed strength bracket. Run with Python assertions enabled from this directory. [Replay](optimizer.py) · [Exact interval receipt](optimizer-receipt.json)

```bash
set -o pipefail
python3 -IBS optimizer.py | cmp - optimizer-receipt.json
```

