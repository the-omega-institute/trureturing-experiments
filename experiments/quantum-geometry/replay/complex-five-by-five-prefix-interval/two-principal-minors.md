# A strict complex five-mode bound from two principal minors

Let $M$ be the maximum sum of the five largest eigenvalues of a Hermitian positive semidefinite operator on $\mathbb C^5\otimes\mathbb C^5$ with expectation at most one on every unit product vector. Then $12\le M<7177/500=14.354$. The lower bound is attained by the existing skew-mode witness. The upper bound strengthens the $14.3595$ certificate by using a reciprocal estimate and two principal fourth minors at the same crossing. [Landed certificate and witness][baseline]

## The reciprocal estimate

Use the Gram truncation and cyclic pencil orientations of the earlier proof. Let $\tau$ be the truncated trace, $a=3-\tau/5$, and choose the parameter slot $i$ minimizing the centered squared Gram norm $h_i=\|H_i-(3-a)I\|_F^2$. Set $y=\sqrt{4h_i/5}$, $\Delta=h_j+h_k-2h_i\ge0$, and $\gamma=25/24$. For unit $w$, write $X=P(w)^*P(w)$, $T=\operatorname{tr}X$, $D=T-\operatorname{tr}X^2$, and $F=2e_2(X)-4T+6$. The inherited bounds are $a\ge0$, $\mathbb ED\le a$, $T\ge3-a-y$, $F\ge2e_4-4e_5\ge0$, and a lower bound $3-a-\sqrt{y^2+4\Delta/5}$ on the Rayleigh quotients of both side covariances. The moment identity gives
$$
25\mathbb EF=\tfrac{50}{3}a^2-\gamma y^2-\tfrac56\Delta.
$$
Assume $\tau\ge7177/500$, so $0\le a\le A=323/2500$ and $B=(50/3)A^2=104329/375000$. The two-node latitude identity about any unit center $u$ and nonnegativity give $F(u)\le25\mathbb EF\le B-\gamma y^2$. [Gram identities][gram] · [Two-node latitude identity][latitude]

For a positive spectrum put $U=\sum_\ell1/\lambda_\ell$. If $0<v\le1/4$ and $U\le2+3/v$, then $F\ge6v^2$. Indeed, at fixed $U$ minimize $F$ over the compact simplex of reciprocals $x_\ell=1/\lambda_\ell\ge1$, breaking ties by minimizing $\sum_\ell x_\ell^2$. For a pair above one with sum $d$ and other eigenvalues summing to $S$, the varying term is $((2S-4)d+2)/(x_px_q)$. If the numerator is positive, averaging an unequal pair lowers $F$. If it is negative, replacing the pair by $(1,d-1)$ lowers $F$. If it vanishes, averaging improves the tie break. Thus a minimizing spectrum has $j$ ones and $5-j$ copies of $z=(5-j)/(U-j)$, or all ones. For $j=0,1$ the quadratics $20z^2-20z+6$ and $12z^2-8z+2$ have minima $1$ and $2/3$. For $j=2$ the value is $6z^2\ge6v^2$. For $j=3$ it is $2z^2+4z\ge8v/(3-v)>6v^2$. For $j=4$ and all ones the values are $2+4z$ and $6$.

If $y\ge\ell$ and $6v^2>B-\gamma\ell^2$, the latitude bound therefore forces $U>2+3/v$ in every positive-spectrum direction. In such directions $e_5/e_4=1/U$, and in singular directions $e_5=0$. In both cases
$$
F\ge K(v)e_4,\qquad K(v)=2-\frac{4}{2+3/v}.
$$
The preliminary pair $(\ell,v)=(0,27/125)$ gives $K_0=250/143$. Once $y>7/50$ is established, $(\ell,v)=(7/50,83/400)$ gives $K_1=1200/683$. The two strict reciprocal margins are $647/375000$ and $1087/2000000$.

## The crossing spectrum

Take $s=57/200$. If the spectra avoid $s$, the inherited count estimate gives $|N-(3-a)|\le a/s$. The bounds $3-A-A/s>2$ and $3+A(1/s-1)<4$ give $N=3$. The same rank-three Chern obstruction therefore gives a direction $w_0$ with an eigenvalue $s$. Remove one occurrence of $s$, sort the other four as $r_1\ge r_2\ge r_3\ge r_4$, and put $R=\sum r_i-2$ and $F_4=R^2+2-\sum r_i^2$. The four-cube comparisons give $F_4\ge0$, $e_4(X(w_0))\ge sR$, and $F(w_0)=F_4+2sR$. The trace bound gives $R\ge1-a-s-y$. Let $J$ be the sum of the mean square moduli of the linear coefficients of all fourth minors of $P(w_0)+zP(v_\perp)$, for Haar unit $v_\perp\perp w_0$. The inherited Cauchy–Binet latitude estimate gives, for either available $K$,
$$
25\mathbb EF\ge F_4+csR+\rho J,\qquad c=2+K/54,\quad\rho=5K/54.
$$
[Gap count, Chern obstruction, and fourth-minor latitude estimate][latitude]

First use $K_0$ and the corresponding $c_0$. Completing the square gives $F_4+\gamma(y-y_0)^2\le L_0$, where
$$
y_0=c_0s/(2\gamma)=149093/536250,\qquad
L_0=B-c_0s(1-A-s)+\gamma y_0^2=10722485897/552123000000.
$$
The square exceeds $L_0$ at the endpoints $y_-=7/50$ and $y_+=83/200$, which straddle $y_0$. Hence $y_-<y<y_+$. The bounds $1-A-s-y\le R\le B/(c_0s)$ then give $R_-<R<R_+$ for $R_-=17/100$, $R_+=241/500$.

Put $b=1/25$ and $t_2=49/50$. If $r_4\ge b$, the comparison vector $(1,1,R-b,b)$ gives $F_4\ge2b(R-b)$. With $R\ge1-A-s-y$, the whole-line minimum of $2b(1-A-s-y-b)+\gamma(y-y_0)^2$ exceeds $L_0$ by $256859623/552123000000$. Thus $f=r_4<b$, and comparison with $(1,1,R-f,f)$ gives $F_4\ge2f(R-f)\ge2(R_--b)f$. If $r_2\le t_2$, comparison with $(1,t_2,1+R-t_2,0)$ gives $F_4\ge2(1-t_2)(t_2-R_+)>L_0$. Both comparison vectors are sorted in the stated ranges and dominate the prefixes at the same sum. Consequently $r_1,r_2>t_2$ and $r_3\ge R-f>R_--b=13/100$. The top four squared singular values therefore form the multiset $(r_1,r_2,s,r_3)$, separated from the fifth $f$. [Sorted comparison vectors][spectrum]

## Ten fourth minors in the same bases

In a fixed pair of singular-vector bases at $w_0$, label the squared diagonal entries $(r_1,r_2,s,r_3,f)$ by occurrence. Write $C=P(v_\perp)$ in these bases and $q_{ij}=\mathbb E|C_{ij}|^2$. The individual cap is $4q_{ij}\le1-|P(w_0)_{ij}|^2$. Both row 5 and column 5 have total mass at least $H=(3-a-\sqrt{y^2+4\Delta/5}-f)/4$.

The eight off-diagonal minors from the earlier proof give weights on $q_{5j},q_{j5}$ for $j\le4$. The weight is the product of the three top-four squared entries other than $j$. Each weight is at least $d=\min(sR,k/2)-sf>0$ for $k=31/125$, since $r_1r_2r_3\ge R-f$. The weights for $j=3,4$ each exceed $t_2^2\min(s,R_--b)>k/2$. In each of the row and column groups the two smaller weights carry total mass at most $1/2$ and the full group carries at least $H-q_{55}$. The eight minors thus contribute at least $k(H-q_{55})-(k/2-d)$. [Entry caps, covariance masses, and off-diagonal minor positions][minors]

Take both principal minors on the sets $\{1,2,i,5\}$ for $i=3,4$. For $z_i=s,r_3$ their linear coefficients are $\sqrt{r_1r_2z_i}\,C_{55}+Z_i$, with
$$
Z_i=\sqrt f\big(\sqrt{r_2z_i}\,C_{11}+\sqrt{r_1z_i}\,C_{22}+\sqrt{r_1r_2}\,C_{ii}\big).
$$
The diagonal caps and the triangle inequality in $L^2$ give $\|Z_i\|_2\le\sqrt f(\sqrt{(1-t_2)z_i}+\tfrac12\sqrt{1-z_i})$. Cauchy–Schwarz makes the squared error at most $(27/100)f$ per minor. In the direct sum of the two $L^2$ spaces apply $\|U+V\|^2\ge\theta\|U\|^2-\theta\|V\|^2/(1-\theta)$, obtained by completing a square, with $\theta=5/8$. The common $C_{55}$ term has squared norm $r_1r_2(s+r_3)q_{55}$ and $\theta t_2^2(s+R_--b)>k$. The principal pair therefore contributes at least $kq_{55}-9f/10$, so
$$
J\ge d+k(H-1/2)-9f/10.
$$
The minor positions are distinct. The fixed bases within the separated top-four cluster allow repeated retained eigenvalues, and the formula also applies at $f=0$.

## Exact interval contradiction

Now use $K_1$. The bound $\sqrt{y^2+4\Delta/5}\le y+2\Delta/(5y_-)$ follows by squaring for $y\ge y_->0$. On inserting the lower bounds for $J$ and $F_4$ in the Haar budget, the coefficients remaining on $\Delta$ and $f$ are respectively
$$
\tfrac56-\rho\tfrac k4\tfrac{2}{5y_-}=\tfrac{69235}{86058}>0,\qquad
2(R_--b)-\rho(s+k/4+9/10)=\tfrac{17561}{307350}>0.
$$
Drop those two terms. Use $a\le A$ in $H$ and $R\ge1-A-s-y$ in the increasing $R$ terms. The necessary inequality is
$$
B\ge\gamma y^2+cs(1-A-s-y)+\rho\left[\tfrac{k}{4}(1-A-y)+\min\{k/2,s(1-A-s-y)\}\right].
$$
The affine terms switch at $y_*=1-A-s-k/(2s)=42953/285000$. The constant term applies to the left and the descending term to the right. On each closed interval clamp the vertex of the resulting convex quadratic to the interval.

| Closed interval | Minimizer | Minimum excess over $B$ |
| --- | --- | --- |
| $[7/50,y_*]$ | $y_*$ | $265434251999/10651521600000$ |
| $[y_*,83/200]$ | $390779/1280625$ | $478470779/6297601500000$ |

Both excesses are positive, excluding every $\tau\ge7177/500$. Compactness of the original feasible Gram set and continuity of the top-five sum give the strict upper bound. The same attaining lower witness leaves the exact maximum open. [Compactness and lower witness][attainment]

## Exact replay

Run `python3 -IBS two_principal_minors.py` from this directory. It checks the ten minor coefficients on exact matrices with distinct and repeated diagonal entries, the input comparisons and the closed-interval inequalities.

[baseline]: https://github.com/the-omega-institute/trureturing-experiments/blob/e08415920876bb3e343870b701a0ea393da1e899/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/entry-cap.md
[gram]: https://github.com/the-omega-institute/trureturing-experiments/blob/e08415920876bb3e343870b701a0ea393da1e899/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/entry-cap.md#L5-L36
[latitude]: https://github.com/the-omega-institute/trureturing-experiments/blob/e08415920876bb3e343870b701a0ea393da1e899/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/entry-cap.md#L38-L79
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/e08415920876bb3e343870b701a0ea393da1e899/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/entry-cap.md#L81-L95
[minors]: https://github.com/the-omega-institute/trureturing-experiments/blob/e08415920876bb3e343870b701a0ea393da1e899/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/entry-cap.md#L97-L110
[attainment]: https://github.com/the-omega-institute/trureturing-experiments/blob/e08415920876bb3e343870b701a0ea393da1e899/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/entry-cap.md#L157
