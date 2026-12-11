# A strict complex five-mode bound of 14.351

Let $M$ be the maximum sum of the five largest eigenvalues over all PSD Grams on $\mathbb C^5\otimes\mathbb C^5$ under the unit product-vector cap. Then
$$
12\le M<14351/1000=14.351.
$$
The skew-mode Gram attains 12. The upper bound uses the reciprocal estimate and the same ten fourth minors as the merged proof, with weights chosen on five marginal-deviation intervals. [Merged proofs and replays](https://github.com/the-omega-institute/trureturing-experiments/tree/a415d9f1552aa051c68a91d339f4efc7aa044b75/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval)

## Crossing and preliminary bounds

Use the merged proof's notation. Suppose the truncated trace is $\tau\ge14351/1000$. Set $A=649/5000$, $B=(50/3)A^2$, $\gamma=25/24$, $s=7/25$, and $h=1-A-s$. The count bounds $2<3-A-A/s$ and $3+A(1/s-1)<4$ give the rank-three Chern obstruction at $s$. At the resulting crossing let $R=\sum_i r_i-2$ after removing the eigenvalue $s$. Then $R\ge h-y$.

For either reciprocal coefficient $K$, the merged Haar and latitude estimates give
$$
B-\gamma y^2-\tfrac56\Delta\ \ge\ 25\mathbb E F
\ \ge\ F_4+(2+K/54)sR+(5K/54)J.
$$

Use the constant reciprocal bound with $v_0=11/50$, which satisfies $6v_0^2>B$, and put $c_0=2+6/(54(3+2v_0))$. The budget gives
$$
F_4+\gamma(y-y_0)^2\le L,\qquad y_0=\frac{c_0s}{2\gamma},\qquad
L=B-c_0sh+\gamma y_0^2.
$$
The squares at $\ell=1/8$ and $u=43/100$ exceed $L$, and $\ell<y_0<u$, so $\ell<y<u$. Also $R\le R_+=(B-\gamma\ell^2)/(c_0s)$. The merged sorted comparison at $t_2=97/100$ gives $r_1,r_2>t_2$ because $2(1-t_2)(t_2-R_+)>L$.

Use the variable reciprocal bound $K(y)=6/D(y)$ from the merged proof, with $v_*=7/40$, $D_0=3+v_*+B/(6v_*)$, and $D(y)=D_0-\gamma y^2/(6v_*)$. For $b=47/1000$, the sorted comparison under $r_4\ge b$ gives $F_4\ge 2b(R-b)$. Substituting this into the budget and dropping its nonnegative $J$ term gives $P_b(y)\le0$, where
$$
P_b(y)=D(y)[\gamma y^2+2s(h-y)+2b(h-y-b)-B]+s(h-y)/9.
$$
On $[\ell,u]$ its certified floor is $43445444114783527183/19364568249600000000000>0$. Thus $f=r_4<b$, and the same sorted comparison gives $F_4\ge 2f(R-f)$. Both $s$ and $r_3\ge R-f$ exceed $b$, so $(r_1,r_2,s,r_3)$ are the top four values by occurrence.

## Interval-specific weights

Fix a closed interval $[l,r]$ from the table and set $R_*=h-r$. Then $R\ge R_*$. In the eight off-diagonal minors, all weights are at least $d=\min\{sR,k/2\}-sf>0$. The four weights attached to the row and column entries at indices 3 and 4 are at least $t_2^2\min(s,R_*-b)\ge k/2$. The other two entries in each group carry mass at most $1/2$, by the individual entry caps. The same covariance bound as in the merged proof gives total mass at least $H=(3-a-\sqrt{y^2+4\Delta/5}-f)/4$ in each of row 5 and column 5. Writing $q_{55}$ for the mass at their shared entry, the eight minors contribute at least $k(H-q_{55})-(k/2-d)$.

The squared norm of the shared-entry term in the two principal minors is $r_1r_2(s+r_3)q_{55}$. Its retained share $\theta$ gives a coefficient at least $\theta t_2^2(s+R_*-b)\ge k$. Each principal minor has squared error at most $f(1/4+1-t_2)$, by the same diagonal caps and Cauchy–Schwarz. The two principal minors together contribute at least $kq_{55}-pf$, where $p=\theta(1/2+2(1-t_2))/(1-\theta)$. Adding gives $J\ge d+k(H-1/2)-pf$.

| Closed interval | $k$ | $\theta$ |
| --- | --- | --- |
| $[1/8,29/100]$ | $411/1000$ | $41/50$ |
| $[29/100,63/200]$ | $191/500$ | $4/5$ |
| $[63/200,67/200]$ | $181/500$ | $79/100$ |
| $[67/200,37/100]$ | $319/1000$ | $3/4$ |
| $[37/100,43/100]$ | $213/1000$ | $63/100$ |

With $\rho=5/(9D(y))\le\rho_r=5/(9D(r))$, use $\sqrt{y^2+4\Delta/5}\le y+2\Delta/(5l)$. After substitution, the coefficients of $\Delta$ and $f$ are bounded below by $5/6-\rho_r k/(10l)$ and $2(R_*-b)-\rho_r(s+k/4+p)$. The replay verifies both are positive on every interval. Dropping the corresponding terms and using $R\ge h-y$ and $a\le A$ yields
$$
0\ge D(y)E_k(y)
=D(y)[\gamma y^2+2s(h-y)-B]
+\frac{s(h-y)+5[k(1-A-y)/4+\min\{k/2,s(h-y)\}]}9.
$$
The two branches agree at $h-k/(2s)$. The replay clips both branches to each closed interval. It uses the minimum endpoint curvature of each quartic, since the second derivative is concave. A derivative of fixed sign gives the minimizing endpoint. Otherwise an interior anchor and the completed-square lower bound give a certified floor. The minimum scaled floor is $769263893327/604800000000000>0$. As $D(y)\le D_0$, the uniform unscaled floor is $769263893327/2081981184000000>0$. This contradiction excludes every feasible truncated trace at or above the cutoff. The merged compactness proof makes the bound strict for the maximum.

Run `python3 -IBS local_minor_weights.py` with the pinned `y_dependent_reciprocal.py` in the same directory. The [exact replay](local_minor_weights.py) uses standard-library fractions and the merged polynomial helpers. [Actual replay output](local-minor-weights.stdout.txt)
