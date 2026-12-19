# A strict complex five-mode bound from a variable reciprocal estimate

For the product-capped complex Gram maximum $M$ in the two-principal-minors proof, $12\le M<28707/2000=14.3535$. This lowers the previous upper cutoff by $1/2000$. The skew-mode witness attains the lower bound. [Two-principal-minors proof][two] · [Witness and compactness][entry]

## Reciprocal estimate

Use the same pencil, Haar budget, and notation $a,y,\Delta,F,e_4,e_5$. Assume $\tau\ge28707/2000$, set $A=1293/10000$, $B=(50/3)A^2$, and keep $\gamma=25/24$. Then $a\le A$, $0\le y\le4A$, and the latitude bound gives $F(w)\le d(y)=B-\gamma y^2$ in every unit direction. Here $y$ is fixed for the chosen pencil. [Haar budget and reciprocal lemma][reciprocal]

Set $v_*=7/40$ and $v(y)=v_*/2+d(y)/(12v_*)$. Then $0<v(y)<1/4$ and
$$
6v(y)^2-d(y)=\frac{(d(y)-6v_*^2)^2}{24v_*^2}\ge0.
$$
For a positive spectrum the reciprocal lemma at $v(y)+\varepsilon$ gives $\sum_i1/\lambda_i>2+3/(v(y)+\varepsilon)$ for sufficiently small $\varepsilon>0$. Passing to the limit gives $\sum_i1/\lambda_i\ge2+3/v(y)$ even when the square vanishes. Using $F\ge2e_4-4e_5$ and $e_5=e_4/(\sum_i1/\lambda_i)$, or $e_5=0$ for a singular spectrum, gives
$$
F\ge K(y)e_4,\qquad K(y)=\frac6{D(y)},\qquad D(y)=3+2v(y)=\frac{2408261}{700000}-\frac{125}{126}y^2.
$$
The preliminary constant $K_0=250/143$ still works since $6(27/125)^2>B$.

## Crossing and minor estimates

Keep $s=57/200$ and put $h=1-A-s$. The count bounds $3-A-A/s>2$ and $3+A(1/s-1)<4$ still give the rank-three obstruction and a crossing. With $R,F_4,J$ as in the crossing proof, use $R\ge h-y$ and
$$
25\mathbb EF\ge F_4+(2+K/54)sR+(5K/54)J
$$
for either coefficient $K$. With $K_0$, set $c_0=2+K_0/54$, $y_0=c_0s/(2\gamma)$, and $L=B-c_0sh+\gamma y_0^2$. Then $F_4+\gamma(y-y_0)^2\le L$. The endpoints $\ell=11/80$ and $u=833/2000$ straddle $y_0$, and $\gamma(y-y_0)^2>L$ at each endpoint, so $\ell<y<u$. The bounds $h-y\le R\le(B-\gamma y^2)/(c_0s)$ give $R_-=3383/20000<R<R_+=9/20$. With $t_2=49/50$, the same sorted comparison gives $r_1,r_2>t_2$ since $2(1-t_2)(t_2-R_+)>L$. [Crossing and sorted comparisons][crossing]

For $b=1/25$, the comparison at $r_4\ge b$ gives $F_4\ge2b(R-b)$. Using $K(y)$, $R\ge h-y$, and $J,\Delta\ge0$ would give $P_b(y)\le0$, where
$$
P_b(y)=D(y)[\gamma y^2+2s(h-y)+2b(h-y-b)-B]+\frac{s(h-y)}9.
$$
The first row below excludes this, so $f=r_4<b$, $F_4\ge2(R_--b)f$, and $r_3\ge R-f>R_--b$. For $k=31/125$ and $\theta=5/8$, the same ten-minor estimate now gives
$$
J\ge\min\{sR,k/2\}-sf+k(H-1/2)-9f/10,
\qquad H=\frac{3-a-\sqrt{y^2+4\Delta/5}-f}{4}.
$$
The replay checks the weight and separation inequalities at the new $R_-$. [Ten minor positions and majorants][minors] · [Shared checker][checker]

Use $\sqrt{y^2+4\Delta/5}\le y+2\Delta/(5\ell)$ and $\rho=5K(y)/54<5/27$. The coefficients of $\Delta$ and $f$ in the resulting lower bound on the excess are respectively $5/6-\rho k/(10\ell)$ and $2(R_--b)-\rho(s+k/4+9/10)$, both positive. Dropping them and using $a\le A$ and $R\ge h-y$ gives $E(y)\le0$, where
$$
D(y)E(y)=D(y)[\gamma y^2+2s(h-y)-B]
+\frac{s(h-y)+5\left[\frac{k}{4}(1-A-y)+\min\{k/2,s(h-y)\}\right]}9.
$$

## Exact closed intervals

The two choices in the affine minimum agree at $x=h-k/(2s)=85849/570000$. The constant applies on $[\ell,x]$ and the descending term on $[x,u]$. These closed intervals cover $[\ell,u]$. Each polynomial below has concave second derivative with a positive lower bound $\mu$ given by the smaller endpoint value. For an interior anchor $z$, integrating $P''\ge\mu$ and completing the square gives $P(y)\ge P(z)-P'(z)^2/(2\mu)$. On the constant branch $P'(x)<0$, so its minimum is at $x$.

| Polynomial | Closed interval | Anchor or endpoint | Exact lower bound |
| --- | --- | --- | --- |
| $P_b$ | $[11/80,833/2000]$ | $317/1000$ | $11336145589384547251/94102083331200000000000$ |
| $DE$, constant | $[11/80,85849/570000]$ | $x$ | $48740891111560059953/583704631296000000000$ |
| $DE$, descending | $[85849/570000,833/2000]$ | $38/125$ | $125028228377327437/5779222230600000000000$ |

Since $0<D(y)\le D(0)$, the last two rows give $E(y)\ge5436009929449019/864464317284906000000>0$. This excludes every feasible $\tau\ge28707/2000$. Compactness gives the strict bound on the attained maximum.

Run `python3 -IBS y_dependent_reciprocal.py` in this directory to replay the changed rational inequalities. [Exact replay](y_dependent_reciprocal.py)

[two]: https://github.com/the-omega-institute/trureturing-experiments/blob/7af092a64a347b528eed4427e5b232e4a15c267d/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/two-principal-minors.md
[entry]: https://github.com/the-omega-institute/trureturing-experiments/blob/e08415920876bb3e343870b701a0ea393da1e899/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/entry-cap.md
[reciprocal]: https://github.com/the-omega-institute/trureturing-experiments/blob/7af092a64a347b528eed4427e5b232e4a15c267d/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/two-principal-minors.md#L5-L19
[crossing]: https://github.com/the-omega-institute/trureturing-experiments/blob/7af092a64a347b528eed4427e5b232e4a15c267d/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/two-principal-minors.md#L21-L36
[minors]: https://github.com/the-omega-institute/trureturing-experiments/blob/7af092a64a347b528eed4427e5b232e4a15c267d/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/two-principal-minors.md#L38-L52
[checker]: https://github.com/the-omega-institute/trureturing-experiments/blob/7af092a64a347b528eed4427e5b232e4a15c267d/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/two_principal_minors.py
