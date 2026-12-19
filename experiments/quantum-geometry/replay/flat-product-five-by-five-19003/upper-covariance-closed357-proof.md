# Closed batch exclusion at the R147 shift

Under the exact R147 local premises reproduced in the result, every one of the 357 eligible closed post-558 cells forces `lambda_max(Gamma_2) > 4-s^2 + 1/80`. This contradicts the physical compression `Gamma_2 <= (4-s^2)I`. The ambient score premise is inclusive at `19003/1000`. The tag keys (49179,""), (53420,""), and (52768,"") are outside the claim. There is no unresolved subbox among the eligible cells.

## Shared geometry and covariance

Use the verified parent127 completion and trace inequalities in the common physical frame. The two slices come from orthonormal coefficient directions. Set `d=1-t`, `k=2t-r`, `h=3/1000+3s^2`, `Lambda=4-s^2`, `D=2-p_1^2-p_2^2`, and `x0=q+w^2-7-h>=0`, where `q=3+k-D` and `w^2=||W||_F^2`. Then `Gamma_2=[[q,C],[C,w^2]]` and `C=T_E+T_J`. The assumption `Gamma_2 <= (Lambda+delta)I` with `delta=1/80` gives
```
a = 1-k-s^2+delta
b = k-3/1000-4s^2+delta
0 <= D <= b
|C|^2 <= (a+D)(b-D-x0) <= (a+D)(b-D).
```
Both exact diagonal deficits are nonnegative. For a closed coordinate box let `kmax=2*t_hi-r_lo`. Replacing s by s_lo weakly increases both nonnegative factors in the last product. With s fixed at s_lo and k varying from its actual value up to kmax, the derivative of that product in k is `a-b+2D`, which is at least `A-B>0` where
```
A=1-kmax-s_lo^2+delta
B=kmax-3/1000-4s_lo^2+delta.
```
Thus `|C|^2 <= Q_det(D)=(A+D)(B-D)` on `0<=D<=B`. Moving k in both factors together preserves their dependence. The checker verifies `A>B>0` and `B<min(t_lo,r_lo,1/2)` for each box.

Use the same completion L and skew witness in all estimates. In the parent127 notation set `a_L=L_Bi`, `b_L=(L_iB)^T`, `omega=(a_L+b_L)/2`, `z=(a_L-b_L)/2`, `m0=1-(||a_L||^2+||b_L||^2)/2`, `alpha_point=sqrt(dr)`, `F=alpha_point-sqrt(t(1-r))-(r-t)`, and `eps=F-h`. The inherited shared budget is
```
x0 + ell + mu_i V_i/2 + mu_B V_B/2 + S_R + S_C <= R
m_b = F m0 + 2 alpha_point ||z||^2
R = eps-m_b.
```
The coordinate and penalty guards give `eps>0`, `F<2 alpha_point` and nonnegativity of all left-hand terms. Thus `f=m_b/eps` is in [0,1]. Introduce the fraction `chi=2 alpha_point ||z||^2/m_b` when `m_b>0`, and `chi=0` when `m_b=0`. Then `chi in [0,1]`, `m0=(1-chi)m_b/F`, and `||z||^2=chi*m_b/(2 alpha_point)`, including at zero cost.

On a closed parameter band, use `Rhat=(1-f_lo)eps_hi`, `M=f_hi*eps_hi/(eps_hi+h_lo)` and `Z=f_hi*eps_hi/(2 alpha_lo)`. These are upper bounds on R, m_b/F and m_b/(2 alpha_point), respectively. The exact guard is `M>=2Z`. Consequently the following are simultaneous upper bounds and keep the same cost allocation in the two sums.
```
m0hat = (1-chi_lo)M
m1hat = (1-chi_lo)M + chi_lo Z     >= m0+||z||^2
m2hat = (1-chi_lo)M + 2 chi_lo Z   >= m0+2||z||^2
z2hat = chi_hi Z                  >= ||z||^2.
```
The two sums use the lower endpoint of chi because the corresponding affine bounds are nonincreasing.

## Refined trace bounds

Take `n=omega/||omega||` and n' perpendicular in the trailing two-dimensional block B. Then `||omega||^2=1-m0-||z||^2`. Averaging the row and column squared norms at i shows `L_ii^2+V_i/2<=m0`. At n the averaged contribution from i is `||omega||^2+|n^T z|^2`. Contraction gives `L_nn^2+(L_nn'^2+L_n'n^2)/2<=m0+||z||^2`. The skew part of L_BB has operator norm at most the square root of this last upper bound. At n' the i contribution is `|n'^T z|^2`. Adding the n,n' terms bounds the total of those contributions by `m0+2||z||^2`. The averaged J contribution plus the averaged row and column deficits at n' is bounded by `R max(1/mu_B,1/(2rho_B),1/(2gamma_B))) using the same shared budget. Hence the checker uses
```
Tlo=1-m2hat-Rhat*max(1/mu_B_lo,1/(2rho_B_lo),1/(2gamma_B_lo))
```
as a lower bound on `L_n'n'^2`.

In the parent127 mixed-product identity at i and v, for v in {n,n'}, the earlier proof divides by `||omega||`. Its omitted J term is bounded by `sqrt(V_i V_B)/2 <= min(R/(2sqrt(mu_i mu_B)),sqrt(m0 R/mu_B))`, using `V_i/2<=m0` for the second bound. The skew term is bounded by `sqrt(m0+||z||^2)||z||`. Thus the certified upper bound e_s on both `|L_ii+L_nn|` and `|(L_BB+L_BB^T)_n'n/2|` uses
```
(Rhat*max(1/(4sqrt(rho_i rho_B)),1/(4sqrt(gamma_i gamma_B)))
 + min(Rhat/(2sqrt(mu_i mu_B)),sqrt(m0hat Rhat/mu_B))
 + sqrt(m1hat)*sqrt(z2hat))/sqrt(1-m1hat).
```
Use lower bounds on all denominator coefficients and outward roots. In both inherited trace formulas use `|L_ii|<=sqrt(m0hat)`. In the inherited off-diagonal bound use `||omega||>=sqrt(1-m1hat)`; the remaining perturbation uses `||z||<=sqrt(z2hat)` and e_s. This yields a lower bound g on the smallest singular value of H_EE and a lower bound floor on `|T_E|` by the parent127 block estimates. In particular the latter is the downward enclosure of `b_t sqrt(Tlo)-Delta sqrt(m0hat)-b_t e_s`, using the lower b_t in the positive term and upper b_t in the subtracted term. The inherited product-cap estimate for `T_J` now gives `|T_J|^2 <= D(R-x0)(1+(1+G)/g^2) <= VD`, using the directed G upper bound and Rhat. Penalties use the upper endpoint of D in each band, as in parent127. The checker uses parent129's directed coordinate enclosures with the displayed common-k correction to A and verifies every denominator, penalty, square-root domain and geometric guard.

## Exact determinant test and cover

On each band [Dlo,Dhi], take its midpoint d0 and a positive rational p obtained by rounding `sqrt(Q_det(d0))` upward. Concavity of the quadratic gives `Q_det(D)<=Q_det(d0)-(A-B+2*d0)(D-d0)`. The square `(sqrt(Q_det(D))-p)^2>=0` implies `sqrt(Q_det(D))<=(p+Q_det(D)/p)/2`. Combining the two bounds gives `sqrt(Q_det(D))<=intercept-slope*D` with `slope=(A-B+2*d0)/(2*p)>0` and `intercept=(p+Q_det(d0)/p)/2+slope*d0`. Therefore `|T_E| <= intercept-slope*D+sqrt(VD)`. For V>0, the upper function is concave with interior stationary point at `V/(4*slope^2)`. Clamp this value to the band, including the D=0 endpoint by continuity. The checker verifies that floor exceeds the directed maximum by more than 1/10^8. It also verifies the corresponding positive rational squared surplus after subtracting 1/10^8. The strict inequality contradicts `|T_E|>=floor`.

The fixed plan lists 14 closed coordinate boxes, their exported tag keys in native order, and binary addresses of their parameter bands. The initial parameter box for each is `[0,B] x [0,1] x [0,1]` in the order D,f,chi. Split cyclically in f,chi,D, letting 0 and 1 denote the closed lower and upper halves respectively. The checker verifies a prefix-free set of binary addresses with sum of `2^(-address length)` equal to one. At maximal depth the descendants of those addresses partition all binary words, proving exact cover by the closed leaves including shared boundaries. The rational box volumes separately sum to B. Each eligible archive row is contained in its assigned closed coordinate box. The checker verifies equality of the assigned tag set and the exact eligible archive set. Membership uses both the landed parent129 stream and the original projection stream. Every one of the 764 terminal parameter bands satisfies the same determinant test. The minimum directed margin lies in [439090,439091]/10^12.

## Native replay

Apply the experiment patch after the tag 53420 continuation. Run
`python3 -IBS replay.py --scratch <private-directory> --inputs <core-directory> --overlay-inputs <overlay-directory> --r148-closed-batch`
with the same pinned bundles as the existing replay. The stage records both source row
memberships, the ordered subtraction of the selected rows, the exact rational minimum,
and the whole-partition accounting. Tag 52768 is a separate exclusion and remains
in the residual of this replay mode. The global inclusive threshold remains open.
