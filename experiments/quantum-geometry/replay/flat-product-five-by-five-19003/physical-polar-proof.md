# Orthogonal polar factor trace exclusion

Let a real symmetric PSD Gram on `R^5 ⊗ R^5` satisfy the unit product cap for all real unit input pairs. Use any leading-five spectral factor, with raw eigenvalues ordered with multiplicity and padded by zeros, and assume their sum is at least `19003/1000`. There is no hypothesis of rank five, flatness, trace normalization, or PPT on the original Gram.

Use the R117 bottom collision coordinates `s=sqrt(4-lambda_1)`, `t=sigma_5(P)^2=sigma_4(P)^2`, `r=1-sigma_3(P)^2`. At any actual unit collision use R154 in a full common real SVD frame. It supplies an orthogonal unit coefficient direction with slice `W=H+K`, where `H` is symmetric and `K` is skew of rank at most two. The joint product cap for the two orthonormal directions gives the sign with `H+K`. The transpose gives the sign with `H-K`. Use the same supported real contraction `L` to represent `H`, including saturated diagonal entries of `P`. The R127/R129 estimates below refer to this same contraction and pair.

Write `J={1,2}`, `i=3`, `B={4,5}`, and `E={3,4,5}`. Set `d=1-t`, `h=3/1000+3s²`, `D=2-p_1²-p_2²`, `k=2t-r`, and `x=||P||_F²+||W||_F²-7-h`. The other three coefficient directions contribute at most `3(4-s²)`, so `x≥0`. The same-spectrum R101 bound gives `lambda_4<7957/2000`, since its contrary guard would imply `lambda_5≤5128/1721<3` while `lambda_5≥19003/1000-4(4-s²)>3`. Thus `Gamma≥(3+h+43/2000)I` for the actual Frobenius covariance compression `Gamma` of `P,W`.

## Completion trace from the three-dimensional orthogonal polar factor

Put `M=L_EE`, `a=L_Bi`, `b=(L_iB)^T`, `omega=(a+b)/2`, `z=(a-b)/2`. Define the inherited completion quantities
[
F=\sqrt{dr}-\sqrt{t(1-r)}-(r-t),\quad
m_b=F(1-(\|a\|^2+\|b\|^2)/2)+2\sqrt{dr}\|z\|^2,\quad
f=m_b/(F-h).
]
The R127 budget is
[
x+\ell+\mu_i V_i/2+\mu_B V_B/2+S_R+S_C\le(1-f)(F-h)\le R.
]
Here `V_i,V_B` sum the squared entries of the two directed coupling blocks for each part of E, and `S_R,S_C` are the weighted row and column contraction defects with the existing positive weights `rho,gamma`. The R129 enclosures give `||omega||≥om`, `||z||≤sz`, and `|L_ii|≤sm` on each band.

Averaging the exact row and column expressions for the loss of `M` gives
[
\operatorname{tr}(I-M^TM)
=\tfrac12\operatorname{tr}(I-LL^T)_{EE}
+\tfrac12\operatorname{tr}(I-L^TL)_{EE}
+(V_i+V_B)/2.
]
Consequently this loss is at most `delta=R max(1/(2rho_i),1/(2rho_B),1/(2gamma_i),1/(2gamma_B),1/mu_i,1/mu_B)`, using the directed band constants. For `delta<1`, the orthogonal polar factor `O` of `M` satisfies
[
\|O-M\|_* = \sum_j(1-\sigma_j(M))
\le \frac{\delta}{1+\sqrt{1-\delta}}\le e.
]
The bound on the trace error is `e`. Each of the symmetrized and antisymmetrized off-diagonal column errors has Euclidean norm at most `e/2`. In fact its pairing with any unit vector in B is the pairing of `O-M` with a symmetric or skew matrix supported on that vector and `e_i`, with operator norm exactly `1/2`. Thus the orthogonal factor has symmetric block norm at least `u=om-e/2>0` and skew block norm at most `v=sz+e/2`.

Let `Q=det(O) O ∈ SO(3)`, with unit rotation axis `n` and cosine `c`. Let `alpha=n_i²`. Multiplying by the determinant leaves the two block norms unchanged. The symmetric and skew block norms of `Q` are
[
u_Q=(1-c)\sqrt{\alpha(1-\alpha)},\qquad v_Q=\sqrt{1-c^2}\sqrt{1-\alpha}.
]
Since `u_Q≥u>0`, `alpha∈(0,1)` and `c<1`. The inequality `1-c≤2` gives `alpha≤(1+sqrt(1-u²))/2`. Moreover `(1+c)/(1-c)=alpha (v_Q/u_Q)^2`, including the half-turn case. If `q` is an upper bound on this ratio, then `tr Q=1+2c≤(3q-1)/(1+q)`. Whenever `(1-3q)/(1+q)-e>0` this supplies a lower bound of that amount on `|tr M|`. The diagonal completion gives
[
T_E=\operatorname{tr}(P_E H_{EE})
=\sqrt{t(1-t)}\operatorname{tr}M+
(\sqrt{r(1-r)}-\sqrt{t(1-t)})L_{ii}.
]
The replay uses this expression with the lower enclosure for the first weight, the upper enclosure for the nonnegative difference, and `sm`. The earlier diagonal-entry trace bound is evaluated only as a comparison. The R127/R129 singular floor `g` and coupling constant `G` supply the inherited bound `|T_J|²≤D(R-x)[1+(1+G)/g²]`.

## Rational contradiction

Let `C=T_E+T_J` be the physical off-diagonal covariance. Both diagonal entries of `Gamma-(3+h+43/2000)I` must be nonnegative and the determinant inequality requires `C²≤(B_+-D)(A_++D+x)`, where `A_+,B_+` are the usual outward upper endpoints. Hence `0≤D≤B_+`. On any band `[left,right]`, set `p=B_+-left`, `a=A_++left`, `b=right [1+(1+G)/g²]`. Since `A_+>B_+`, the product is decreasing in D for `x≥0`. The triangle inequality then gives
[
|T_E|\le\sqrt{p(a+x)}+\sqrt{b(R-x)},\quad 0\le x\le R.
]
Its maximum is `sqrt(pa)+sqrt(bR)` if `ba≥pR`. Otherwise its maximum is `sqrt((p+b)(a+R))`, by Cauchy–Schwarz and the equality condition. The replay encloses the maximum from above and checks each strict margin by rational squaring as well. The target is greater than `1/20` on each certified band, so the determinant would be strictly less than `-1/400` under nonnegative physical diagonals. A negative diagonal already contradicts the physical floor.

Each closed proof domain is an R115 parent. Only leaves in the authenticated post-6,083 canonical residual transfer. The replay checks their exact row bytes and decodes their open R116 markers. The statement is pointwise on the closed domains and includes their boundaries. This is a classical argument with an exact Python arithmetic and partition replay.
