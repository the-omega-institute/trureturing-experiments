# Strict complex raw Gram bound \(179227/12500\)

For a Hermitian PSD Gram on \(\mathbb C^5\otimes\mathbb C^5\) with expectation at most one on every unit complex product, the maximum top-five eigenvalue sum satisfies \(M_{\mathbb C}<179227/12500=14.33816\). The final crossing level is \(5427/20000\). A second certificate at the original crossing level \(69/250\) gives \(M_{\mathbb C}<1433857/100000\).

[Complementary Haar proof](complementary-haar.md) · [Earlier latitude bound](adjugate-cutoff.md)

## Preliminary window and two crossings

For a trial trace \(\tau_*\), set \(A=3-\tau_*/5\), \(B=50A^2/3\) and \(\gamma=25/24\). A hypothetical Gram above trial supplies a cap-preserving rank-five truncation with trace \(\tau\ge\tau_*\), \(0\le a=3-\tau/5\le A\). Choose the least-spread coefficient orientation once. Its Haar parameters \(y,\Delta\) satisfy \(25\mathbb E F=50a^2/3-\gamma y^2-5\Delta/6\), \(F,\Delta\ge0\), and \(y\le4A\). For any \(0<s<1/2\), the checks \(2<3-A-A/s\) and \(3+A(1/s-1)<4\) force count three if the spectrum avoids \(s\). The #3414 rank-three Chern obstruction then gives a crossing.

At a crossing of level \(s\), put \(h_s=1-A-s\) and label the four other squared values by occurrences \(r_1\ge r_2\ge r_3\ge f\). Write \(R=\sum r_i+f-2\), with the sum here over \(i=1,2,3\). The trace bound gives \(R\ge h_s-y>0\) using \(1-5A-s>0\). The four-mode defect \(F_4=2+R^2-r_1^2-r_2^2-r_3^2-f^2\) is nonnegative. The constant term \(e_4\ge sR\) follows by minimizing the third elementary symmetric polynomial of the four entries at fixed sum. Two fractional entries of fixed sum can move to an endpoint without increasing this polynomial, since their product has a nonnegative coefficient. The filled spectrum gives at least \(R\) for all \(0\le R\le2\).

The constant reciprocal check \(6(9/40)^2>B\) gives
\[
 F_4+\tfrac56\Delta+\gamma y^2+c(s)R\le B,\qquad
 c(s)=s(2+1/[9(3+9/20)]) .
\]
At \(s_0=69/250\) the quadratic \(\gamma y^2+c(s_0)(h_{s_0}-y)-B\) has its vertex between \(2/25\) and \(23/50\) and is positive at both endpoints. At the main trial its endpoint excesses are \(126087/78125000\) and \(6261007/2812500000\). This restricts \(y\) for the chosen pencil. The final level \(s\) can cross at a different direction of the same pencil, with the same \(a,y,\Delta\).

At the final crossing the same preliminary inequality gives \(R\le(B-\gamma y^2)/c(s)<13/25\) and \(F_4+5\Delta/6\le D_*=B-c(s)h_s+c(s)^2/(4\gamma)\). At the main point the replay checks \(R\le1025493778/1981734375\) and \(D_*=287156993221/7935000000000\). For \(d=1/20\), the vector \((1,1-d,R+d,0)\) is sorted and majorizes the four modes if \(\delta=2-r_1-r_2\ge d\). This would force \(F_4\ge2d(1-d-R)>D_*\). Hence \(\delta<d\) and \(\Delta<6/125\). These checks use the final level.

## Parametric changes to the latitude bound

Use \(h=h_s,\ W=R-f,\ w=h-y-f,\ z=R-h+y\). In the variable reciprocal bound let \(\rho(y)=5/[9(3+7/40+(B-\gamma y^2)/(21/20))]\). The replay checks \(0<7/80+(B-\gamma y^2)/(21/10)<1/4\) by \(0\le y\le4A\) and the upper check at zero. The necessary latitude excess is
\[
 \mathcal E=\gamma y^2-B+\tfrac56\Delta+F_4+2sR+
       \rho(y)(e_4/5+J_1+5J_2)\le0.
\]
The Haar weights arise from the same node and degree as in #3414 and #3417.

For \(f\le b_0=9/100\), the guards give \(w>0,\ f<s,\ r_1,r_2>s,\ s+r_3<1\), and \(0\le H_5-1/2\le1/4\) for \(H_5=(3-a-\sqrt{y^2+4\Delta/5}-f)/4\). The first-order comparison uses the principal cofactor combination from #3414 with Young share \(\theta=19/20\) and \(m_1=\min(s(1-\delta),W)\). Its coefficient on \(q_{55}\), relative to \(2m_1\), has lower bound
\[
 \frac{25\theta}{8}\frac{\max(s,W)}{1/8+s+W+\delta+9f/4}
 \ge\frac{N_0+\eta(s)}{N_0+\delta+9f/4},\quad
 N_0=1/8+2s,\quad \eta(s)=25\theta s/8-N_0.
\]
The weighted principal-minor estimate gives \(25\theta p/(8m_1\mathcal N)\) with \(p\ge sW\), \(m_1\le\min(s,W)\), and \(\mathcal N\le1/8+s+W+\delta+9f/4\). The middle ratio is minimized at \(W=s\). Since \(q_{55}\le1/4\) and \(m_1\le s\), the uncancelled cost is at most \(\lambda(s)[\delta+(9f/4-\eta(s))_+]\), where \(\lambda(s)=s/(2N_0)\). This yields the first-order lower bound with \(c_1(s)=s/2+\lambda(s)+[\theta/(1-\theta)]9sb_0/[32(1-d)]\) as the \(\delta\) cost. The spectral coefficient in \(e_4\ge sR+[1+(2-d)s]fW\) and the retained gain \((m_1-sW)(1-Q)\) likewise use the final \(s\). The full-pencil upper bound on \(Q\) uses the two top modes and the last mode, as derived below.

For \(f\le21/1000\), keep the complementary Haar quadratic bound and the centered Gram pairing estimate. In the cancellation coefficient of \(J_2\), the inverse norm is bounded by \(1/\sqrt{\min(s,w)}\) and
\[
 \|t\|_{\rm coeff}\le
 (1/s-1)\sqrt{2\delta}+\sqrt{5yz/4}/s+
 \frac{\sqrt{1-w}}{s\sqrt w}(|s-w|+\delta+z).
\]
The subtracted Frobenius pairing divided by \(s\) cancels the entry at the final crossing. The centered Gram off-diagonal bound, Haar tensor restriction factors and shared signal-complement moment relation are independent of the level. On each tile the verifier checks the same trace interval and monotonicity conditions before using the correlated amplitude estimate. It adds the first- and second-order root losses in the same \(\sqrt\delta\) before completing squares with the shared slack credits. Using exact interval endpoints, it takes both children of every bisection and accepts a tile only on strict rational positivity above the requested margin.

For \(21/1000\le f\le9/100\) drop the two gains and check the two endpoints. On both branches of \(w\mapsto\min(s,w)(w+s)/2\) the scalar floor has quadratic coefficient at most \(-2+\rho(y)/2<0\) in \(f\). The slopes jump down at \(w=s\) and \(9f/4=\eta(s)\), establishing concavity. For \(f\ge b_0\) the four-mode inequality gives \(F_4\ge2b_0(R-b_0)+[2(1-13/25-d)-d/2]\delta\). When \(f\le R/2\), use monotonicity of \(2f(R-f)\) there. When \(f>R/2\), the order \(f\le r_3\) implies \(f\le(R+\delta)/2\) and \(2f(R-f)\ge R^2/2-\delta^2/2\). Also \(W\ge(R-\delta)/2>0\). The eight off-diagonal first-order weights are at least \(p=r_1r_2sr_3\ge sW\) and \(q_{55}\le(1-f)/4\). Their contribution implies \(J_1\ge s(R-\delta)(2-A-y-5\Delta)/4\). Replace \(R\) by \(h-y\) using positivity of the second factor, then absorb the resulting \(\delta,\Delta\) costs with the verified credits. This cap argument allows \(f\ge s\).

## Independent complex directions

Let \(\|P(z)\|_{\rm op}\le\|z\|\) and fix a unit coefficient direction \(w_0\). Use left and right singular frames in which \(P(w_0)=D\) is diagonal and nonnegative. Let \(T\) be the subspace of the two selected singular indices and \(L=T^\perp\) in each frame. For independent unit \(x,y\in T\) and \(\ell,r\in L\), put \(\alpha=|x^*Dy|\), \(\beta=|\ell^*Dr|\). On \(w_0^\perp\) let \(u\) and \(v\) denote the coefficient lists of \(x^*P(\cdot)r\) and \(\ell^*P(\cdot)y\). Coefficient lists are columns of the entries in the linear forms \(\sum_j u_j z_j\), and the inner product of lists is conjugate-linear in the first argument. Then
\[
 \alpha\beta+|u^*v|
 \le \sqrt{(1-\alpha^2)(1-\beta^2)}
    +\sqrt{(1-\|u\|^2)(1-\|v\|^2)}. \tag{1}
\]
Indeed, the compression in the two frames \((x,\ell)\), \((y,r)\) is capped. At \(w_0\) both off-diagonal coefficients vanish because \(D\) preserves the two coordinate subspaces. Rephase the vectors in the frames so that the diagonal coefficients are nonnegative. The rephasing preserves the two norms and \(|u^*v|\). For left and right test coordinates \((1,R e^{i\theta})\) and \((1,S e^{i\theta})\), average the squared coefficient norm in the cap over both simultaneous signs of the second coordinates. Its even terms contribute at least \((\alpha+\beta RS)^2\), and its odd terms have maximum \(S^2\|u\|^2+R^2\|v\|^2+2RS|u^*v|\) over \(\theta\). Divide the gap by \(2RS\) and take the independent infima over \(RS\) and \(R/S\). The scalar identity \(\inf_{t>0}(A/t+Bt)=2\sqrt{AB}\) covers zero deficiencies by limits.

The cap equivalently says that \(|\xi^{\mathsf T}P(z)\eta|\le\|\xi\|\|z\|\|\eta\|\) for all complex vectors, via \(\xi=\bar x\) in the operator pairing. Thus (1) holds in each of the three pencil orientations obtained by choosing the coefficient leg of the same trilinear form. The singular frames and \(w_0\) may be chosen independently in each orientation.

## The symmetric part and the linear fourth minors

For a fixed bottom singular pair \(e_5\) with singular value \(b\), let \(A=[u_1,u_2]\) and \(B=[v_1,v_2]\) on \(w_0^\perp\), where \(u_i\) lists \(P_{i5}\) and \(v_i\) lists \(P_{5i}\). Define \(C=A^*B\), \(S_C=(C+C^{\mathsf T})/2\), and \(Q=(\|A\|_F^2+\|B\|_F^2)/4\). The latter is the normalized first-order mass in the latitude budget. Let \(d_1,d_2\) be the selected singular values and \(\bar d=(d_1+d_2)/2\). Then
\[
 \boxed{\quad Q+\tfrac12\|S_C\|_*
   \le 1-b\bar d+\sqrt{(1-b^2)(1-\bar d^2)}.\quad} \tag{2}
\]
Here \(\|\cdot\|_*\) is the sum of singular values. A common unitary change of top coordinates \(U\) sends \(C\) to \(U^{\mathsf T}CU\), so \(\|S_C\|_*\) is invariant under such a change. For a common unit top direction \(x\) in the identified singular coordinates, \(u=A\bar x\), \(v=Bx\) and \(u^*v=x^{\mathsf T}Cx=x^{\mathsf T}S_Cx\). Write \(d_x=x^*Dx\) and \(\phi(t)=1-bt+\sqrt{1-b^2}\sqrt{1-t^2}\). Apply (1) and the arithmetic-geometric mean bound on the two entry deficiencies to obtain
\[
 \tfrac12(\|A\bar x\|^2+\|Bx\|^2)+|x^{\mathsf T}S_Cx|\le\phi(d_x).
\]
There is an orthonormal pair \(x,y\) with \(|x^{\mathsf T}S_Cx|+|y^{\mathsf T}S_Cy|=\|S_C\|_*\). To see this, maximize \(|x^{\mathsf T}S_Cx|\) on the sphere. If its maximum is zero, polarization gives \(S_C=0\). Otherwise stationarity of the squared modulus along \(x\cos t+e^{i\theta}y\sin t\) for every \(\theta\) gives \(x^{\mathsf T}S_Cy=0\). The unitary congruence with columns \(x,y\) gives a diagonal matrix with the same singular values. Summing and using the concavity of \(\phi\) with \(d_x+d_y=2\bar d\) proves (2).

For \(r_i=d_i^2\), \(\delta=2-r_1-r_2\) and \(f=b^2\), one has \(\bar d\ge(1+\sqrt{1-\delta})/2\) when \(\delta\le1\), by \(r_1r_2\ge1-\delta\) and squaring \(d_1+d_2\). In the R239 latitude estimate the new inequality gives an off-diagonal linear fourth-minor gain over the R235 floor of at least
\[
 (m_1-sW)\left(b\bar d-\sqrt{(1-b^2)(1-\bar d^2)}
                         +\tfrac12\|S_C\|_*\right)_+ .
\]
This follows directly from (2), the individual entry bound \(Q\le1\), and the nonnegative coefficient \(m_1-sW\) of \(1-Q\) in the latitude budget. The formula may be used together with the independent scalar floor by taking their maximum.


## Centered Gram and interval estimates

For the centered coefficient Gram, write \(G-mI=\left(\begin{smallmatrix}\alpha&\beta^*\\\beta&T_\perp\end{smallmatrix}\right)\) relative to \(w_0\oplus w_0^\perp\). Here \(\alpha=-y+\epsilon\), where \(\epsilon=z-(A-a)\in[0,z]\), and \(\operatorname{tr}T_\perp=-\alpha\). Because \(\|T_\perp\|_F^2\ge\alpha^2/4\),
\[
 \|\beta\|^2\le\tfrac58(y^2-\alpha^2)
 =\tfrac54 y\epsilon-\tfrac58\epsilon^2\le\tfrac54 yz .
\]
This bounds the squared norm of the functional \(\langle P(w_0),P(\cdot)\rangle_F\). Subtracting that functional divided by \(s\) from \(t\) cancels the third diagonal entry. The entry caps give
\[
 \|t\|_{\rm coeff}\le(1/s-1)\sqrt{2\delta}
    +\frac{\sqrt{5yz/4}}s+
    \frac{\sqrt{1-w}}{s\sqrt w}(|s-w|+\delta+z).
\]
For \(x=2-A-y_u-f_u,\ \ell=2/(5y_l),\ \xi=x-\ell\Delta\), the Gram traces of \(U,V\) on \(K\) are at least \(\xi\). With \(H_0(u)=(u^2+(u-1)^2)/12\), the complementary Haar moment gives the simultaneous bounds
\[
 \|g\|_2^2\ge H_0(\xi),\quad
 \|c\|_2^2\le1-2\xi/3+\|g\|_2^2,\quad
 \|c\|_2^2\le((3-\xi)^2+1+(2-\xi)^2)/12.
\]
The constant part of the cancellation coefficient has outward upper bound \(\Theta\) from the tile endpoints. When \(\Theta\le1\) and \(\Theta^2H_0(x)\le H_0(3-x)\), the first two bounds give amplitude at least \(\sqrt{H_0(x)}-\Theta\sqrt{H_0(3-x)}-(5/12)(1+\Theta)\ell\Delta\) by monotone substitution and the \(1/\sqrt6\) Lipschitz constants of the two roots. The third bound controls the remaining terms involving \(\delta,z\). [Complementary Haar derivation](complementary-haar.md#joint-haar-moments)

The resulting quadratic budget term is at least \(L(q-e)_+^2\), with \(L=3\rho(y_l)sw_l\), directed lower intercept \(q\), and nonnegative loss \(e\) linear in \(\Delta,\delta,z,\sqrt{\delta},\sqrt z\). The verifier takes supporting lines \(2u(q-e)-u^2\) at \(u=q_+\) and \(9q_+/10\). It preserves \(2(s+f_l)z\) from \(2sR+2fW\), and the tile-specific credit \(2(1-R_u+f_l-d)-\rho(y_u)c_1\) on \(\delta\). It sums the root losses from \(J_1,J_2\) before applying \(b v-c\sqrt v\ge-c^2/(4b)\) for \(v\ge0,\ b>0\). The scalar and quadratic-only floors are available on the same tiles.


## Exact replay and scope

| Trial | Final crossing | Strict uniform excess | Closed tiles and endpoint checks |
| --- | --- | --- | --- |
| \(179227/12500\) | \(5427/20000\) | \(1/50000\) | 12,437 |
| \(71691/5000\) | \(543/2000\) | \(1/20000\) | 9,703 |
| \(1433857/100000\) | \(69/250\) | \(1/50000\) | 3,708 |

The strongest trial uses 3,991, 8,400 and 8 tiles for the three joint subranges of \([0,21/1000]\), 30 and 7 intervals for the concavity endpoints, and 1 interval for the cap. Its smallest rounded-down floor is \(1250021/62500000000\). At \((y,f)=(8/25,1/200)\) the scalar floor alone is negative and the joint floor exceeds \(2305/1000000\). The product-basis diagonal cap bounds the trace by 25, so PSD and closedness give compactness. The top-five objective attains its maximum and exclusion at the trial gives a strict upper bound. The exact maximum and an optimal crossing choice remain open here.

Run the following from this experiment directory. The standard-library replay uses exact fractions and directs square roots outward on the \(10^{-10}\) grid.

    python3 -IBS verify_parametric_crossing.py
    python3 -IBS verify_parametric_crossing.py --trial 71691/5000 --crossing 543/2000 --margin 1/20000
    python3 -IBS verify_parametric_crossing.py --trial 1433857/100000 --crossing 69/250 --margin 1/50000

[Verifier](verify_parametric_crossing.py) · [Strongest output](parametric-crossing.replay.json) · [Larger margin output](parametric-crossing-margin.replay.json) · [Original crossing output](parametric-crossing-fixed-level.replay.json)
