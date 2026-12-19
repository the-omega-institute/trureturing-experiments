# A transverse norm contradiction on the saturated double-zero face

Let \(P:\mathbb C^5\to M_5(\mathbb C)\) be complex linear with \(\|P(v)\|_{\rm op}\le\|v\|_2\) for every complex \(v\). Let \(\tau\ge1429/100\) be its squared tensor Frobenius norm and \(H_C,H_L,H_R\) its actual one-slot marginals. Put \(m=\tau/5\), \(h_s=\|H_s-mI\|_F^2\), \(y^2=4h_C/5\) with \(y\ge0\), and \(\Delta=h_L+h_R-2h_C\). Assume the coefficient slot is least-spread, so \(\Delta\ge0\). Fix a unit \(w\) in matching singular frames with
\[
D=P(w)=\operatorname{diag}(1,1,\sqrt{x},0,0),\qquad
2+x=1429/500-y+z,\quad
147/500\le y\le153/500,\quad 11/200\le z\le13/200 .
\]
Write \(H=\{1,2\}\), \(J=\{1,2,3\}\), \(Z=\{4,5\}\). For any orthonormal basis \(v_\alpha\) of \(w^\perp\), set \(b_{ij}=\sum_{\alpha=1}^4|P(v_\alpha)_{ij}|^2\) and \(M=\sum_{i,j\in Z}b_{ij}\). This is the squared Frobenius norm of the transverse tensor restricted to the two physical null planes. The bounds below give \(M>403/500\) and \(M<1/4\).

## Lower bound

Use coefficient vectors \(c_{ij}=(D_{ij},P(v_1)_{ij},\dots,P(v_4)_{ij})\), so \(P(a)_{ij}=c_{ij}^{\mathsf T}a\). Optimizing the full cap over the complex coefficient input gives \(\|\sum_{ij}\bar l_i r_j c_{ij}\|\le\|l\|\|r\|\) for all complex physical vectors \(l,r\). In particular \(\|c_{ii}\|\le1\) and \(c_{ii}=e_w=(1,0,0,0,0)\) for \(i\in H\).

For \(i\in H\) and \(j\in J\setminus\{i\}\), take \(\sqrt{1-t}e_i+\zeta\sqrt t\,e_j\) in both matching physical frames and average the squared norm bound over \(\zeta=1,-1,\mathrm i,-\mathrm i\). With \(d_j=D_{jj}\), this gives
\[
(1-t)^2+2t(1-t)d_j+t^2\|c_{jj}\|^2+t(1-t)(b_{ij}+b_{ji})\le1 .
\]
Subtract the constant term, divide by \(t>0\), and take \(t\downarrow0\). This yields \(b_{ij}+b_{ji}\le2(1-d_j)\). Thus every transverse entry in \(H\times H\) vanishes. With \(b_{33}\le1-x\), the transverse mass on \(J\times J\) is bounded by \(1-x+4(1-\sqrt{x})\).

Each cross block \(J\times Z\) or \(Z\times J\) is a complex bilinear contraction of sizes \(2,3,4\) by the vector cap, using the conjugate of the left input coordinates and the projection to the four transverse coordinates. Write the two slices on the size-two slot as \(A_0,A_1:\mathbb C^3\to\mathbb C^4\), with \(D_j'=I-A_j^*A_j\) and \(d_j'=\operatorname{tr}D_j'\). The Gram of \(A_0u,A_1u\) is at most \(I_2\) for every unit \(u\). Integrating the determinant of the complementary Gram with the complex three-dimensional Haar second moment gives
\[
\|A_0^*A_1\|_F^2+|\operatorname{tr}A_0^*A_1|^2
\le d_0'd_1'+\operatorname{tr}(D_0'D_1')\le2d_0'd_1'.
\]
The last inequality uses \(0\le D_1'\le d_1'I\). Also \(\operatorname{tr}[(I-A_0A_0^*)(I-A_1A_1^*)]\ge0\) gives \(\|A_0^*A_1\|_F^2\ge N-4\) for the block mass \(N\), and \(d_0'+d_1'=6-N\ge0\). By AM–GM, \(N-4\le(6-N)^2/2\), so \(N\le7-\sqrt5<24/5\).

The four blocks partition \(\tau-(2+x)\). The bounds on \(J\times J\) and the two cross blocks give
\[
M>\tau-83/5+4\sqrt{x}.
\tag{1}
\]
The central guard yields \(607/1000\le x\le629/1000\). In particular \(\sqrt{x}\ge779/1000\), and thus \(M>403/500\).

## Upper bound

For a transverse unit vector \(v\), write \(A=P(v)\). Its \(H\times H\) block vanishes. The full cap gives, for \(i\in H\),
\[
\sum_{j\notin H}\frac{|A_{ij}|^2+|A_{ji}|^2}{1-d_j^2}\le1 .
\tag{2}
\]
To see this, test \((D+s\zeta A)(e_i+s u)\) for \(u\) supported off \(H\), and compare its squared norm to \((1+s^2)(1+s^2\|u\|^2)\). The linear term vanishes. Divide the difference by \(s^2\) and let \(s\downarrow0\). The inequality becomes
\[
\|A e_i\|^2+\sum_{j\notin H}\left(2\Re\bigl(\bar u_j(d_j\zeta A_{ji}+\bar\zeta\overline{A_{ij}})\bigr)-(1-d_j^2)|u_j|^2\right)\le1 .
\]
Use \(u_j=(d_j\zeta A_{ji}+\bar\zeta\overline{A_{ij}})/(1-d_j^2)\) before averaging the four phases. This removes the mixed term and gives (2).

Let \(F=2e_2-4T+6\) on the coefficient unit sphere, where \(T=\|P\|_F^2\) and \(e_2=\|\Lambda^2P\|_F^2\) at the given direction. Its values at singular-square cube vertices of weights zero through five are \(6,2,0,0,2,6\), so \(F\ge0\) by multiaffine interpolation. Also \(F(w)=0\). The four-phase average on \(\sqrt{t}\,w+\zeta\sqrt{1-t}\,v\) is
\[
t^2 F(w)+(1-t)^2 F(v)+t(1-t)K(v),\quad
K(v)=2\|[s]\Lambda^2(D+sA)\|_F^2-4(2+x+\|A\|_F^2)+12.
\]
The phase average separates the minor coefficients of degrees zero, one and two. Let \(a(v)\) sum squared entries joining \(H\) to index 3 in either orientation, \(b(v)\) sum those joining \(H\) to \(Z\) in either orientation, and \(e(v)=\|A_{ZZ}\|_F^2\). Then
\[
K(v)=2(1-x)\left(2-b(v)-\frac{a(v)}{1-x}\right)+2x e(v).
\tag{3}
\]
Indeed, in the squared first-minor coefficient norm, each off-diagonal entry \(A_{ij}\) has weight \(\sum_{\ell\notin\{i,j\}}d_\ell^2\) and \(A_{ii}\) has weight \(\sum_{\ell\ne i}d_\ell^2\). The inner products between different principal diagonal contributions vanish because \(A_{11}=A_{22}=0\) and \(d_4=d_5=0\). The respective weights for head-to-3, head-to-null, \(33\) and 3-to-null, and null-to-null are \(1,1+x,2,2+x\). Substitution gives (3). Summing (2) over \(i\in H\) makes the parenthesis nonnegative.

Under complex Haar measure, \(t=|\langle w,u\rangle|^2\) has \(\mathbb E t=1/5\) and \(\mathbb E t^2=1/15\). The perpendicular direction is Haar in dimension four and independent of \(t\), with \(\mathbb E_v e(v)=M/4\). The four-phase average equals the uniform phase average because the nonconstant frequencies have absolute value at most two. Thus
\[
\mathbb E F\ge (1/5-1/15)\frac{2xM}{4}=\frac{xM}{15}.
\tag{4}
\]

The five-dimensional Haar moment \((I+\mathrm{Swap})/30\) gives \(\mathbb E T^2=(\tau^2+\operatorname{tr}H_C^2)/30\) and \(\mathbb E\sum_i x_i(u)^2=(\operatorname{tr}H_L^2+\operatorname{tr}H_R^2)/30\). Since \(x_i(u)\in[0,1]\), the latter expression is at most \(m\) and at least \(m^2/3\), so \(m\le3\). Therefore
\[
\mathbb E F=\frac23(3-m)^2-\frac{y^2}{24}-\frac{\Delta}{30}
\le \frac{(71/125)^2-(147/500)^2}{24}.
\]
With (4) and \(x\ge607/1000\), this gives \(M\le(5/8)((71/125)^2-(147/500)^2)/(607/1000)<1/4\). The gap between the two stated rational bounds is \(139/250\).

## Scope and evidence

The same global operator cap supplies the complex product tests and the coefficient phase perturbations. In any matching frame these tests allow complex left and right vectors, including phase-dependent optimizers. Independent left and right null rotations, simultaneous head rotations and transverse basis changes preserve \(M\). The exclusion includes the projected point of the [closed-tail scalar comparison](closed-tail-union.md) \((y,z,x)=(3/10,3/50,309/500)\) for arbitrary transverse masses and row deficits.

The saturated case covers \(x_1=x_2=1\), \(x_4=x_5=0\) throughout the closed central band. The finite-radius estimates below give an explicit neighborhood.

The [central tail cover](closed-tail-union.md) gives the numerical guards. The [pooled projection](pooled-trace.md) supplies the Haar moment identity. The mixed second-exterior coefficient in (3) uses the full cap to bound the transverse null block.

## An explicit closed neighborhood

Keep the complex cap and all central latitude and trace guards in the saturated face argument. Suppose \(x_1,x_2\ge1-\varepsilon\) and \(x_4,x_5\le\varepsilon\), with \(\varepsilon=10^{-12}\). Write \(x=x_3\) and \(\delta=\sqrt{\varepsilon}\). Then \(x\in[607/1000-2\varepsilon,629/1000+2\varepsilon]\), a deliberately enlarged interval. Use the same \(J=\{1,2,3\}\), \(H=\{1,2\}\), and \(Z=\{4,5\}\), and let \(M\) be the transverse mass on \(Z\times Z\).

For the head block, \(b_{ii}\le\varepsilon\) for \(i=1,2\). Averaging the full cap for the product vector with equal spatial weights at indices \(1,2\) gives
\[
 4\ge \|c_{11}\|^2+\|c_{22}\|^2+
        2\Re\langle c_{11},c_{22}\rangle+b_{12}+b_{21}.
\]
The first two terms are at least \(2-2\varepsilon\), and
\(\Re\langle c_{11},c_{22}\rangle\ge1-2\varepsilon\) by Cauchy–Schwarz on the transverse parts. Thus the full transverse head block has mass at most \(8\varepsilon\). The head-to-third rectangle bound gives for each head
\[
 b_{i3}+b_{3i}\le 2(1-d_i\sqrt x+\sqrt{(1-x_i)(1-x)})
 \le 2(1-\sqrt x+\delta+\varepsilon).
\]
As before both cross blocks have mass less than \(24/5\), since that bound uses only the \((2,3,4)\) transverse contraction. Therefore
\[
 M>\tau-83/5+4\sqrt x-4\delta-14\varepsilon>4/5.
\]
The last bound uses \(\sqrt{x}\ge779/1000\).

For each transverse unit \(v\), set \(A=P(v)\) and let \(A_0\) be the same matrix with its head block zero. Set \(D_0=\operatorname{diag}(1,1,\sqrt x,0,0)\). At the fixed radius \(k=1+10^{-5}\), write \(h=k^2-1\). The one-head directional even cap gives
\[
 \sum_{j=3}^5\frac{k(k+d_i)}{2(k^2-x_j)}
  (|A_{ij}|^2+|A_{ji}|^2)\le1+\frac{\varepsilon}{h},\qquad i=1,2.
\]
For this directional bound, the cap gives positivity of the two Hermitian dilations of \(D\pm\sqrt h\,\zeta A\). Write them as \(K\pm\sqrt h\,Q_\zeta\), where \(K\) has diagonal blocks \(kI\) and off-diagonal blocks \(-D\), and \(Q_\zeta\) has off-diagonal blocks \(\zeta A\) and its adjoint. Since \(K\) is positive definite, these inequalities give \(K-hQ_\zeta K^{-1}Q_\zeta\succeq0\) by squaring the contraction after conjugation by \(K^{-1/2}\). Evaluate it on \((e_i,e_i)/\sqrt2\) and average the four phases. The off-diagonal blocks of \(K^{-1}\) cancel, and its diagonal blocks have entries \(k/(k^2-x_j)\). Multiplying by \((k+d_i)/h\) gives the stated bound after dropping the nonnegative head terms.

If \(x'_3=x\) and \(x'_4=x'_5=0\), then these weights are at least
\[
 \frac{1-\varepsilon/2}{1+h/(1-x_{\max})}\frac1{1-x'_j},
 \quad x_{\max}=629/1000+2\varepsilon .
\]
Here \(k(k+d_i)/2\ge(1+d_i)/2\ge1-\varepsilon/2\), \(x_j\ge x'_j\), and \(1-x'_j\ge1-x_{\max}\). Summing the two head inequalities gives
\[
 b(v)+\frac{a(v)}{1-x}<2.001,
\]
in the saturated-face notation. The mixed coefficient \(K_0\) for \(D_0,A_0\) then satisfies \(K_0\ge2x e(v)-1/500\), where \(e(v)=\|A_{ZZ}\|_F^2\).

The mixed coefficient for the actual \(D,A\) differs by at most \(880\delta+64\varepsilon\). Indeed the first exterior-square coefficient \(B(D,A)\) is the compression of \(D\otimes A+A\otimes D\) to the antisymmetric subspace. Both it and \(B(D_0,A_0)\) have Frobenius norm at most ten. Since \(\|D-D_0\|_F\le2\delta\), \(\|A-A_0\|_F\le\sqrt8\,\delta\) and all four matrices have Frobenius norm at most \(\sqrt5\), the difference between the mixed first coefficients has Frobenius norm at most \(22\delta\). Multiplying the squared-norm error by two yields \(880\delta\). The total squared norms of the matrices change by at most \(12\varepsilon\), so \(64\varepsilon\) bounds the other contribution to \(K\).

Hence the actual mixed coefficient gives \(K(v)>2x e(v)-1/250\). The endpoint terms of the phase-averaged score are nonnegative at both \(w\) and \(v\), so
\[
 \mathbb E F > \frac{xM}{15}-\frac{2}{3750}.
\]
Combining with the central Haar ceiling yields \(M<27/100\), incompatible with its lower bound. The intervals are closed in the four singular squares.

## A neighborhood based only on coefficient spread
For a complex-linear pencil \(P:\mathbb C^5\to M_5(\mathbb C)\) with \(\|P(v)\|_{\mathrm{op}}\le\|v\|_2\), let \(\tau\) be its squared tensor Frobenius norm and \(H_C\) the coefficient Gram. Put \(m=\tau/5\), \(h_C=\|H_C-mI\|_F^2\), and \(y^2=4h_C/5\) with \(y\ge0\). Suppose \(\tau\ge1429/100\) and \(y\le21/50\). If \(x_i\) are the ordered squared singular values of any unit slice, then at least one of \(x_2<1-10^{-12}\) and \(x_4>10^{-12}\) holds. The result applies to every selected coefficient slot with the stated spread.

Use the same notation and matching frames. Suppose \(x_1,x_2\ge1-\varepsilon\), \(x_4,x_5\le\varepsilon\) with \(\varepsilon=10^{-12}\). Write \(x=x_3\), \(\delta=\sqrt{\varepsilon}\) and \(p_{ii}=(P(v_\alpha)_{ii})_\alpha\), so \(b_{ii}=\|p_{ii}\|^2\). The actual slice trace is \(T=\sum_i x_i\). In the coefficient basis beginning at the chosen unit vector, the four other centered Gram diagonal entries sum to \(m-T\). The first Gram column off the diagonal has squared norm \(\|\sum_i d_i p_{ii}\|^2\), with \(d_i=\sqrt{x_i}\). Counting both off-diagonal orientations gives
\[
 h_C\ge \tfrac54(T-m)^2+2\big\|\textstyle\sum_i d_i p_{ii}\big\|^2.
\]
Thus \(x\ge m-y-2-2\varepsilon\ge437999/10^6=:x_*\). The individual entry caps give \(b_{ii}\le1-x_i\), so \(d_i\|p_{ii}\|\le\delta\) at each of the four indices besides 3. Consequently
\[
 \sqrt{x b_{33}}\le\sqrt{h_C/2}+4\delta
 \le \sqrt{5/8}\,(21/50)+4\delta,
 \qquad b_{33}<63/250.
\]

The transverse head block has mass at most \(8\varepsilon\). The rectangle estimate for each head and index 3 is \(b_{i3}+b_{3i}\le2(1-\sqrt{x}+\delta+\varepsilon)\). Each cross block has mass at most \(7-\sqrt5\). Subtracting these three block ceilings and \(b_{33}\) from \(\tau-T\) gives
\[
 M>\tau-20+2\sqrt5+4\sqrt{x}-x-63/250-4\delta-14\varepsilon .
\]
The function \(4\sqrt{x}-x\) increases on \([0,1]\). With \(\sqrt{x_*}>3309/5000\) and \(\sqrt5>559/250\), this yields \(M>719/1000\).

Set \(k=1+\delta\), \(h=k^2-1\), and \(L=2(1+\varepsilon/h)/(1-\varepsilon/2)\). The finite even dilation bound from the neighborhood proof applies at this \(k\) for each head and every transverse unit slice. Using \(k(k+d_i)/2\ge1-\varepsilon/2\) and \(x_4,x_5\ge0\) gives
\[
 \frac{a(v)}{1-x+h}+\frac{b(v)}{1+h}\le L,\qquad
 a(v)+(1-x)b(v)\le(1-x+h)L.
\]
The second inequality follows because \((1-x+h)/(1+h)\ge1-x\). Both inequalities hold when \(x=1\). For the comparison face \(D_0=\operatorname{diag}(1,1,\sqrt{x},0,0)\) and \(A_0\) with its head block zero, the mixed coefficient polynomial is
\[
 K_0(v)=4(1-x)-2a(v)-2(1-x)b(v)+2x e(v).
\]
The preceding inequalities give \(K_0(v)\ge 2x e(v)-2(L-2)-2hL\). In the actual mixed coefficient the matrix perturbation costs at most \(880\delta+64\varepsilon\), as in the neighborhood proof. The exact sum of the two errors is below \(1/1000\).

The constant and transverse endpoint scores are nonnegative. Averaging the mixed coefficient as in the same proof gives \(\mathbb EF>xM/15-(2/15)(1/1000)\). With no ordering assumption on the marginal spreads, \(-\Delta\le2h_C\) from \(h_L,h_R\ge0\). The Haar identity therefore yields
\[
 \mathbb EF\le \tfrac23(3-m)^2+y^2/24
 \le31189/1500000.
\]
Here the full cap gives \(m\le3\) and the mass threshold gives \(m\ge1429/500\). Consequently \(M<717/1000\), contradicting the lower bound throughout the stated closed neighborhood.

The [exact replay](saturated-double-zero.py) checks the minor weights, four-phase cancellation, and rational margins. Run with Python and assertions enabled.

    python3 -IBS saturated-double-zero.py

The [least-spread continuation](least-spread-double-zero.md) excludes a closed width \(1/19600\) at every slice trace when the coefficient spread is at most the mean physical spread.
