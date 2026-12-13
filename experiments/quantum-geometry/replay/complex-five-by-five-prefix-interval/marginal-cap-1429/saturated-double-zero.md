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

The result covers \(x_1=x_2=1,\ x_4=x_5=0\) in the closed central band. Compactness gives a uniform neighborhood within the trial guards with unspecified width. A sequence of capped pencils and unit base directions with head squares tending to one and null squares tending to zero would have a convergent subsequence since the cap bounds all entries. The limit would retain the mass, least-spread and central trace guards and have the excluded spectrum. The estimate is confined to this face and its compactness neighborhood. In particular, it supplies no width reaching a positive-tail box.

The [central tail cover](closed-tail-union.md) gives the numerical guards. The [pooled projection](pooled-trace.md) supplies the Haar moment identity. The mixed second-exterior coefficient in (3) uses the full cap to bound the transverse null block.

The [exact replay](saturated-double-zero.py) checks the minor weights, four-phase cancellation, and rational margins. Run with Python and assertions enabled.

    python3 -IBS saturated-double-zero.py
