# Curvature midpoint retuning under scalar-cut positivity

Start with the signed massive base at thresholds \(4m^2=(1,2,3)\), weights \((1,-2,1)\), and coupling \(\xi_*=23/100\). Add any finite collection of positive translated paired stencils. The \(i\)-th stencil has thresholds \(x_i-\delta_i,x_i,x_i+\delta_i\), with strength \(D_i>0\) and \(x_i>\delta_i>0\). Allow each stencil's common pair midpoint \(\xi_{{\rm mid},i}\) to vary. Keep the first exact-radiation out-vacuum cancellation, and assume that the combined flat scalar cut is nonnegative for all \(s>0\). [Translated stencils and the exact-radiation moments](../radiation-out-vacuum/README.md#translated-stencils-cancel-six-orders) · [Curved vacuum coefficient](../anomaly-massive-background/README.md#the-translated-family-and-the-first-friedmann-coefficient)

Suppose the threshold intervals all lie in a fixed compact interval \([l,b]\) with \(l>0\). If their union has sufficiently small total length, the first curvature-induced vacuum coefficient on anomaly radiation is strictly positive for every choice of midpoints. The proof allows different widths, overlapping supports, and unbounded midpoints along a sequence. The six-order construction with separated centers and common small width is one special case. Widths with large total support and different classes of subtractions are outside this result.

## Cut and moment identities

Use \(u=2(1-6\xi)\), \(v_i=u_{{\rm mid},i}+1=3-12\xi_{{\rm mid},i}\). At each threshold in a stencil write \(L=D_i(1,-2,1)\) for the corresponding signed change parameter and take weights \(+1,-1\) at \(u_+=u_{{\rm mid},i}-L/4\), \(u_-=u_{{\rm mid},i}+L/4\). The pair then contributes \(\Delta u=-L/2\), \(\Delta(u^2)=2u_{{\rm mid},i}\Delta u\), and \(\Delta\xi=L/24\). The stencil sums of \(L\) and \(xL\) vanish, so the four mixed heat moments are preserved. Equal masses and opposite weights preserve the tensor cut. Every pure-radiation vacuum coefficient affine in \(\xi\) depends on the same \(\Delta\xi\) as for the midpoint \(\xi=1/4\). In particular, all six cancellations in the translated construction hold after the changes of midpoint.

For \(y_x=(1-x/s)_+\), the contribution to the scalar numerator \(U(s)\) is
\[
 D_i s^2\,\Delta_i^2\left[y_x^{3/2}-v_i y_x^{1/2}\right] ,
\]
where \(\Delta_i^2\) means the second difference with coefficients \(1,-2,1\) at the three thresholds. Let \(M_i\) be the contribution to \(\sum c\,\xi/m^2\) from the \(i\)-th stencil. It equals \(D_i\Delta_i^2(1/x)/6>0\). The first exact-radiation cancellation fixes
\[
 M=\sum_i M_i=\left(\frac{211}{882}-\frac{23}{100}\right)\frac43
   =\frac{407}{33075}.
\]
Set \(S=\sum_i v_i M_i\). From \(C_{\rm curv}(\xi)=231\xi^2-7457\xi/80+1527/160\), the curvature coefficient in units of \(\hbar\beta q^8/\pi^2\) becomes
\[
 D_0-\frac{77}{2}S,\qquad D_0=\frac{2339359}{3307500}.
 \tag{1}
\]
Indeed the pair difference of \(C_{\rm curv}\) is \((462\xi_{{\rm mid},i}-7457/80)\Delta\xi\). The net mass power and the exact-radiation \(q^8\) term are those of the fixed matter list. For the sixfold-canceled example, (1) gives the entire \(a^{-16}\) coefficient.

The following integral controls the positive cut:
\[
 \int_0^\infty U(s)s^{-4}\,ds=\frac{578}{13125}+\frac{12}{5}M-4S .
 \tag{2}
\]
At a threshold \(x\), \(\int_x^\infty s^{-2}(1-x/s)^r\,ds=1/((r+1)x)\), giving the two stencil terms. For the base use \(x+u s=s(6/25-y_x)\) above each threshold. The integrated coefficient is \(\sum_{\rm base}(c/x)[2/7-(24/25)/5+(6/25)^2(2/3)]\), which evaluates to \(578/13125\). Thus an attempt to make (1) nonpositive requires \(S\ge 212669/11576250\). By (2), positivity then gives \(\int U(s)s^{-4}\,ds\le 4/46305\).

## Abel estimate for small total threshold support

Write \(\mu(x)=\sum_i D_i(\delta_i-|x-x_i|)_+\) and \(\nu(x)=\sum_i v_iD_i(\delta_i-|x-x_i|)_+\). Let \(E\) be the union of the tent supports. The exact tent identity gives
\[
 \int x^{-3}\mu(x)\,dx=3M,\qquad
 S=\frac13\int x^{-3}\nu(x)\,dx .
\]
For \((Af)(s)=\int_0^s(s-x)^{-1/2}f(x)\,dx\), the scalar numerator obeys
\[
 \frac{U(s)}{s^{3/2}}=\frac{U_*(s)}{s^{3/2}}+
            \frac{3}{4s}(A\mu)(s)-\frac12(A\nu)'(s),
 \tag{3}
\]
where \(U_*\) is the base numerator. For the \(3/2\) power, differentiate twice with respect to threshold and integrate against the tent. For the \(1/2\) power, the second threshold derivative is \(\tfrac12\partial_s(s-x)_+^{-1/2}\) in distributions. This gives (3), with locally integrable terms. Equivalently \((A\nu)'=A\nu'\), since \(\nu\) is compactly supported and piecewise linear.

Under the assumption \(S\ge212669/11576250\), set \(T=(A\nu)'\). Equation (3) and the preceding integral bound show that \(\lVert T\rVert_{L^1([0,b])}\) has an upper bound depending only on \(l,b\) and the fixed base. In detail \(T=0\) below \(l\). On \([l,b]\), the \(U\) term has integral \(\int_l^b U(s)s^{-3/2}\,ds\le b^{5/2}(4/46305)\). The fixed base term is locally integrable there. Also \(\int_l^b (A\mu)(s)/s\,ds\le 2\sqrt b\,\|\mu\|_1/l\) by positivity, and \(\|\mu\|_1\le 3b^3 M\). None of these bounds uses the midpoints or the number of tents.

The elementary identity \(A^2 f(s)=\pi\int_0^s f(x)\,dx\) follows by Fubini and the beta integral \(B(1/2,1/2)=\pi\). Applying it to \(\nu'\) gives \(A T=\pi\nu\). Hence
\[
 |S|\le\frac{1}{3l^3}\int_E|\nu|
 \le \frac{2|E|^{1/2}}{3\pi l^3}\,\|T\|_{L^1([0,b])}.
 \tag{4}
\]
The last bound follows by reversing the integral and using \(\int_{s\in E,\ s>x}(s-x)^{-1/2}ds\le2\sqrt{|E|}\). For sufficiently small \(|E|\) this contradicts the positive lower bound on \(S\). Consequently the nonnegative combined scalar cut excludes cancellation of (1), even if signed midpoint shifts become unbounded as the widths shrink.

A local check gives a sharper bound for the three separated nodes in the original construction. At \(s=x_i\) the stencil's square-root second difference is \(+(\delta/s)^{1/2}\). At \(s=x_i+\delta\) it is \((\sqrt2-2)(\delta/s)^{1/2}\). The \(3/2\) terms are \(O(\delta^{3/2})\) there, while \(D_i\delta^2\) stays bounded above and below. All other contributions at either sample are bounded by a constant times \(1+\sum_{j\ne i}|v_j|\), from the fixed gap between centers. The two inequalities from \(U\ge0\) give \(|v_i|\le C\delta+C\delta^{3/2}(1+\sum_{j\ne i}|v_j|)\). For sufficiently small \(\delta\), taking the maximum and absorbing the last term gives \(\max_i|v_i|=O(\delta)\). This also shows explicitly how the cut constrains the midpoint shifts on that branch.

## Finite construction with additional stencils

The support requirement in (4) is essential. There is a finite collection of positive translated stencils that cancels the same six pure-radiation orders and makes the curvature coefficient (1) zero, with a nonnegative combined scalar cut. The number and support of the added stencils can be chosen independently of the original three-node construction.

Start with the original positive three-stencil solution at a fixed sufficiently small nonzero width and midpoint \(1/4\). Its six pure-radiation moments have a nonsingular Jacobian in the strengths and centers. Write \(U_{\rm ref}\) for its scalar cut including the base, and \(f(s)=U_{\rm ref}(s)/s^{3/2}\). The positive stencil at the first threshold \(s_*\) makes \(f(s)>0\) for every \(s>s_*\). The ideal continuous correction \(\nu_*=(2/\pi)Af\) obeys \((A\nu_*)'=2f\) and
\[
 \frac13\int_0^\infty x^{-3}\nu_*(x)\,dx
    =\frac14\int_0^\infty s^{-4}U_{\rm ref}(s)\,ds
    =\frac{212669}{11576250}+\frac1{46305}.
 \tag{5}
\]
For the first identity use Tonelli and
\(\int_s^\infty x^{-3}(x-s)^{-1/2}\,dx=s^{-5/2}B(1/2,5/2)\).
Thus there is positive room to approximate the ideal correction while retaining the required weighted moment.

Choose a smooth nonnegative function \(g\le f\) of compact support above \(s_*\). The weighted integral in (5) can be approximated arbitrarily well by such \(g\). First restrict to a compact interval above \(s_*\), where \(f\) is continuous with positive minimum. Smoothly approximate it from below there and use a cutoff with support in that interval. Let \(\nu_1=(2/\pi)Ag\), so \((A\nu_1)'=2g\). Next multiply \(\nu_1\) by a smooth nonincreasing cutoff \(\chi\) that equals one up to a sufficiently large argument and zero eventually. If \(v\) is smooth and vanishes near zero, then
\[
 (Av)'(s)=\frac{v(s)}{\sqrt{s}}+
    \frac12\int_0^s\frac{v(s)-v(x)}{(s-x)^{3/2}}\,dx .
\]
This follows by integrating \(Av'\) by parts after subtracting \(v(s)\) at the upper endpoint. The difference \((A(\chi v))'-\chi(Av)'\) is the same integral with numerator \((\chi(s)-\chi(x))v(x)\). It is nonpositive for nonnegative \(v\). Hence \(\nu_0=\chi\nu_1\) is smooth, nonnegative and compactly supported, and \((A\nu_0)'\le 2f\). Using \(g\) with sufficient weighted integral and then placing the far cutoff sufficiently late ensures \(\frac13\int x^{-3}\nu_0>S_*^{\rm req}\), where \(S_*^{\rm req}=212669/11576250\). This follows by dominated or monotone convergence for the nonnegative functions in the weighted integral.

Choose a compact interval \([b_0,B_0]\) above \(s_*\) whose interior contains the support of \(\nu_0\). Interpolate it by nonnegative tents on a uniform grid, taking zero nodal values at the two endpoints. Their linear sum \(v_{\rm grid}\) converges in \(W^{1,\infty}\) under grid refinement, since \(\nu_0'\) is uniformly continuous. The Abel derivative error on \([0,B_0]\) is bounded by \(2\sqrt{B_0}\|v_{\rm grid}'-\nu_0'\|_\infty\). The weighted moment converges too. Rescale this interpolant by \(S_*^{\rm req}/(\frac13\int x^{-3}v_{\rm grid})<1\), obtaining \(\nu_{\rm grid}\) with exactly the required moment. The rescaling factors converge to a number strictly smaller than one. Since \(f\) has positive minimum on \([b_0,B_0]\), all sufficiently fine grids give strict positive slack in \(f-(A\nu_{\rm grid})'/2\) across that interval. Below \(b_0\) the grid term is zero. For \(s>B_0\), its Abel derivative is nonpositive because \(\nu_{\rm grid}\ge0\) and the support is to the left of \(s\).

To realize the grid with actual matter, give each nonzero grid tent a small positive strength \(D_i=\epsilon d_i\), with any fixed \(d_i>0\), and assign \(v_iD_i\) equal to the coefficient of that tent in \(\nu_{\rm grid}\). All these midpoint values are finite at any fixed \(\epsilon>0\). The grid contributes \(O(\epsilon)\) to the six pure-radiation moments via its \(\mu\) tents. Use the nonsingular six-moment Jacobian at the original triple to retune its three strengths and three centers, at its fixed width, for small \(\epsilon>0\). These stencils have \(v_i=0\), so they contribute zero to \(\nu\). The retuned strengths remain positive. On \([b_0,B_0]\), their scalar contributions vary continuously and uniformly with the parameters, and the new \(\mu\) terms contribute nonnegatively. This preserves the strict positive slack there. For \(s\le b_0\) and \(s>B_0\) all base and retuned \(\mu\) terms are nonnegative and the grid derivative has the sign established above. The total cut is therefore nonnegative everywhere. The restored moments fix \(M\), and the grid fixes \(S=S_*^{\rm req}\), so (1) vanishes exactly. The tensor cut and all four mixed heat moments obey the same identities as before. The next vacuum order on the anomaly branch and the finite-backreaction background remain open.

## Replay

Run the companion with Python 3. It checks the exact far-cut integral and target, and compares the scalar cut and its Abel representation at points on both sides of individual thresholds with overlapping tents. The proof uses support bounds for the entire allowed family.
