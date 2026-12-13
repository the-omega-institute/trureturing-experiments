# Trace gap and forced crossing at trial 14.29

Let \(G\) be Hermitian positive semidefinite on \(\mathbb C^5\otimes\mathbb C^5\), with expectation at most one on every complex unit product. Suppose its five largest eigenvalues, counted with multiplicity, sum to \(\tau\ge1429/100\). Take one cap-preserving top-five PSD truncation, factor it as a complex trilinear tensor with dimensions padded to five, and choose a marginal slot \(i\) of minimum \(h_s=\|H_s-mI\|_F^2\) before choosing directions. Here the three marginals have common trace \(\tau\), \(m=\tau/5\), \(m_0=1429/500\), \(a=3-m\), \(A=71/500\), \(y^2=4h_i/5\), and \(\Delta=h_j+h_k-2h_i\ge0\). The pencil \(P(w)\) in slot \(i\) is complex linear and \(\|P(w)\|_{\rm op}\le\|w\|\). For unit \(w\), write \(1\ge x_1\ge\cdots\ge x_5=f\ge0\) for its squared singular values and \(T=\sum_s x_s=w^*H_iw\). Order the marginal eigenvalues increasingly as \(\lambda_1,\dots,\lambda_5\).

**Theorem.** For \(149/500\le y\le71/125\), let \(L=1429/500-(1531/2500)y\) and \(u=(L-2)/2-49/10000\). Then \(\lambda_1<L<\lambda_2\). Every direction with \(T\ge L\) has \(x_3>u>x_4\), and some direction has a squared singular value equal to \(u\). Every occurrence is in the open ellipsoid \(T<L\) in the lowest-eigenline chart. The conclusion covers every fifth square on the stated spread interval. For the particular spread \(3/10\), the bottom eigenvalue is strictly below \(66857/25000\).

## Haar bound at a fixed trace

Let \(e_\ell\) denote the elementary symmetric polynomial of degree \(\ell\) in the five squared singular values and put \(F=2e_2-4T+6\). Its six cube-vertex values by weight are \(6,2,0,0,2,6\), so \(F\ge0\) by multiaffine interpolation. The Haar fourth moment on the complex five-dimensional coefficient space is \((I+\mathrm{Swap})/30\) for \((ww^*)^{\otimes2}\). Contracting gives \(\mathbb E T^2=(\tau^2+\operatorname{tr}H_i^2)/30\) and \(\mathbb E\sum_s x_s^2=(\operatorname{tr}H_j^2+\operatorname{tr}H_k^2)/30\). In particular \(\mathbb E\sum_s x_s(1-x_s)=a-a^2/3-y^2/12-\Delta/30\ge0\), hence \(0\le a\le A\). The other contraction gives
\[
25\mathbb E F=\frac{50}{3}a^2-\frac{25}{24}y^2-\frac56\Delta
\le B(y)-\frac56\Delta,\qquad B(y)=\frac{25}{24}((4A)^2-y^2).
\]
Its nonnegativity yields \(y\le4A\). The coefficient marginal bound \(|T-m|\le y\) follows from Frobenius Cauchy–Schwarz.

At a fixed direction \(w\), mix it with a perpendicular unit Haar vector \(v\), using \(\sqrt t\,w+e^{i\theta}\sqrt{1-t}\,v\), and average over the phase and \(v\). The resulting conditional average \(q_F(t)\) is quadratic. The latitude moments \(1,1/5,1/15\) give \(25\mathbb EF=F(w)+24q_F(1/6)\), so \(F(w)\le B(y)\) at every direction. Put \(y_0=149/500\) and \(b=403/2000\). The six vertex values of \(F\) on \([b,1]^5\) exceed \(B(y_0)\), with minimum excess \(51/10^6\). Therefore \(f<b\) everywhere. The cube inequality \(F\ge 2e_4-4e_5\) follows by vertex interpolation. For positive \(x_s\), use \(e_5/e_4=(\sum_s1/x_s)^{-1}\le b/(1+4b)\). With any zero square use \(e_5=0\). Thus
\[
F\ge\gamma e_4,\qquad \gamma=\frac{1403}{903},\quad
k=\frac{\gamma}{54},\quad \beta=\frac{5\gamma}{216}.
\]
For an orthonormal basis \(v_\alpha\) of \(w^\perp\), set \(\mathcal D=\sum_\alpha\|d(\Lambda^4)_{P(w)}[P(v_\alpha)]\|_F^2\). Phase Parseval for \(\Lambda^4\) gives the first two latitude contributions \(t^4e_4\) and \(t^3(1-t)\mathcal D/4\), where \(1/4\) comes from the perpendicular unit Haar mean. Substituting \(t=1/6\) yields \(F+k e_4+\beta\mathcal D\le B(y)-(5/6)\Delta\).

In matching singular frames, let \(b_{st}=\sum_\alpha |P(v_\alpha)_{st}|^2\) and \(q=x_2x_3x_4\). The fourth-minor derivative with unequal omitted row and column isolates one off-diagonal entry. The entries \((s,5)\) and \((5,s)\), \(s<5\), each have squared weight \(\prod_{\ell\notin\{s,5\}}x_\ell\ge q\). Hence \(\mathcal D\ge q M_\perp\), where \(M_\perp=\sum_{s<5}(b_{s5}+b_{5s})\). The cap at the coordinate pair \((5,5)\) yields \(f+b_{55}\le1\). Subtracting \(2(f+b_{55})\) from the sum of the matching physical marginal diagonals gives \(M_\perp\). Each diagonal differs from \(m\) by at most \(\sqrt{4h_s/5}\). Averaging the square roots and using the tangent bound for the square root gives
\[
M_\perp\ge 2(m-1)-2\sqrt{y^2+2\Delta/5}
\ge 2(m-1-y)-\frac{2\Delta}{5y}.
\]
The loss is absorbed since \(q\le1\) and \(2\beta/(5y_0)<5/6\). Therefore every actual direction satisfies
\[
 S(x)+\beta M(y)x_2x_3x_4\le B(y),\qquad
 S=F+k e_4,\qquad M(y)=2(m_0-1-y)>0. \tag{1}
\]
The pair-product coefficient at fixed pair sum in \(S\) is \(2+k e_2\) of the other three entries. It is positive, so a majorizing vector gives a lower bound for \(S\). The \(k=0\) case gives the same property for \(F\). For \(T\ge3\) we have \(T<4\) from \(m\le3\) and \(|T-m|\le y\). The ordered vector \((1,1,1,T-3,0)\) then majorizes \(x\) and gives \(F\ge2(T-3)\). Thus for the whole spread interval \(T\le T_{\max}=3+B(y_0)/2=99897/32000\).

## A strict gap on every sufficiently high trace level

Use the rational constants
\[
 \eta=1531/2500,\qquad d=49/10000,\qquad r=9879/10000,
 \quad L=m_0-\eta y,\quad V=L-2,\quad u=V/2-d,\quad R=V-u.
\]
All directions with \(T\ge L\) have \(x_3>u>x_4\). At the center \(y=3/10\), \(L=66857/25000\) and \(u=4153/12500\). The following estimates hold for each fixed \(y\) on the entire closed spread interval.

1. Suppose \(x_3\le u\) and \(x_2\le r\). Then \(T\le1+r+3u\) and \((1,r,u,u,T-1-r-2u)\) is an ordered majorizer. Its first four prefixes follow directly from the caps on \(x_1,\dots,x_4\) and its last coordinate lies in \([0,u]\). Its \(F\) increases with \(T\) and already exceeds \(B(y)\) at \(L\).
2. Suppose \(x_4\ge u\) and \(x_2\le r\). The ordered majorizer is \((1,r,T-1-r-u,u,0)\). Its first two prefixes use the caps, its third uses \(x_4+x_5\ge u\), and its fourth sums to \(T\). Ordering uses \(L\ge1+r+2u\) and \(T_{\max}<1+2r+u\). Its \(F\) increases with \(T\) and exceeds \(B(y)\) at \(L\).
3. In the remaining \(x_3\le u\) case, \(x_2>r\) and \(T\le2+3u\). The ordered majorizer is \((1,1,u,u,T-2-2u)\), using the cap on the first two entries and \(x_4\le x_3\le u\) for the next two. Its \(S\) increases with \(T\). Since \(x_3+x_4+x_5\ge V\), we have \(x_3\ge V/3\) and \(x_4\ge(V-x_3)/2\). The minimum of \(s(V-s)/2\) on \([V/3,u]\) is \(V^2/9\). The other endpoint value \(V^2/8-d^2/2\) is at least \(V^2/9\) by \(V>6d\). Apply (1) with \(q\ge rV^2/9\) and the majorizer at \(L\).
4. In the remaining \(x_4\ge u\) case, \(x_2>r\) and \(x_3\ge x_4\ge u\), so \(q\ge ru^2\). The ordered majorizer is \((1,1,T-2-u,u,0)\), using \(x_4+x_5\ge u\) for its third prefix. Ordering uses \(L>2+2u\) and \(T_{\max}<3+u\). Its \(S\) increases with \(T\). Apply (1) with the majorizer at \(L\).

The four comparisons at \(L\) subtract \(B(y)\). The first two use \(F\), and the final two add \(\beta M(y)rV^2/9\) or \(\beta M(y)ru^2\) to \(S\), respectively. They are polynomials of degree at most three in \(y\). At \(y_0\) their positive margins in that order are
\[
\frac{46052420161}{3125000000000},\quad
\frac{493247911}{3125000000000},\quad
\frac{136130036247503431}{1088437500000000000000},\quad
\frac{359210136673152347}{3386250000000000000000}.
\]
The exact replay checks all endpoint orderings and branch guards. It checks positive derivative lower bounds both by differentiating the score and bounding each negative term at \(y_0\), and by the degree-two Bernstein coefficients of each derivative on the full interval. This proves all four strict comparisons for the full interval, hence the strict gap including possible equalities at \(u\).

## Coefficient marginal and projective obstruction

On the stated spread interval, the common trace and spread force \(\lambda_2>L\). Indeed if \(\lambda_2\le L\), then the two lowest eigenvalues have deficits \(d_1=m-\lambda_1\) and \(d_2=m-\lambda_2\) both at least \(\eta y\). The other three centered eigenvalues sum to \(d_1+d_2\). Therefore
\[
 h_i\ge d_1^2+d_2^2+(d_1+d_2)^2/3
 \ge (10/3)\eta^2y^2 > (5/4)y^2=h_i .
\]
The last strict coefficient inequality is rational. The projectivization of the top four coefficient eigendirections is a copy of \(\mathbb{CP}^3\) contained in \(T\ge L\). This eigenvalue count gives the needed subspace for all \(y\) in the new interval independently of the older bound.

Suppose the mark \(u\) were absent on all of \(\mathbb{CP}^4\). The number of squares above \(u\) would be constant by connectedness and equal to three by the high trace gap. The right and left rank-three singular spaces give bundles \(E_R,E_L\). They are continuous by the gap. The pencil evaluated on the tautological line \(\mathcal L\) gives the bundle isomorphism \(E_R\otimes\mathcal L\simeq E_L\). In \(H^*(\mathbb{CP}^4;\mathbb Z)=\mathbb Z[t]/(t^5)\), write the class of either rank-two complement in the trivial rank-five bundle as \(1+bt+ct^2\), using \(t=c_1(\mathcal L)\). Its inverse has fourth coefficient \(b^4-3b^2c+c^2=0\) by the rank-three bound. Thus \((2c-3b^2)^2=5b^4\). Integrality and the irrationality of \(\sqrt5\) force \(b=0\) and then \(c=0\). Both singular bundles have first Chern class zero, in contradiction with the twist shifting it by \(3t\). This forces a crossing \(u\) somewhere, and the trace gap forces every crossing into \(T<L\). In particular \(\lambda_1<L\).

In an orthonormal eigenbasis, any point of \(T\le L\) lies in the affine chart \([1:v_2:\cdots:v_5]\), because all other eigenvalues are strictly above \(L\). Its trace inequality is
\[
 \sum_{j=2}^5(\lambda_j-L)|v_j|^2 \le L-\lambda_1 .
\]
The boundary is the common trace level \(T=L\), an ellipsoid homeomorphic to \(S^7\), and contains the strict gap. The interior contains every \(u\)-crossing. This is a necessary localization for actual trial pencils and places no condition on the fifth square at a crossing.

## A rank-three gap on the top-four subspace

Over \(\mathbb{CP}^3\) the cubic coefficient \(b(2c-b^2)\) of the inverse is \(c_3(E)\). It can be nonzero. The degree-four computation uses cohomology of \(\mathbb{CP}^4\). A rank-three gap on the projective top-four subspace gives no contradiction by that calculation.

An explicit capped linear example is defined on \(\mathbb C^4\times\mathbb C\) with output \(\omega^\perp\subset\Lambda^2\mathbb C^4\). Put \(\omega=(e_1\wedge e_2+e_3\wedge e_4)/\sqrt2\) and let \(\pi\) be orthogonal projection to \(\omega^\perp\). For coefficient \((w,t)\), set \(P(w,t)(v,z)=\pi(w\wedge v)+tz\,v_0\), with \(v_0\) any fixed unit vector in \(\omega^\perp\). Cauchy–Schwarz gives the cap \(\|P(w,t)\|_{\rm op}\le\sqrt{\|w\|^2+|t|^2}\). For unit \(w\) and \(t=0\), the exterior map is an isometry from \(w^\perp\subset\mathbb C^4\) onto \(w\wedge\mathbb C^4\). The squared length of the projection of \(\omega\) onto this image is \(1/2\), by contraction with the four components of \(w\). Consequently the five singular squares are \((1,1,1/2,0,0)\) there. The right singular bundle over \(\mathbb{CP}^3\) is the quotient \(\mathbb C^4/\mathcal L\), whose \(c_3=-t^3\) gives the offending inverse coefficient directly. This pencil has total marginal trace \(4(5/2)+1=11\). It is an actual linear control for the projective inference.

## A scalar spectrum model at the trial

Set \(y=3/10,\ a=A,\ \Delta=0\). Give all three abstract marginals the common spectrum \((1279/500,2933/1000,2933/1000,2933/1000,2933/1000)\). It has the trial trace, the correct spread, and \(\lambda_1<L<2689/1000<\lambda_2\). On coefficient projective directions put \(t=|w_1|^2,\ s=|w_2|^2\), so \(t,s\ge0,\ t+s\le1\). Define
\[
 T=2933/1000-(3/8)t,\quad c=9999/10000,\quad W=T-2c,\quad
 H=4(1-c)(1-W)+2(1-c)^2 ,
\]
\[
 K=\frac{444889}{200000000}s^2-\frac{2695833}{100000000}ts+
       \frac{7789681}{50000000}t^2 .
\]
This is a nonnegative quadratic form with a strictly positive discriminant reserve \(4a_0a_1-b_{\rm cross}^2\), using its positive coefficients \(a_0,a_1\) and negative mixed coefficient \(-b_{\rm cross}\). It vanishes exactly at \(t=s=0\). The bounds \(s\le1-t\) and \(a_0<W(0)^2/2,\ a_1=W(1)^2/2\) give \(K\le W^2/2\) by expanding the square of \(W=(1-t)W(0)+tW(1)\).

The base ordered squares are \(c,c,(W+\sqrt{W^2-2K})/2,(W-\sqrt{W^2-2K})/2,0\). Put \(U=c+W,\ E=cW+K/2,\ p_0=cK/2,\ \rho=(1+9t)/10,\ p=(ca_1/2)t^2\rho\). The model keeps the first and fifth squares \(c,0\) and takes the other three to be the ordered real roots of
\[
 X^3-U X^2+EX-p=0.
\]
The exact replay proves the discriminant is nonnegative on the whole triangle. Substitute \(s=(1-t)v\), factor \(1-t\), and check the nonnegative Bernstein coefficients of bidegree \((5,6)\) on the single unit square. The product \(0\le p\le p_0\) follows from \(K\ge a_1t^2\rho\). For \(t\le1/4\), completing the square gives \(K\ge (a_1-b_{\rm cross}^2/(4a_0))t^2>(3/8)a_1t^2\ge a_1t^2\rho\) when \(t>0\). For \(t\ge1/4\), use \(s\le1-t\) to obtain \(K-a_1t^2\rho\ge t(1-t)((9/10)a_1t-b_{\rm cross})\ge0\). At \(t=0\) the bound holds directly.

Here is why the cubic roots stay capped and ordered with the fixed squares. For fixed \(U,E\), the discriminant is concave in the product. It is nonnegative on the full path from \(p_0\) to \(p\). At the starting end the cubic roots are the base triple. For a possible bottom root \(z\le Z\), with \(Z\) the base fourth square, the other two have sum \(U-z\), product \(E-z(U-z)\), and discriminant \(U^2+2Uz-3z^2-4E\). Decreasing \(z\) in its nonnegative range preserves the ordering of the other two above \(z\), because \(U-3z\ge U-3Z\ge\sqrt{U^2+2UZ-3Z^2-4E}\). The upper root decreases and the lower root increases, by differentiation. The product \(z(E-Uz+z^2)\) is nondecreasing in \(z\) since its derivative is the product of the two differences from the smaller root. The lower endpoint of this parameterization has zero product or two coinciding upper roots. In the latter case it is the lower discriminant root as a function of product. Hence the path from \(p_0\) to \(p\) stays in this parameterization, including ties. It gives \(0\le x_4\le Z\) and no root above \(c\). The squares are continuous. At \(t=0,s=1\) the choice of \(a_0\) makes the second and third squares coincide at \((2933/1000-c)/2\). At \(t=1,s=0\) the spectrum agrees with the base and \(x_3=x_4=2791/10000\). At \(t=s=0\), \(x_1=x_2=c\) and \(x_4=x_5=0\). Along \(s=0\), the endpoint values of \(x_3,x_4\) at \(t=0\) are \(W(0),0\), and at \(t=1\) both equal \(2791/10000\). By continuity every prescribed mark in \([3/25,5/6]\) occurs.

The elementary symmetric polynomials are homogeneous polynomials in the squared coordinate moduli after homogenization by \(N=\|w\|^2\). In fact extend \(W\) to \(W(1)t+W(0)(N-t)\), let \(E=cNW+K/2\), and extend \(p=(ca_1/2)t^2\rho\), where now \(\rho=t+(N-t)/10\). The elementary polynomials of the full spectrum are \(2cN+W\), \(cN(cN+W)+E\), \(cNE+p\), \(cNp\), and zero. They have nonnegative coefficients, since the only negative coefficient to check in \(E\) is the mixed contribution to \(ts\), and \(c(W(0)+W(1))>b_{\rm cross}/2\). Each therefore admits an individual sum-of-squared-moduli representation by holomorphic monomials of its required degree. For the fourth take the rank-one polynomial matrix \(\sqrt\alpha\,w_1^2 w(Dw)^{\mathsf T}\), where \(\alpha=c^2a_1/2\) and \(D^*D=I/10+(9/10)e_1e_1^*\). Its squared Frobenius norm is \(e_4=\alpha t^2 N\rho\). The summed squared perpendicular derivative of this representation is \(\mathcal D=\alpha(2t/5+17t^2/2-9t^3/2)\) on unit vectors. Differentiating the two vector factors gives this expression using \(\sum_\nu |v_{\nu,1}|^2=1-t\) on an orthonormal perpendicular basis. The derivative of the first vector factor orthogonal to \(w\) alone gives \(4\alpha t^2\rho=4c\,q\), since \(q=x_2x_3x_4=p\). Thus \(\mathcal D\ge M(3/10)q\) and \(\mathcal D\le 5\alpha\). It passes the stronger comparison \(F+k_{\rm R409}e_4+\beta_{\rm R409}\mathcal D\) comparison with positive uniform reserve \(689723662299439949/9840000000000000000\).

The Haar moments \( \mathbb E t=\mathbb E s=1/5,\ \mathbb E t^2=\mathbb E s^2=1/15,\ \mathbb E(ts)=1/30\) give exactly \(25\mathbb E F=B(3/10)\). From the displayed \(T\) we get the correct \(\mathbb E T^2\). Then \(\sum x_s^2=T^2-4T+6-F\), so its Haar identity holds for the stated equal marginals. The polarized latitude averaging identity for \(F\) also holds, since \(F=H+K\) on the projective level is the restriction of a bihomogeneous polynomial of degree \((2,2)\) on coefficient vectors, using \(\|w\|^2\) to homogenize. For (1), the uniform score margin is at least \(4083902530000065823/54180000000000000000\), using \(K\le a_1,\ H\le H(1)\) and the product bounds. The replay checks that on the earlier central trace interval the base fourth square lies below both old marks while the base third lies above them. Moving from the base product to the model product only increases the third square and decreases the fourth. The fifth square is zero, so the positive fifth-square central panels give no further test of this model.

This model certifies consistency of the marginal eigenvalue data, Haar identities, pointwise scalar score, the new high trace gap, adjacent-square ties, and global mark incidence in the displayed range. Its elementary polynomials have the full required degrees and individual sums of squared moduli. A joint fourth-minor derivative identity rules out simultaneous realization of this specific spectrum by one capped complex linear pencil. At a rank-three direction its scalar fourth elementary polynomial vanishes to fourth order, while the cap forces a nonzero first derivative of the fourth exterior power. [Joint proof and replay](joint-constraints.md) The projected exterior pencil supplies a separate linear example on the projective top-four subspace. The new result excludes marginal spectra with \(\lambda_1\ge L(y)\) on the stated spread interval. The trial remains open on those spread values.

## Exact replay

Run the [standard-library replay](replay.py) with assertions enabled from this directory.

    python3 -IBS replay.py

It checks the strict high-trace gap polynomials and their derivatives over the full closed latitude interval. It also verifies the scalar spectrum's discriminant, mark controls and Haar identities. [Central fixed-trace comparisons](../central-gram-1429/README.md)
