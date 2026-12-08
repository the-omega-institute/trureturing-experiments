# A finite-distance calibration for the elastic cross tide

For the compact elastic source with speed \(s=1/2\), keep the source intensity, spatial profile, and command convention fixed. In the linearized retarded solution define the normalized cross-tide contrast \(A_R=R\Delta R_{0203}/(4G)\) at \(x=Re_1\), \(t=R+4\). Then
\[
|A_R-A_\infty|\le \frac{354}{R^2}\qquad(R\ge8).
\]
The coefficient of \(R^{-1}\) in this normalized contrast vanishes at the pulse center by inversion symmetry. The existing outgoing calibration gives \(A_\infty>0.0307385042828\), so \(A_R>0\) for \(R\ge108\) and \(A_{128}>0.0091\). The finite-distance transfer to an on-axis rotated cross tide uses this same coefficient. [Compact elastic source](README.md#a-causal-elastic-source-with-equal-energy-and-momentum-densities) · [Rotated source](README.md#conditional-transfer-to-the-elastic-cross-tide)

## Moving light-cone boundary

In units \(c=1\), write \(p(\tau)=\phi(16(\tau-4))\), \(\phi(z)=(1-z^2)_+^6\), and use \(W(\tau,z)=p(\tau)\prod_i\phi(z_i)\). Put \(Z=(z_2,z_3)\), \(G_0(z,v)=v^{\mathsf T}S(z)v\), where \(S\) is the spatial differential tensor of \(\prod_i\phi(z_i)\), and let \(G_j=\partial_{z_1}^jG_0\). Let \(b=Re_1-z\), \(\ell=|b|\), and \(\xi=t-\tau\). Define the normalized straight-leg kernel
\[
k_R(\xi)=\frac{R}{D},\qquad
D^2=(v\cdot b)^2+(1-s^2)|b|^2-2(v\cdot b)\xi+s^2\xi^2 .
\]
The retarded time integral stops at \(\tau_b=t-\ell\). The cross curvature equals \(-\tfrac12\partial_t^2\Delta h_{23}\) since the retained source contrast has zero energy density, momentum density, and trace. At \(t=R+4\) the normalized result is
\[
A_R=-\frac12\int v_2v_3G_0(z,v)
\left[p'(\tau_b)k_R(\ell)+p(\tau_b)k_R'(\ell)
+ \int_{-\infty}^{\tau_b}p(\tau)k_R''(t-\tau)\,d\tau\right]d^3z\,d\sigma(v).
\]
Here kernel primes differentiate \(\xi\) at fixed \(b\), and \(d\sigma\) is normalized angular measure.

For the first two terms use \(y=R-\ell\), \(\lambda=1/R\), \(d=1-\lambda y\), and \(\kappa=(d^2-\lambda^2|Z|^2)^{1/2}\). Then \(z_1=y+e\), with
\[
e=\frac{\lambda |Z|^2}{d+\kappa},\qquad
J=\partial_y z_1=\frac{d}{\kappa},\qquad J_y=\frac{\lambda^3|Z|^2}{\kappa^3}.
\]
On the support of \(p(4+y)\), \(|y|\le1/16\). For \(R\ge8\) and \(|Z|^2\le2\) one has \(d,\kappa\ge15/16\), hence
\[
0\le e\le\frac{16}{15}\lambda,\qquad
\left|e-\lambda e^{(1)}\right|\le\frac{\lambda^2}{7},\qquad
e^{(1)}=\frac{|Z|^2}{2},\qquad
|J-1|\le\frac65\lambda^2,\qquad |J_y|\le\frac52\lambda^3 .
\]
For the displacement bound, use \(|2-d-\kappa|\le\lambda(2|y|+e)\) and \(d+\kappa\ge15/8\). The other bounds follow directly from the formulas for \(J\) and \(J_y\). In particular \(|z_1|,|y|\) and the interval between them lie within \(1/5\). The time bump therefore fits inside the \(y\) integration range of the original source, and its endpoint values vanish.

Write \(\alpha=1-v_1\), \(a=-\alpha y+v_\perp\cdot Z\), \(N_0=v_1-s^2\), and define
\[
L=\alpha+\lambda a+\lambda v_1e,\qquad B=\frac1L,\qquad
T=\lambda\frac{v\cdot(e_1-\lambda z)-s^2d}{L^3},
\]
At arrival \(D=\ell-v\cdot b\), so \(B=k_R(\ell)\) and \(T=k_R'(\ell)\). Here \(L\ge d/2\ge15/32\), \(1/2\le\alpha\le3/2\), \(|a|\le13/16\), and \(|L-\alpha|\le\lambda\). For \(N=v\cdot(e_1-\lambda z)-s^2d\) we have \(|N-N_0|\le\lambda\) and \(|N_0|\le3/4\).

Integrating the term with \(p'(4+y)\) by parts in \(y\), the normalized boundary contribution is
\[
\frac12\int p(4+y)v_2v_3
\big[G_1(z,v)J^2B+G_0(z,v)(J B_y+J_y B-JT)\big]\,dy\,d^2Z\,d\sigma(v).
\]
An inverse expansion and \(B_y=\lambda[\alpha-v_1(J-1)]/L^2\) yield
\[
\begin{aligned}
|B-1/\alpha+\lambda a/\alpha^2|&\le11\lambda^2,\\
|B_y-\lambda/\alpha|&\le10\lambda^2,\qquad |B_y|\le7\lambda,\\
|J^2B-1/\alpha+\lambda a/\alpha^2|&\le17\lambda^2,\\
|J B_y+J_y B-\lambda/\alpha|&\le12\lambda^2,\\
|JT-\lambda N_0/\alpha^3|&\le60\lambda^2.
\end{aligned}
\]
For the first line, bound \((L-\alpha)-\lambda a\) by \((8/15)\lambda^2\) and use the exact inverse remainder \((L-\alpha)^2/(\alpha^2 L)\). For the next line, the difference of inverse squares contributes at most \(\lambda^2[(32/15)^2+2(32/15)]\). The term with \(J-1\) contributes at most \((3/5)(32/15)^2\lambda^3\). The third and fourth lines follow by multiplying with the stated bounds for \(J\) and \(J_y\). For the last line, the inverse cube is \(3(32/15)^4\)-Lipschitz on the denominator range and \(|N-N_0|\le\lambda\). The rational replay checks these constants before applying them.

## Cancellation and remainder

Let \(G_j^0=G_j(y,Z,v)\). The first-order boundary integrand after removing the factors \(p(4+y)v_2v_3/2\) is
\[
-a G_1^0/\alpha^2+e^{(1)}G_2^0/\alpha+
G_0^0(1/\alpha-N_0/\alpha^3).
\]
Under \((y,Z)\mapsto(-y,-Z)\), \(a,G_0^0,G_2^0\) are odd, \(G_1^0,e^{(1)}\) are even, and the time bump is even. Thus the integrated first-order term is zero. The zeroth-order term contains \(G_1^0/\alpha\). All transverse derivatives integrate to zero in that term, leaving the known center value \(A_\infty=C_s F^{(4)}(4)\).

Let \(M_j\) bound \(\int \sup_{|z_1|\le1/5}|v_2v_3 G_j(z,v)|\,d^2Z\,d\sigma(v)\). Expand \(G_1(y+e,Z,v)\) through first order in \(\lambda\), using \(e-\lambda e^{(1)}=O(\lambda^2)\) and Taylor's second-order remainder. Expand \(G_0(y+e,Z,v)\) only through zeroth order because its factor starts at order \(\lambda\). The boundary remainder after transverse and angular integration is bounded by
\[
\frac{\lambda^2}{2}\int p(4+y)dy\,
\left[72M_0+26M_1+4M_2+\frac65M_3\right].
\]
The two sources of \(M_0\) are the remainders \(12+60\) from the derivative of \(JB\) and \(JT\). For \(M_1\), the bound is \(17+(16/15)(2+6)<26\). For \(M_2\), the bound is \((16/15)(13/4)+2/7<4\). For \(M_3\), it is \((16/15)^2<6/5\). These estimates use Taylor bounds with the suprema taken before integration over \(Z,v\).

For the source norms use \(\|\phi^{(r)}\|_1\le(1,2,10,52)_r\) for \(r=0,1,2,3\). The first is the exact bump integral \(2048/3003<1\), and \(\|\phi'\|_1=2\) by monotonicity on either side of zero. The variation of \(\phi'\) gives \(\|\phi''\|_1=(48/\sqrt{11})(10/11)^5<10\). The variation of \(\phi''\) gives \(\|\phi'''\|_1=24+96(8/11)^4<52\), using its extrema at \(0,\pm\sqrt{3/11}\). Uniform spherical fourth moments and Cauchy–Schwarz give
\[
\int|v_2v_3(v_1^2-v_2^2)|\,d\sigma\le1/120,\qquad
\int|v_2v_3v_iv_j|\,d\sigma\le1/240\quad(i\ne j).
\]
With \(f_j=\sup_{|z_1|\le1/5}|\phi^{(j)}(z_1)|\), expand the spatial tensor component by component. The diagonal pair contributes at most \(f_{j+1}/15\). The 12, 13, and 23 pairs respectively contribute at most \(f_j/6+f_{j+2}/60\), \(13f_j/30+f_{j+2}/60\), and \(f_{j+1}/12+f_{j+3}/120\). Hence \(M_j\le3f_j/5+3f_{j+1}/20+f_{j+2}/30+f_{j+3}/120\), and the same estimate with full-line norms gives \(\int|v_2v_3 G_0|\,d^3z\,d\sigma\le5/3\). The replay bounds \(f_0,\ldots,f_6\) by absolute polynomial coefficient sums on \([-1/5,1/5]\).

For the integral term in \(A_R\), put \(N_\xi=v\cdot b/R-s^2\xi/R\). The derivative formula is
\[
k_R''=\lambda^2\left[\frac{3N_\xi^2}{(D/R)^5}-\frac{s^2}{(D/R)^3}\right].
\]
On the full spatial and time support, \(D/R\) is the norm of \(e_1-v-\lambda[z+v(4-\tau)]\) in the quadratic form \((1-s^2)I+vv^{\mathsf T}\). The norm of \(e_1-v\) is \(\alpha\), and the form has operator norm one. Therefore \(D/R\ge1/2-\lambda(\sqrt3+1/32)>1/4\). Also \(|N_\xi|\le1\). This gives \(|k_R''|\le3088\lambda^2\). The integration length within the time bump is at most \(1/8\), and \(|p|\le1\). Its contribution to the error is therefore at most \((3088/16)(5/3)\lambda^2\).

Finally \(\int p(4+y)dy=2048/(16\cdot3003)\). Adding the two rational remainder bounds gives \(1295316690898129/3665771484375 <354\). The certified positive value at finite distance applies to the stated weak-field model, with the matched source intensity and the same retarded boundary condition.

Run **`python3 ch39-finite-radius-diagonal.py`** from this directory to reproduce the estimates and the positive finite-distance threshold.
