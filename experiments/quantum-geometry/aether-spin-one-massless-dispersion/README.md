# Massless transverse matter response and its large-momentum logarithm

In the exactly massless diagonal reference model, the canonical transverse matter response has a \(K^4\log K^2\) real dispersive term along the free spin-one ray. Retaining the metric shift gives a controlled pole near the free speed when \(gK^2\log(K^2/\mu^2)\) is held fixed and small. The pole approaches a displaced real scaled frequency and its relative width is of order \(1/\log(K^2/\mu^2)\). [Massive free-shell cut](https://github.com/the-omega-institute/trureturing-experiments/pull/1649) · [Constrained transverse inverse](https://github.com/the-omega-institute/trureturing-experiments/pull/1642) · [Research issue #1650](https://github.com/the-omega-institute/trureturing-experiments/issues/1650)

## Two exact massless source blocks

Set the scalar masses to zero and retain \(C=\operatorname{diag}(1/4,3/4)\) and \(c_{14}=1/2\). The two species have speeds \(c_L=1/2\) and \(c_H=\sqrt3/2\), with diagonal matter vertices in this basis. A species of speed \(c\) gives the canonical source vector
\[
 v_c=\begin{pmatrix}(1-c^2)/\sqrt{c_{14}}\\ -1\end{pmatrix}.
\]
The two entries multiply the same transverse amplitude \((E_q-E_p)p_e\), since the metric shift couples to \(T^{0i}-J_i=-\dot\phi\,\partial_i\phi\). Here \(p_e\) is the daughter momentum projected onto the unit transverse polarization.

Let \(x,y\) be the daughter radii divided by \(K>0\). The massless shell fixes \(x+y=\Omega/(cK)\) and \(|x-y|\le1\). The transverse factor is \(P^2=[(x+y)^2-1][1-(x-y)^2]/4\). With the canonical current convention and identical-daughter factor \(1/2\), the radial and azimuthal integrations use
\[
 \int P^2(x-y)^2\,dx=\frac{(\Omega/(cK))^2-1}{30}.
\]
The positive-frequency spectral matrix is therefore
\[
 \rho_c(\Omega,K)=
 \frac{K^2(\Omega^2-c^2K^2)}{960\pi c^3}
 \mathbf 1_{\Omega>cK}\,v_cv_c^{\mathsf T}.
\]
The full matrix is the sum over the two species. In particular the light contribution to the wave entry on the free spin-one ray agrees with the normalized \(K^4\) coefficient of the massive calculation.

## Locally subtracted dispersive matrix

Let \(\Delta_c=c^2K^2-z^2\) and \(U_c=v_cv_c^{\mathsf T}/(1920\pi^2 c^3)\). The positive retarded convention has \(\operatorname{Im}\Pi^+(\Omega)=\rho(\Omega)/2\). In the even dispersion integral substitute \(u=\Omega^2-c^2K^2\), obtaining the formal integral \(K^2U_c\int_0^\infty u\,du/(u+\Delta_c)\). Subtract its value and first \(\Delta_c\) derivative at the common positive point \(\mu^2\). The convergent scalar integral is
\[
 \int_0^\infty u\left[\frac1{u+\Delta}
                -\frac1{u+\mu^2}
                +\frac{\Delta-\mu^2}{(u+\mu^2)^2}\right]du
 =\Delta\log(\Delta/\mu^2)-\Delta+\mu^2 .
\]
The last two terms on the right give a local polynomial after multiplying by \(K^2U_c\). Absorb these into the chosen fixed local contact polynomial \(P(z,K)\), with degree at most four in external frequency and momentum and real reciprocal values on the real axis. The resulting transverse matrix is
\[
 \Pi(z,K)=K^2\sum_{c=L,H}U_c\,\Delta_c\log(\Delta_c/\mu^2)+P(z,K).
\]
On the physical upper rim of an occupied cut the logarithm has imaginary part \(-\pi\). Multiplication by the negative \(\Delta_c\) recovers the stated positive absorption. This subtraction is local in the full external momentum of the transverse block.

## Keep the shift in the high-momentum limit

Set \(s=z/K\), \(L=\log(K^2/\mu^2)\) and hold \(\lambda=gK^2L>0\) fixed. In the outgoing continuation through the light cut around \(1/\sqrt2\), the normalized inverse is
\[
 K^{-2}D=
 \begin{pmatrix}1/2-s^2&0\\0&-1/2\end{pmatrix}
 -\lambda B(s)-\frac{\lambda}{L}\,C_{\rm out}(s)+O(K^{-1}/L),
\]
where \(B(s)=\sum_c(c^2-s^2)U_c\). The analytic correction \(C_{\rm out}\) consists of \(\sum_c(c^2-s^2)\log_{\rm out}(c^2-s^2)U_c\) and the degree-four part of the fixed contact polynomial on the ray. The heavy logarithm is real near the free speed. For the light logarithm choose the value with imaginary part \(-\pi\) on the real interval \(c_L<s<c_H\).

For sufficiently small fixed \(\lambda\), the real limiting matrix \(D_\lambda\) has a simple root \(s_\lambda\) of its wave Schur complement near \(1/\sqrt2\). The shift entry stays nonzero. Indeed at \(\lambda=0\) the shift is \(-1/2\) and the wave derivative is \(-\sqrt 2\). Set
\[
 u_\lambda=
 \begin{pmatrix}1\\ \lambda B_{bA}(s_\lambda)/[-1/2-\lambda B_{bb}(s_\lambda)]\end{pmatrix},
 \quad
 R_\lambda=u_\lambda^{\mathsf T}
 \left(e_A e_A^{\mathsf T}-\lambda\sum_c U_c\right)u_\lambda .
\]
By continuity \(R_\lambda>0\). The Schur derivative is \(u_\lambda^{\mathsf T}D_\lambda'(s_\lambda)u_\lambda=-2s_\lambda R_\lambda\) because \(u_\lambda\) is the vector with unit wave component obeying the shift constraint. The leading real displacement is positive, since \(1920\pi^2 B_{AA}(1/\sqrt2)=-9/4+1/(12\sqrt3)<0\).

The analytic implicit-function theorem for the outgoing continuation then gives
\[
 s_K=s_\lambda-
 \frac{\lambda\,u_\lambda^{\mathsf T} C_{\rm out}(s_\lambda)u_\lambda}
 {2s_\lambda R_\lambda L}+O(L^{-2}).
\]
Only the light species contributes to the imaginary part at this order. Its projected coefficient is \(\pi(s_\lambda^2-c_L^2)u_\lambda^{\mathsf T}U_Lu_\lambda>0\); the projection is nonzero by continuity from the wave component at \(\lambda=0\). Consequently \(s_K\) lies below the real axis and \(-2\operatorname{Im}s_K/\operatorname{Re}s_K\) decays as \(1/L\) with a positive coefficient. The fixed real contact terms enter the real correction at order \(L^{-1}\). This double-scaling conclusion concerns the exactly massless transverse response with fixed local contact terms. Transfer of its dispersive limit to the noncommuting massive doublet remains open.

The replay evaluates the subtracted scalar integral independently on a finite interval after a change of variables. It then solves the two-channel Schur equation in the reference contact choice \(P=0\) and compares the imaginary part to the analytic correction.

~~~sh
python3 ch39-aether-spin-one-massless-dispersion.py
~~~
