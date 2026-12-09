# Finite proper-time observation of the odd oblique gravity–material sector

For the aligned marked LRS solution at a time with unequal \(x\) and \(z\) expansion rates, consider modes \(k=(k_x,0,k_z)\) with \(k_xk_z\ne0\). The odd quadratic action splits into a tensor–material block and an æther–mediator block. The material strain and its first two proper-time derivatives, together with the conserved vorticity, determine the four linear Cauchy data of the tensor–material block on each mode. [Research issue #1933](https://github.com/the-omega-institute/trureturing-experiments/issues/1933) · [Oblique shift calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/1928) · [First derivative identity](https://github.com/the-omega-institute/trureturing-experiments/pull/1932)

## Exact quadratic split

Use the aligned comoving positive-density solution on the spatial torus with \(\gamma_{xx}=\gamma_{yy}\), homogeneous spatial volume factor \(v\), \(m=M_P^2>0\), \(c_{13}=0\), and zero background mediator. The odd sector of the \(y\)-reflection on \(y\)-independent fields retains \(h_{xy},h_{zy}\), shift \(B=B^y\), material displacement \(q=\delta Z^y\), covariant æther tilt \(w_y\), and mediator \(X_y\). The single spatial gauge row removes the longitudinal combination \(k^x h_{xy}+k^z h_{zy}\), where \(k^j=\gamma^{jj}k_j\). The shift is auxiliary. The lapse, the other two shifts, and the time-gauge vector belong to the even sector. The algebraic unit-æther and orthogonal-mediator conditions are incorporated in the covariant variables.

The first variations of the spatial volume, the lapse and the æther Lorentz factor vanish on odd fields. With \(N=1\) and \(\Gamma=(1+\gamma^{ij}w_iw_j)^{1/2}\), the æther expansion numerator is
\[
 \partial_t(v\Gamma)+\partial_j(v\gamma^{ji}w_i-v\Gamma B^j).
\]
The shift flux vanishes by \(\partial_y=0\). The linear tilt divergence also vanishes by \(\partial_y=0\). At quadratic order the time term separates into a volume term and a tilt term because \(\Gamma_2=w_y^2/(2\gamma_{yy})\) uses the background metric. The only tensor–tilt cross term in the expansion numerator is \(\partial_j(v\,\delta\gamma^{jy}w_y)\). In the action it multiplies the homogeneous background expansion and integrates to zero on the torus. The linear æther acceleration and exterior derivative depend only on \(w_y\). The mediator has zero background, so its kinetic, spatial and acceleration-coupling contributions involve \(X_y,w_y\) alone at quadratic order. The Einstein and material terms involve the metric, shift and \(q\). This gives the split of the integrated quadratic action and its linear Euler–Lagrange equations. The independent propagating \(w_y,X_y\) directions have vanishing material readouts, including all their time derivatives in this sector. [Covariant action and kinetic terms](https://github.com/the-omega-institute/trureturing-experiments/tree/69e0f032487f33b4971d27bfce01b52899f77b37/experiments/quantum-geometry/curved-full-state)

Put \(r=\rho_t^2=\gamma^{xx}k_x^2+\gamma^{zz}k_z^2\), take the Fourier convention \(e^{ik\cdot x}\), and use the tensor curl
\[
 T=i(k_z h_{xy}-k_x h_{zy}),\qquad
 h_{xy}=\frac{k^zT}{ir},\qquad h_{zy}=-\frac{k^xT}{ir}.
\]
The coefficient of \(\dot T\) in \(k^x\dot h_{xy}+k^z\dot h_{zy}\) vanishes. Hence eliminating the shift preserves the Einstein kinetic term in \(\dot T\), whose coefficient in the real-mode normalization is
\[
 \frac{mv}{4\gamma_{yy}}
 \frac{\gamma^{xx}(k^z)^2+\gamma^{zz}(k^x)^2}{r^2}
 =\frac{mv\gamma^{xx}\gamma^{zz}}{4\gamma_{yy}r}>0 .
\]
The shift square has kinetic Hessian \(g=mv\gamma_{yy}r/2\) and the material term is \(f|\dot q-B|^2/2\), where \(f=D_0\mathfrak h\gamma_{yy}>0\), \(D_0\) is the conserved coordinate particle density \(D_0=v\bar n\) and \(\mathfrak h\) is the specific enthalpy. The Schur complement in \(\dot q\) is \(fg/(f+g)\). Thus the two retained fields have a regular Legendre map. The material displacement is cyclic because \(q\) is a \(y\)-independent shear of the material labels, and the material term gives \(p=f(\dot q-B)\) and \(\dot p=0\). The four data \((p,q,T,\dot T)\) are independent on each real phase, with the usual conjugacy condition between Fourier modes \(k\) and \(-k\).

## Reconstruction from the material readings

With \(H_j=\tfrac12\partial_t\log\gamma_{jj}\), the shift solution gives
\[
 \dot q=s p+\eta T,\qquad
 s=\frac1{D_0\mathfrak h\gamma_{yy}}+\frac2{mv\gamma_{yy}r},\qquad
 \eta=-\frac{2(H_x-H_z)k^x k^z}{\gamma_{yy}r^2}.
\]
The gauge-invariant material readouts are \(A=\alpha q\), \(V=\beta p\), with \(\alpha=ik_xr\) and \(\beta=-ik_x/D_0\). Their homogeneous backgrounds vanish in this sector and the material clock has zero odd linear variation. To linear order the proper-time derivatives along the material flow are therefore background \(t\) derivatives at fixed labels. In particular \(\dot V=0\).

The first two derivatives are
\[
 \begin{aligned}
 \dot A&=\dot\alpha\,q+\alpha(sp+\eta T),\\
 \ddot A&=\ddot\alpha\,q+2\dot\alpha(sp+\eta T)
           +\alpha(\dot s\,p+\dot\eta\,T+\eta\dot T).
 \end{aligned}
\]
The matrix \(M\) from \((p,q,T,\dot T)\) to \(Y=(V,A,\dot A,\ddot A)\) is lower triangular with diagonal \((\beta,\alpha,\alpha\eta,\alpha\eta)\). Its determinant \(\beta\alpha^3\eta^2\) is nonzero when \(k_x k_z(H_x-H_z)\ne0\). Successively solving its rows gives \(p,q,T,\dot T\). With only \(V,A,\dot A\), pure tensor velocity has all three readings zero at the epoch. The second derivative detects it through \(\alpha\eta\dot T\). At an isotropic-expansion epoch or on either excluded axis the displayed four-reading determinant vanishes.

On an interval on which the determinant stays nonzero, let \(K(t,k)\) be the first-order Cauchy matrix of the reduced tensor–material block in the four data above. Then the readings obey the closed modal equation
\[
 \dot Y=(\dot M+MK)M^{-1}Y.
\]
The first three rows express \(\dot V=0\) and the definitions of \(\dot A,\ddot A\). The last row expresses \(\partial_t^3 A\) as a linear combination of the four readings. The reconstruction uses Fourier multipliers on the oblique sector. Spatial differential closure, the even sector, and nonlinear unequal-time quantum observables remain separate open problems.

## Replay

The standard-library script evaluates the constraint symbol and its coefficient derivatives on exact rational coefficient jets. It tests the forward map, all four reconstruction steps on independent data, the determinant criterion and the invisible tensor-velocity witness. It also checks both velocity Hessians from their unreduced forms.

~~~sh
python3 -B ch39-oblique-gravity-material-jets.py
~~~
