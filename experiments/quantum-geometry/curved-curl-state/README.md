# Local curl states on the full curved torus

The linear horizontal curls of the covariant æther tilt and a polar mediator form a local two-field sector of the exact LRS æther vacuum. Their commutator is supported inside the wider of the two acoustic cones, which lies inside the metric cone. A pure quasifree state on this sector has exactly the two signed acoustic wavefront relations. The construction uses modes in arbitrary spatial directions, with the horizontal curls vanishing on the axial Fourier labels. [Exact aligned LRS vacuum](https://github.com/the-omega-institute/trureturing-experiments/pull/1749) · [Distinct-speed axial construction](https://github.com/the-omega-institute/trureturing-experiments/issues/1781)

## The oblique vector sector

Use proper time \(t\), \(s=1+\varepsilon t>0\), \(\varepsilon>0\), \(a_\perp=s^{-1/2}\), \(b=s^2\), and \(v=a_\perp^2b=s\). The background metric is \(-dt^2+a_\perp^2(dx_1^2+dx_2^2)+b^2dz^2\). Its æther is \(u=\partial_t\) and the background covector mediator is zero. Take \(c_{13}=0\), \(c_2=7/2\), \(\alpha=c_{14}=1\), \(c_A^2=c_1/\alpha\), and a massive polar mediator of speed \(c_X\) with acceleration coupling \(+\beta M_P\sqrt\alpha\,X^\mu u^\nu\nabla_\nu u_\mu\). The two positive speeds are distinct and below one. The polynomial relation for the aligned vacuum remains valid at these speeds because its acceleration and twist vanish. The spatial manifold is a marked three-torus with equal horizontal periods. [Aligned æther solutions](https://arxiv.org/abs/1011.6466) · [Modified mediator action](https://github.com/the-omega-institute/trureturing-experiments/pull/1699)

For a nonzero horizontal Fourier covector \(k_\perp\), choose an orthonormal horizontal coordinate direction \(x\) along it and the orthogonal direction \(y\). These names denote a basis for this Fourier symbol. At quadratic order \(y\)-reflection leaves the \(t,x,z\) covector fixed and separates the odd fields \(w=\delta u_y\), \(X_y\), and \(h_{\mu y}\) for \(\mu=t,x,z\). The constant-coefficient spatial derivatives depend only on that covector. Thus the symmetry of the symbol is valid even for a direction whose reflection does not preserve the marked lattice.

Compute the odd quadratic restriction using the Killing chart
\[
g=g_{\rm base}+a_\perp^2(dy+B_\mu dx^\mu)^2,\qquad
g_{\rm base}=-dt^2+a_\perp^2dx^2+b^2dz^2,\qquad \mu=t,x,z.
\]
This exact chart evaluates the Hessian along the odd perturbations. The full background solves its equations, so quadratic changes to the even fields implicit in this chart do not change that Hessian. Since \(\partial_y=0\), the density \(\sqrt{-g}=v\) is independent of \(B\). The unit æther chart
\[
u^\mu=(\Gamma,0,0),\quad
u^y=a_\perp^{-2}w-\Gamma B_t,\quad
\Gamma=\sqrt{1+a_\perp^{-2}w^2}
\]
gives \(u_y=w\) and \(u_\mu=-\Gamma\delta_\mu^t+B_\mu w\). Thus
\[
\nabla_\rho u^\rho=v^{-1}\partial_t(v\Gamma),
\qquad
(du)_{ty}^{(1)}=\dot w,\qquad(du)_{iy}^{(1)}=\partial_iw\quad(i=x,z).
\]
The linear acceleration is \(\dot w\,dy\) by \(a^{(u)}=u\mathbin{\lrcorner}du\). The quadratic expansion term in the action, after integrating by parts in time, contributes \(+M_P^2c_2\dot K_0\,v a_\perp^{-2}w^2/2\), where \(K_0=\dot v/v=\varepsilon/s\). The electric and curl entries of the mediator at first order are \(\dot X_y\) and \(\partial_i X_y\). Orthogonality gives zero temporal component at first order, and its projected divergence vanishes there since \(\partial_y=0\). All these matter quadratic terms are independent of \(B_\mu\) at fixed \(w,X_y\).

The Einstein term depends only on the odd metric variables in this restriction. The \(\xi^y\) gauge transformation acts on \(B_\mu\) by \(\partial_\mu\xi^y\), up to the overall sign convention, and leaves \(w,X_y\) fixed. For \(k_\perp\ne0\) one can impose \(B_x=0\) by this gauge. The remaining metric equations and their normal constraints are homogeneous in the odd metric block, since there is no quadratic cross coupling. Setting \(B_\mu=0\) solves those rows for a sourced \(w,X_y\) solution and contributes zero to its symplectic form. The independent even block cannot be sourced by the odd covector fields in the linearized equations. This gives the direct symplectic summand used here. [Covariant flat acceleration reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/1677)

## Canonical action and variable signed speeds

The common proper-time kinetic weight for the two coordinate covectors is \(v a_\perp^{-2}=s^2\). Rescale by \(f=s\), with \(A=M_P\sqrt\alpha\,f w\), \(Y=f X_y\), and use unit-normalized torus Fourier modes. The kinetic rescaling uses a time boundary term and \(\ddot f=0\). The normalized action on each symbol is the Fourier restriction of the real two-field action for \(q=(A,Y)^{\mathsf T}\) with density
\[
\begin{split}
\frac12\big[|\dot q|^2
-s|\mathcal C\nabla_\perp q|^2-s^{-4}|\mathcal C\partial_zq|^2
-U_A A^2-U_Y Y^2\big]
+\beta Y(\dot A-h A),\\
\mathcal C=\operatorname{diag}(c_A,c_X),\qquad h=\varepsilon/s,\qquad
U_A=\frac{c_2}{\alpha}\frac{\varepsilon^2}{s^2},\quad U_Y=M^2 .
\end{split}
\]
The acceleration term follows from \(+\beta f^2 X_y\partial_t(M_P\sqrt\alpha\,w)\). Write \(L_{12}=\beta\) with other entries zero, and \(V\) for the symmetric potential with diagonal \(U_A,U_Y\) and off-diagonal \(\beta h\). Then \(p=\dot q+Lq\). This gives the same scalar pair operator for every direction when regarded as an auxiliary system on the whole torus. Its assignments at \(k_\perp=0\) are immaterial to the curl observables below.

Let \(K=|k|>0\), \(n=k/K\), \(\rho(t,n)=\sqrt{s|n_\perp|^2+s^{-4}n_z^2}\), and \(C_+(t,n)=\rho(t,n)\mathcal C\). The exact Hamilton equations are \(\dot q=p-Lq\) and \(\dot p=L^{\mathsf T}p-(K^2C_+^2+V+L^{\mathsf T}L)q\). Put
\[
u^\sigma=\tfrac12(K^{1/2}C_+q+\sigma iK^{-1/2}p),\qquad \sigma=\pm1.
\]
The leading generator is \(-iKD\) with \(D=\operatorname{diag}(C_+,-C_+)\). For sign blocks \(\sigma,\tau\) the order-zero and order-minus-one coefficients are
\[
(B_0)_{\sigma\tau}
=\tfrac12\left[\frac{\dot\rho}{\rho}I
       -C_+LC_+^{-1}+\sigma\tau L^{\mathsf T}\right],\qquad
(B_1)_{\sigma\tau}
=-\tfrac{i\sigma}{2}(V+L^{\mathsf T}L)C_+^{-1}.
\]
In particular the time derivative of the leading normalization contributes \(O(1)\), with diagonal part \(\dot\rho/(2\rho)\). On a compact proper-time interval the four entries of \(D\) are separated uniformly on the direction sphere.

Extend the reduced coefficient functions smoothly to a constant auxiliary past, with \(s\) positive and constant and \(L,V=0\) before some time \(t_0\). The extension remains equal to the physical data in a neighborhood of the slab. Use the two ordinary oscillator vacua for every nonzero \(k\) at \(t_0\) and choose a pure Gaussian for the finite zero mode. Symplectic transport of all mode Cauchy data preserves positivity, purity and the signed canonical commutator. The normalized mode estimates are polynomial in \(K\), including for differentiated data and the inverse flow. They give the exact transport on smooth Fourier Cauchy data and make its two-point series a distribution.

The diagonalization uses \(T=I+\sum_{j\ge1}K^{-j}T_j\). At each order take the diagonal of the known coefficient as the diagonal transport and divide each off-diagonal entry by \(i(D_i-D_j)\). This works uniformly with all direction and time derivatives. The large-\(K\) cutoffs in a smooth asymptotic sum can be chosen independent of time and direction, so the change of basis is exactly the identity in the constant past. The conjugation error is smoothing. Applying Duhamel to it in the skew leading system gives a smooth kernel, since the order-zero coefficients only give a bounded amplification on compact time intervals. The positive branches have phase
\[
k\cdot(\mathbf x-\mathbf x')-c_j\int_{t'}^t
\sqrt{s(u)|k_\perp|^2+s(u)^{-4}k_z^2}\,du,\qquad j=A,X .
\]
The leading configuration amplitude on each matching component is \(1/[2c_jK\sqrt{\rho(t,n)\rho(t',n)}]\). The time-dependent factor comes from the order-zero diagonal transport and the extraction of \(q\) from \(u^\sigma\). [Axial signed-speed induction](https://github.com/the-omega-institute/trureturing-experiments/issues/1781) · [Microlocal diagonalization of wave evolution](https://arxiv.org/abs/1602.00930)

## Local curl kernel

In the original marked coordinates set
\[
C_A=\partial_{x_1}\delta u_{x_2}-\partial_{x_2}\delta u_{x_1},
\qquad
C_X=\partial_{x_1}\delta X_{x_2}-\partial_{x_2}\delta X_{x_1}.
\]
They are local linear gauge-invariant fields. The linear diffeomorphism action on the spatial æther covector is a gradient of the time gauge parameter, and the background mediator vanishes. For \(k_\perp\ne0\), the real unit vector
\[
e_y(k)=(-k_2,k_1,0)/|k_\perp|
\]
is odd under \(k\mapsto-k\). Use \(i e_y(k)\) to take each horizontal covector's scalar Fourier coefficient, and apply the same factor to its momentum. Then reality is conventional, \(q(-k)=\overline{q(k)}\), and the symplectic normalization is preserved. With \(N(t)=\operatorname{diag}((M_P\sqrt\alpha\,s)^{-1},s^{-1})\), the two-component physical curl mode is \(|k_\perp|N(t)q(k)\). For every axial label and for the zero mode the physical curl vanishes identically.

Let \(W_q\) be the translation-invariant canonical two-point kernel of the auxiliary scalar pair. Its exact curl counterpart and commutator are
\[
W_C(t,\mathbf x;t',\mathbf x')=
N(t)(-\Delta_\perp)W_q(t,\mathbf x;t',\mathbf x')N(t'),\qquad
\Delta_C=N(t)(-\Delta_\perp)\Delta_q N(t') .
\]
Here \(-\Delta_\perp\) acts in the first spatial variable. The single Laplacian represents one \(|k_\perp|\) factor from each endpoint. This local kernel identity uses no inverse spatial operator. Removing the axial labels is a direct symplectic summand of the auxiliary system. On the other labels \(|k_\perp|^{-1}\) preserves smooth Fourier data because the marked lattice has a positive minimum nonzero horizontal wave number. This identifies the curl algebra with that summand and gives a pure quasifree state on it.

The coupled scalar system has diagonal wave principal parts. The usual local wave energy flux bound with \(c_*=\max(c_A,c_X)\), followed by a bounded lower-order Gronwall term, gives causal support in
\[
g_*=-dt^2+c_*^{-2}(a_\perp^2|d\mathbf x_\perp|^2+b^2 dz^2).
\]
Indeed the normal flux in each component is bounded by its positive energy density times \(c_*\) in the appropriate orthonormal spatial frame, and the time derivatives of the spatial coefficient and the lower-order coupling enter the energy inequality without affecting the boundary flux. Thus the corresponding retarded and advanced supports also bound \(\Delta_C\). Since \(c_*<1\), the physical curls commute at metric-spacelike separation on the slab.

For the wavefront statement, periodize the branch oscillatory integrals. On compact time intervals their phase gradients in \(k\) are bounded away from zero on sufficiently distant lattice images. Repeated integration by parts in \(k\) makes those images a smooth sum. For each relevant image, the stationary equation in \(k\) is precisely the acoustic null displacement, whose covectors and sign are given by the displayed branch phase. The phase is nondegenerate since its derivatives with respect to the first spatial endpoint recover \(k\). Two different images cannot have the same covectors at the same endpoints on a given branch. Distinct speeds give disjoint nonzero characteristic covectors. For nonaxial covectors the differential curl multiplies the leading amplitude by \(|k_\perp|^2>0\), giving equality of the wavefront relation there. The full acoustic null relations follow by closure because nearby nonaxial rays converge to each axial ray. Thus the exact zero-axial Fourier identity coexists with axial directions in the wavefront set. This result concerns the physical local curl summand on the aligned LRS background.

## Replay

The standard-library replay tests the exact Killing metric determinants and unit normalization, a rational oblique polarization, the variable leading normalization and first Sylvester divisions, and the Fourier curl multiplier. The all-order argument and exact symplectic evolution give the state.

~~~sh
python3 -B ch39-curved-curl-state.py
~~~
