# Fermi–Walker and Levi-Civita transport for matched-tangent paths

Run `python3 ch39-fermi-walker-clock.py` from this directory. The replay checks rational matched-tangent trajectories in a supplied vacuum plane wave and a flat control. A clock mark denotes the positive Hermitian form of a specified unit timelike vector. The comparison here uses the paths' common initial unit tangent as that mark. [Experiment #1168](https://github.com/the-omega-institute/trureturing-experiments/issues/1168) · [Brinkmann causal transport #1156](https://github.com/the-omega-institute/trureturing-experiments/pull/1156)

## The comoving equation

Use the metric \(g=-2\,du\,dv+|dx|^2+x^{\mathsf T}K(u)x\,du^2\), with symmetric trace-free \(K\). Let the path have constant proper-time rate \(\tau>0\) with respect to \(u\), so \(2v'=\tau^2+|x'|^2+x^{\mathsf T}Kx\). In the adapted null tetrad \(\ell=\partial_u+(x^{\mathsf T}Kx/2)\partial_v,\ k=\partial_v,\ e_i=\partial_{x_i}\), write \(N_s\) for the null rotation with transverse shift \(s\) and \(\mathcal N_s\) for its linear generator. On components \((U,V,X)\) in this tetrad, \(N_s\) acts by
\[
 (U,V,X)\longmapsto (U,V+s\cdot X+U|s|^2/2,\ X+Us).
\]
The adapted frame has connection \(-\mathcal N_{Kx}\,du\). The path's unit tangent is \(U_{\rm path}=N_{x'}U_0\) with \(U_0=(1,\tau^2/2,0)/\tau\). Complete the rest frame with \(Z=(1,-\tau^2/2,0)/\tau\) and the two screen axes, transporting this basis to comoving coordinates by \(N_{x'}\).

In the comoving frame the Levi-Civita connection is \(\mathcal N_w\,du\), where \(w=x''-Kx\). Indeed the derivative of the null frame change contributes \(\mathcal N_{x''}\,du\), and all null generators commute. The components of \(\mathcal N_w\) obey
\[
 \mathcal N_w U_0=w/\tau,\qquad
 \mathcal N_w Z=w/\tau,\qquad
 \mathcal N_w e_i=(w_i/\tau)(U_0-Z).
\]
The first expression determines the acceleration, and the time-space block is exactly the boost part in Fermi–Walker transport. The latter requires \(\nabla_{U_{\rm path}}V=U_{\rm path}\,g(a,V)-a\,g(U_{\rm path},V)\) with \(a=\nabla_{U_{\rm path}}U_{\rm path}\). It sends \(U_{\rm path}\) to itself as a moving tangent field. For spatial rest-frame components only the spatial connection remains in the equation. Thus the spatial rotation obeys
\[
 R'(u)=-J(w(u))R(u)/\tau,\qquad R(0)=I,\qquad
 J(w)Z=w,\quad J(w)e_i=-w_i Z .
\]
The ordinary norm of \(J(w)\) on the rest space is \(|w|\). [Fermi, Note II](https://neo-classical-physics.info/uploads/3/4/3/6/34363841/fermi_-_fermi-walker_transport.pdf) · [Palmer, Takahashi and Westman, §5.3](https://arxiv.org/abs/1108.3896)

## Endpoint comparison and the tangent clock

Take two paths with common endpoints and the same unit tangents at those endpoints. Use the comparison that transports along path 1 and returns by the inverse transport of path 2, in common endpoint gauges. Fermi–Walker transport sends the common initial tangent to the common final tangent on each path. Its comparison fixes the initial tangent, so the spin lift preserves the corresponding positive clock form and the relative trace excess is \(q_{\rm FW}=0\). It can still rotate the spatial frame. In the carried-clock encoding, the equal forms on the two branches give identical full-rank side states. Their generalized eigenvalue ratio is one, below the exact whitening requirement \(L^2\) for \(L>1\). An independently measured, oriented gyroscope can still register the spatial rotation. [Carried-clock whitening criterion #1091](https://github.com/the-omega-institute/trureturing-experiments/pull/1091) For an externally supplied time mark \(C=(C^0,\mathbf C)\) in the common base rest frame, a spatial relative rotation through \(\theta\) gives \(-2(g(C,RC)+1)=4|\mathbf C_\perp|^2\sin^2(\theta/2)\), where \(\mathbf C_\perp\) is the projection perpendicular to its rotation axis.

The Levi-Civita comparison is the null rotation with \(z=\int_0^1 K(x_1-x_2)\,du\). Its tangent clock gives \(q_{\rm LC}=|z|^2/\tau^2\), since the coefficient \(-g(U_{\rm path},k)\) at the base is \(1/\tau\). The two transport laws therefore give different results for the same physical tangent and controlled trajectories whenever \(z\ne0\). For motion with \(w\) confined to one fixed transverse axis, the rotation generators commute. Matched endpoint velocities give \(\int (w_1-w_2)\,du=-z\), so the Fermi–Walker relative angle in the oriented \(Z,e_1\) plane is \(+z_1/\tau\). Reversing the comparison reverses that angle. [Clock return convention #1001](https://github.com/the-omega-institute/trureturing-experiments/pull/1001)

For \(K=\operatorname{diag}(1,-1)\), use \(f(u)=u^2(1-u)^2\), \(x_1=(3/2)f e_1,\ x_2=-x_1\), and \(\tau=1\). The two paths have zero transverse endpoints and endpoint slopes. The equation defining \(v'\) gives a common \(\Delta v=293/560\), so they also share both longitudinal endpoints and full unit tangents there. Their \(z_1=1/10\) gives \(q_{\rm LC}=1/100\). Fermi–Walker transport gives angle \(1/10\) with tangent-clock trace excess zero.

## Flat two-axis control

Set \(K=0\), \(g_1(u)=(2u-1)f(u)\), and \(x_\pm=A(f,\pm g_1)\) with \(A=1/1000,\ \tau=1\). Both shapes and their derivatives vanish at the endpoints. The common longitudinal displacement is \(39375001/78750000\) and Levi-Civita comparison is the identity. Fermi–Walker rotations differ because spatial generators in two directions fail to commute. [Rhodes and Semon, Thomas rotation](https://arxiv.org/abs/gr-qc/0501070)

Let \(J_i=J(e_i)\). The first term in the ordered expansion vanishes by the endpoint derivatives. The second-order pure-direction terms also vanish. The mixed terms use \(\int_0^1 f'g_1''=2/35\) and \(\int_0^1 f''g_1'=-2/35\), yielding
\[
 R_\pm(1)=I\mp \frac{2A^2}{35}[J_1,J_2]+\text{remainder}.
\]
Here \([J_1,J_2]e_1=e_2\). The derivative bounds \(|f''|\le2,\ |g_1''|\le3\) give integrated generator norm at most \(5A\), so the remainder norm is at most \(e^{5A}(5A)^3/6\). At the given rational \(A\) it is less than \((5A)^3/3<2A^2/35\). The two \(e_2,e_1\) rotation entries therefore have opposite signs, proving nonidentity of their Fermi–Walker comparison even in the flat metric. The calculation uses prescribed trajectories and supplies the result for a torque-free spin convention.
