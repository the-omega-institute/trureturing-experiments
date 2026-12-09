# The oblique tensor in a first strain derivative

In the odd oblique sector of the marked LRS solution, the material strain, its first time derivative and the conserved planar vorticity determine the independent tensor configuration on each oblique mode. The relation is local in space after taking a second-order multiplier of the strain derivative. This multiplier has minimal spatial order among differential identities using these readings. [Research issue #1931](https://github.com/the-omega-institute/trureturing-experiments/issues/1931) · [Oblique marked constraint](https://github.com/the-omega-institute/trureturing-experiments/pull/1928)

## A local observation identity

Take \(k=(k_x,0,k_z)\) with \(k_xk_z\ne0\) and use the \(e^{ik\cdot x}\) convention. Keep the odd \(y\)-polarized perturbations of the comoving anisotropic marked background. As in the oblique shift calculation, impose \(k^x h_{xy}+k^z h_{zy}=0\) with \(k^j=\bar\gamma^{jj} k_j\). Put \(P_t=-\Delta_\gamma\) on the two coordinates \(x,z\) and write \(\rho_t^2\) for its Fourier symbol. The gauge-invariant marked readouts are
\[
 A=ik_x\rho_t^2q,\qquad V=-ik_xp/D_0 .
\]
Define the tensor reading
\[
 T=\partial_z h_{xy}-\partial_x h_{zy}.
\]
A transverse spatial gauge variation of \(h_{jy}\) is proportional to \(\partial_j\xi^y\), and the curl in \(T\) cancels it. The time gauge variation of the diagonal homogeneous background has no \(xy\) or \(zy\) component. Thus \(T\) is an odd-sector gauge-invariant metric configuration. It can be read from the inverse material strain, whose variation for \(j=x,z\) is \(\delta(B^{-1})_{jy}=h_{jy}-\bar\gamma_{yy}\partial_j q\). The two derivatives in \(T\) cancel the label displacement correction. The material-volume clock has zero odd variation. All three readings have zero odd-sector background, so the linear proper-time derivative along the material flow is the background \(\partial_t\) at fixed labels.

If \(T=i K_h\) where \(K_h=k_z h_{xy}-k_xh_{zy}\), the gauge gives
\[
 h_{xy}=k^z K_h/\rho_t^2,\qquad h_{zy}=-k^x K_h/\rho_t^2,\qquad
 W=(H_x-H_z)k^x k^zK_h/\rho_t^2 .
\]
Here \(W=\sum_j H_j k^j h_{jy}\) is the tensor term in the shift. With specific enthalpy \(\mathfrak h\), the marked displacement obeys
\[
 \dot q=\left(\frac{1}{D_0\mathfrak h\bar\gamma_{yy}}
              +\frac{2}{mv\bar\gamma_{yy}\rho_t^2}\right)p
        -\frac{2iW}{\bar\gamma_{yy}\rho_t^2}.
\]
Substituting into \(\rho_t^2\dot A-\dot{\rho_t^2}A=ik_x(\rho_t^2)^2\dot q\) yields the local operator identity
\[
 \begin{aligned}
 P_t\partial_t A-(\partial_tP_t)A+
 \left(\frac{P_t^2}{\mathfrak h\bar\gamma_{yy}}+
       \frac{2D_0 P_t}{mv\bar\gamma_{yy}}\right)V
 =
 \frac{2(H_x-H_z)\bar\gamma^{xx}\bar\gamma^{zz}}{\bar\gamma_{yy}}\,
 \partial_x^2\partial_z T .
 \end{aligned}
\]
The distinction between \(P_t\partial_t A\) and \(\partial_t(P_t A)\) records the variation of the raised wave vector. All coefficients on the display are smooth background functions. At an anisotropic epoch the tensor factor is nonzero whenever \(k_xk_z\ne0\), so the three measured modal values recover the tensor configuration there. Division to recover \(T\) from this identity uses the inverse derivative multiplier. The identity itself is spatial differential.

## Minimal multiplier order

Fix an epoch with \(H_x\ne H_z\). At every oblique \(k\), consider differential identities taking the form \(U\,\partial_t A+R A+S V=L T\), with finite-order spatial differential operators in \(x,z\). Their coefficients may vary smoothly in space and depend on the epoch. Require that \(U\) retain a nonzero strain derivative on the oblique sector.

The pure material displacement solutions have \(V=T=0\) and \(q\) constant, so \(\partial_t A=(\dot\rho_t^2/\rho_t^2)A\) on their Fourier components. Testing all such modes gives the polynomial identity \(U(k)\dot\rho_t^2+R(k)\rho_t^2=0\), pointwise in the spatial coefficients. Since \(H_x\ne H_z\), the two binary quadratic polynomials \(\rho_t^2,\dot\rho_t^2\) share no factor. Indeed \(\dot\rho_t^2=-2H_x\bar\gamma^{xx} k_x^2-2H_z\bar\gamma^{zz}k_z^2\), and on either complex null line of \(\rho_t^2\) its value is nonzero away from the origin. Thus \(\rho_t^2\) divides \(U\). This forces order at least two, achieved by \(P_t\).

The tensor coefficient can also be read by choosing \(A=V=0\) with arbitrary \(T\) at the epoch. After \(U=\rho_t^2 U_0\) the multiplier of \(T\) is the displayed third spatial derivative times \(U_0\). A nonzero differential identity in this class therefore observes the derivative of the tensor shown above. The construction recovers the odd tensor configuration on oblique modes. Reconstruction of its full time evolution and the other physical channels remains open here.

## Replay

The standard-library replay checks the Fourier signs, local multiplier identity and coprimality using exact rational anisotropic data.

~~~sh
python3 -B ch39-oblique-tensor-observation.py
~~~
