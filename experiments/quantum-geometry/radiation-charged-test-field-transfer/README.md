# Transfer from fixed data to the small-charge scalar endpoint

For a fixed nonzero longitudinal wave number on the exact homogeneous Einstein–radiation–scalar geometry, small scalar charge produces a rotating endpoint transfer. After an explicit rescaling and subtraction of a logarithmic offset, the transfer is a rotation of the zero-charge oscillatory past data, with angle of order \(J^{-2}\). The ratio of the averaged test-mode stress to the homogeneous scalar stress has a nontrivial interval of limiting values as the background charge vanishes.

[Charged endpoint mode data](https://github.com/the-omega-institute/trureturing-experiments/blob/b6efda98788489512e167a171fd6c7c6141716db/experiments/quantum-geometry/radiation-charged-endpoint-test-field/README.md)

## Fixed-slice data and the zero-charge reference

Fix \(S,\kappa,m_*,V_*,a_*>0\), the nonzero longitudinal wave number \(k\), transverse magnitude \(K\ge0\), and test mass \(\mu\ge0\). For the homogeneous scalar charge \(J\), set
\[
 L_J=\sqrt{S^2+3\kappa J^2/2},\qquad
 \delta=(1-S/L_J)/3,\qquad
 \alpha=3\kappa m_*.
\]
Use \(v=V/L_J\) as the endpoint parameter. The exact volume speed is \(y_J(V)=\sqrt{L_J^2+\alpha V^{2/3}}\), so \(dv/dt=y_J/L_J\), and \(v=t(1+O(t^{2/3}))\) near zero. The transverse and longitudinal scale factors have the forms
\[
 a=a_{0,J}v^\delta(1+O(v^{2/3})),\qquad
 b_x=b_{0,J}v^{1-2\delta}(1+O(v^{2/3})),\qquad
 a_{0,J}^2 b_{0,J}=L_J.
\]
The \(O(v^{2/3})\) factors and their derivatives in \(J^2\) are uniformly bounded in a sufficiently small fixed \(v\)-interval after division by \(v^{2/3}\). This follows directly from the exact radius formula as a smooth function of \(J^2,v^{2/3}\) after removing the leading power. Also \(b_{0,J}>0\) is smooth in \(J^2\). Write \(\omega_J=|k|/b_{0,J}\), so \(\omega_J-\omega_0=O(\delta)\) as \(J\to0\). [Exact charged background](https://github.com/the-omega-institute/trureturing-experiments/blob/966df0b17007b96b8d3c040ae1fb86a083910e43/experiments/quantum-geometry/radiation-stiff-horizon-instability/README.md)

The test field obeys the exact first-order system \(\dot\chi=\Pi/V,\ \dot\Pi=-V\Omega_J^2\chi\), with \(\Omega_J^2=k^2/b_x^2+K^2/a^2+\mu^2\). Prescribe real data \((\chi,\Pi)\) at the fixed volume \(V=V_*\), independent of \(J\). Equally the argument permits data tending to a fixed nonzero real pair there. Use \(s=\log v\) with fixed units and \(X_J=(\chi,\Pi/(L_J\omega_0))\). Then
\[
 \frac{dX_J}{ds}
  =\frac{L_J}{y_J}
       \begin{pmatrix}
           0 & \omega_0\\
           -v^2\Omega_J^2/\omega_0 &0
       \end{pmatrix}X_J .
 \tag{1}
\]
At \(J=0\) its coefficient is the constant oscillator matrix with frequency \(\omega_0>0\), plus a term integrable as \(s\to-\infty\). For the rotation
\[
 R(\vartheta)=
   \begin{pmatrix}\cos\vartheta&-\sin\vartheta\\
                   \sin\vartheta&\cos\vartheta\end{pmatrix},
\]
it follows that
\[
 X_0(s)=R(-\omega_0 s)\,c+o(1)
                       \qquad (s\to-\infty)
 \tag{2}
\]
for a unique real vector \(c\). To see this, conjugate the first-order system by its constant oscillator propagator. The conjugated coefficient is integrable, so the propagator and its inverse are bounded and have limits at the past end. In particular \(c\ne0\) for a nonzero fixed limiting Cauchy pair.

## Matching at an intermediate volume

For small nonzero \(J\) choose \(v_m=\delta^2\), in the fixed units of \(v\), and \(s_m=\log v_m\). On a fixed compact \(s\)-interval away from \(-\infty\), continuous dependence in (1) gives convergence of the data, also with the slight \(O(\delta)\) displacement of the fixed-volume initial section in \(s\). For \(s_m\le s\le s_*\) where \(s_*<0\) is a fixed matching point, the difference between the charged and zero-charge coefficient matrices is
\[
                         O(\delta(1+|s|)).
\]
For the longitudinal entry use \(v^2 k^2/b_x^2=\omega_J^2 e^{4\delta s}(1+O(v^{2/3}))\) and \(0\le1-e^{4\delta s}\le4\delta|s|\). The exact smooth radiation factors give an \(O(\delta)\) difference after this leading power is removed. The transverse contribution is a smooth bounded factor times \(e^{(2-2\delta)s}\), and the mass contribution is a constant times \(e^{2s}\). Their differences obey the same estimate, as does \(L_J/y_J\). Integrating the bound in \(s\) gives \(O(\delta(1+|\log\delta|)^2)\). Variation of constants against the bounded zero-charge propagator and Grönwall's inequality therefore give
\[
                     X_J(s_m)=R(-\omega_0 s_m)c+o(1).
 \tag{3}
\]

Put \(z=\omega_J v^{2\delta}/(2\delta)\), \(z_m=\omega_J v_m^{2\delta}/(2\delta)\), and \(P_J=y_J/L_J\). In this variable the equation is
\[
     (P_J z\chi_z)_z+P_J^{-1}z(1+\mathcal R_J)\chi=0 .
\]
The exact coefficients give \(P_J-1=O(v^{2/3})\) and
\(\mathcal R_J=O(v^{2/3}+v^{2-6\delta}+v^{2-4\delta})\). Near zero choose the exact endpoint basis \(j_J,y_J^{\mathrm{mode}}\) whose leading data in \(z\) are \(1\) and \((2/\pi)(\log(z/2)+\gamma)\), respectively. The weighted Volterra construction at \(z\le1\) gives convergence of their values and \(z\)-weighted derivatives to \(J_0,Y_0\) there. The same construction applies to the parameter \(v\) because \(v/t\to1\) with error \(O(t^{2/3})\). In particular it preserves the endpoint constants and the logarithmic datum used in proper time.

On \(1\le z\le z_m\) use \(Y=(\sqrt z\,\chi,\sqrt z\,P_J\chi_z)\). The coefficient matrix is
\[
 \begin{pmatrix} (2z)^{-1} & P_J^{-1}\\
                 -P_J^{-1}(1+\mathcal R_J) & -(2z)^{-1}
 \end{pmatrix}.
\]
Its difference from the Bessel system is bounded by \(C v_m^{2/3}\) for small \(\delta\), since the other error exponents stay above \(2/3\). The unperturbed \(J_0,Y_0\) fundamental matrix in this state is bounded with bounded inverse on \(z\ge1\). This follows from the large-argument expansions and the constant determinant \(2/\pi\). The accumulated perturbed coefficient bound is \(O(z_m v_m^{2/3})=O(\delta^{1/3})\). Variation of constants gives an \(o(1)\) error in the Bessel fundamental matrix at \(z_m\), because the initial matrix at \(z=1\) converges. [NIST DLMF 10.17](https://dlmf.nist.gov/10.17)

Write the charged solution as \(c_{1,J}j_J+c_{2,J}y_J^{\mathrm{mode}}\). At \(z_m\), the endpoint basis matrix in \(Y\) is
\[
 \sqrt{2/\pi}\,R(-z_m+\pi/4)+o(1).
\]
Also \(P_J\chi_z=\Pi/(L_J\omega_J v^{2\delta})\), so at this point \(Y=\sqrt{z_m}(X_J(s_m)+o(1))\). We have
\[
 z_m=\omega_J/(2\delta)+\omega_J s_m+o(1),\qquad
 (\omega_J-\omega_0)s_m=o(1).
\]
Substituting (3) and inverting the endpoint basis at the matching point yields the exact leading transfer
\[
 \sqrt{\frac{4\delta}{\pi\omega_J}}
     \begin{pmatrix} c_{1,J}\\ c_{2,J}\end{pmatrix}
         =R\!\left(\frac{\omega_J}{2\delta}-\frac{\pi}{4}\right)c+o(1).
 \tag{4}
\]
The use of \(\omega_J\) in this phase retains its finite correction after division by \(\delta\).

In original endpoint data \(\chi=A_J+B_J\log t+o(1)\), the basis normalizations give
\[
 B_J=\frac{4\delta}{\pi}c_{2,J},\qquad
 A_J=c_{1,J}+\frac2\pi
          \left[\log\frac{\omega_J}{4\delta}+\gamma\right]c_{2,J}.
 \tag{5}
\]
Thus \(B_J=O(\sqrt\delta)\). The other datum can grow at order \(\delta^{-1/2}\log(1/\delta)\), and the normalized data in (4) rotate through a full circle in the small-charge limit for \(c\ne0\).

## Endpoint stress relative to the homogeneous scalar

For a normalized real spatial Fourier mode take the coordinate average of its test stress. The leading comoving density of a logarithmic branch is \(|B_J|^2/(2t^2)\), and the coefficient is zero at this order for a bounded branch. The homogeneous scalar density is \(J^2/(2V^2)\). A longitudinal null ray with affine normalization \(d\xi/dt=b_x\) has homogeneous scalar stress \(J^2/(V^2 b_x^2)\). The leading averaged test stress in that direction is \(|B_J|^2/(t^2 b_x^2)\), again with zero coefficient at this order if \(B_J=0\). The spatial derivative of a fixed wave is lower order for fixed nonzero charge. Consequently both ratios have the same fixed-\(J\) endpoint limit,
\[
                              \frac{L_J^2 |B_J|^2}{J^2}.
\]
By (4)–(5) and \(L_J^2\delta/J^2\to\kappa/4\), this becomes
\[
 \frac{\kappa\omega_0}{\pi}
      \left|\left[R\!\left(\frac{\omega_J}{2\delta}
                                  -\frac{\pi}{4}\right)c\right]_2\right|^2
               +o(1)
 \qquad (J\to0).
\]
The phase is continuous and tends to positive infinity as \(J\downarrow0\). The set of subsequential limits of this iterated stress ratio is exactly
\[
                     [\,0,\; \kappa\omega_0\|c\|^2/\pi\,] .
\]
The ratio compares a fixed linear mode with its prescribed background. The nonlinear behavior when the mode also sources the Einstein equations remains open.

## Replay

The companion verifies the source digests, the matching scales, the rotating phase algebra and the stress normalization. Six numerical fixtures propagate the exact charged coefficients from order-zero Bessel data at the rescaled coordinate \(z=1\). This initialization converges to the exact charged initialization as the charge tends to zero.

~~~sh
python3 -B ch39-radiation-charged-test-field-transfer.py
~~~
