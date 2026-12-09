# Splitting the critical cold-pressure double root

At the exact critical pressure, the scalar-pressure oscillator retained in the cold-pressure experiment has a positive growth rate of order one. In the full frozen harmonic companion, three order-zero diagonal entries can instead split the repeated branch at order \(k^{1/6}\). The earlier estimates give their sizes. Computing their combination in the specified freezing convention remains the input needed to decide the full leading split. [Cold-pressure cutoff](https://github.com/the-omega-institute/trureturing-experiments/tree/a124c10149dc351a78dab8fe208b60d9dc7ca750/experiments/quantum-geometry/cold-pressure) · [Research issue #1851](https://github.com/the-omega-institute/trureturing-experiments/issues/1851)

Let \(c_s=\sqrt7/5\), and use the signed scalar eigenvalue \(-ic_s k\) at positive wave number \(k\). Fix the balanced positive-density cell family with drift \(b=c_s e\) at the chosen point. Use the suppressed pressure scale \(c_f=\chi_* k^{-2/3}\) and set
\[
 \epsilon=k^{-1/3},\quad
 \lambda=-ic_s k+\epsilon^{-1}\zeta,\quad
 \sigma_*=(1-c_s^2)\chi_*,\quad
 \sigma_*^2=3r^2,\quad \kappa_0=2r^3,\quad r>0.
\]
The last two identities encode discriminant zero. The limiting polynomial factors as
\[
 f(\zeta)=\zeta^3+\sigma_*^2\zeta-i\kappa_0
          =(\zeta-ir)^2(\zeta+2ir).
\]

## Retained scalar-pressure oscillator

Keep the complete scalar oscillator, the pressure coefficient at the resonant frequency, and the leading velocity–density coupling. Write \(\tau=\lambda+ic_s k\), \(S_0=\mathcal S/(m\mathcal K)\), and use longitudinal \(\nu=ik\,\delta b_\parallel\). With \(\psi\) the scalar configuration and \(d=\delta D\), the equations of this retained model are
\[
 (\lambda^2+c_s^2k^2)\psi=S_0d,\qquad
 \tau\nu=-k^2\mathcal F\psi+\frac{\sigma_*^2 k^{2/3}}{D_0}d,\qquad
 \tau d=-D_0\nu.
\]
Here \(D_0\mathcal F S_0=2c_s\kappa_0\). Elimination gives
\[
 (\lambda^2+c_s^2 k^2)(\tau^2+\sigma_*^2 k^{2/3})
      =2c_s\kappa_0 k^2 .
\]
After factoring out \(-2ic_s k^2\) the exact polynomial is
\[
 f(\zeta)+\frac{i\epsilon^2}{2c_s}\zeta^2(\zeta^2+3r^2).
\]
Set \(\zeta=ir+\epsilon z\) and divide by \(\epsilon^2\). The limiting equation is \(3ir z^2-ir^4/c_s=0\). Both roots are simple in \(z\), and the remainder is \(O(\epsilon)\) on compact \(z\) disks. The branches therefore obey
\[
 \lambda_\pm=-ic_s k+ir k^{1/3}
         \ \pm \sqrt{\frac{\kappa_0}{6c_s}}+O(k^{-1/3}).
\]
The sign comes from the retained second temporal derivative of the scalar oscillator. The replay uses a rational algebra fixture for this retained model.

## Order-zero terms in the full frozen equations

Use the fixed field convention of the cold companion. Freeze the linearized coordinate equations at the selected cell, then apply the constant Fourier multipliers specified below. The geometric first-order unknown is \((ik\,\delta Q,\partial_t\delta Q)\), the velocity unknown is \(\nu=ik\,\delta b\), and the density unknown is \(d=\delta D\). The derivative auxiliaries satisfy their defining relations. The fixed-cell geometric principal companion has a simple signed scalar eigenvector with amplitude \(s\), and its other wave speeds are separated from \(-c_s\). The pressure family is smooth in \(w=c_f^2\) at the limiting positive-density cell, and the drift has been tuned exactly. [Cold companion and signed density residue](https://github.com/the-omega-institute/trureturing-experiments/tree/0107921638d07a97b46d7f784076994cead49016/experiments/quantum-geometry/dust-spectral)

Let \(V_{\rm off}\) denote the other geometric wave amplitudes. Use the scales \(\nu=\epsilon^{-2}u\) and \(d=\epsilon^{-1}d_1\). In the unscaled off-band row the density source is \(O(\epsilon^{-1})\), the velocity stress is \(O(k^{-1}\epsilon^{-2})=O(\epsilon)\), and the scalar geometric coupling is \(O(1)\). The off-band inverse is \(O(k^{-1})=O(\epsilon^3)\) on compact \(\zeta\) disks about \(ir\). Thus \(V_{\rm off}=O(\epsilon^2)\) times the norm of the scaled amplitudes. Feedback from these bands to the scaled scalar equation is \(O(\epsilon^3)\), and the principal acceleration feedback to the scaled velocity equation is \(O(\epsilon^2)\). The number-density equation has no metric-derivative entry.

Divide the scalar, velocity, and density equations respectively by \(\epsilon^{-1},\epsilon^{-3},\epsilon^{-2}\). Algebraic velocity stress in the scalar row is \(O(\epsilon^2)\). The part of the pressure differential beyond its value at the resonant covector is \(O(\epsilon^2)\) in the scaled velocity row. The \(\delta b\) and \(\delta g\) terms in \(\delta\log n\) also first enter at \(O(\epsilon^2)\) or higher. The smooth sound-speed drift of all background coefficients is \(O(w)=O(\epsilon^4)\). From the bounded coefficients only the three diagonal entries of the cold system can survive at order \(\epsilon\) in the longitudinal system. Bounded mixing in the velocity block can enter the transverse rows at order \(\epsilon\). Their leading block is \(\zeta I\), which is invertible near \(ir\). Eliminating them contributes at order \(\epsilon^2\) because coupling between longitudinal and transverse velocity is zero at leading order.

Write \(\alpha_s\) for the projection of the geometrical order-zero companion onto the simple signed scalar line, \(\alpha_u\) for the longitudinal order-zero coefficient of the dust coordinate velocity, and \(\alpha_d\) for the density diagonal coefficient, all evaluated at the limiting cell. They are real in the convention above. In the geometric sector the leading companion is \(ik\) times a real matrix with a real signed scalar eigenspace. Its order-zero matrix comes from real first-derivative terms acting on \(ik\,\delta Q\) and \(\partial_t\delta Q\). Algebraic terms in \(\delta Q\) enter at \(O(k^{-1})\) in this convention. Pressure effects on these three diagonal entries enter above order \(\epsilon\) after scaling.

The effective determinant near \(ir\) can therefore be normalized by the off-band and transverse invertible factors. Its expansion is
\[
 F(\zeta,\epsilon)
 = f(\zeta)+\epsilon g_1(\zeta)+O(\epsilon^2),
 \qquad
 g_1(\zeta)=-\alpha_s(\zeta^2+3r^2)
                      -(\alpha_u+\alpha_d)\zeta^2 .
\]
Indeed the order-zero scaled longitudinal matrix has rows
\((\zeta,0,-B_s)\), \((-i\mathcal F,\zeta,-\sigma_*^2/D_0)\),
\((0,D_0,\zeta)\). The order-\(\epsilon\) correction to this matrix is
\(-\epsilon\operatorname{diag}(\alpha_s,\alpha_u,\alpha_d)\). In particular
\[
 g_1(ir)=r^2\Delta,\qquad
 \Delta=\alpha_u+\alpha_d-2\alpha_s .
\]
If \(\Delta\ne0\), set \(\zeta=ir+\epsilon^{1/2}z\). Dividing by \(\epsilon\) gives \(3ir z^2+r^2\Delta+O(\epsilon^{1/2})\), uniformly for bounded \(z\), with two simple limiting roots. The simple-root estimate gives
\[
 \lambda_\pm=-ic_s k+ir k^{1/3}
         \ \pm \sqrt{i r\Delta/3}\,k^{1/6}+O(1).
\]
For real nonzero \(\Delta\) one branch has positive real part on the \(k^{1/6}\) scale with coefficient \(\sqrt{r|\Delta|/6}\).

If \(\Delta=0\), the two offsets in \(\lambda\) remain bounded. On \(|\zeta-ir|=R\epsilon\), the leading quadratic is of order \(R^2\epsilon^2\), while \(\epsilon g_1=O(R\epsilon^2)\) and the remainder is \(O(\epsilon^2)\). Rouché's theorem with \(R\) large gives the bound. If \(F\) has a second coefficient \(g_2\) in its \(\epsilon\) expansion, the order-one offsets satisfy the limiting quadratic
\[
 3ir z^2+g_1'(ir)z+g_2(ir)=0 .
\]
At this order one must include the off-band acceleration response, the velocity-to-wave stress, the pressure correction from the temporal offset and from \(\delta\log n\), the transverse Schur correction, and the products of the existing diagonal shifts. The cold and cutoff experiments give the leading couplings and the sizes of the lower-order coefficients. They leave the evaluation of \(\alpha_s\) and this second coefficient open.

## Coordinate coefficients and freezing convention

For the cold continuity equation in coordinate density, \(\alpha_d=-\partial_i b^i\). The geodesic equation gives
\[
 \alpha_u
 = e_i\bigl[-\partial_j b^i+\delta^i_j\Gamma^0(v,v)
       -2\Gamma^i_{j\mu}v^\mu+2b^i\Gamma^0_{j\mu}v^\mu\bigr]e^j,
 \qquad v=(1,c_s e).
\]
For the selected source profile rotating in \(z\), the spatial metric correction and velocity on the slice depend only on \(z\), and \(b^z=0\). At \(z=0\) the drift points along \(x\). Thus the spatial parts of \(\alpha_d\) and of the longitudinal velocity derivative vanish. In a Gaussian background chart near the slice, \(\Gamma^0_{0\mu}=0\), \(\Gamma^i_{0j}=K^i{}_j\), and \(\Gamma^0_{ij}=K_{ij}\) with the positive expansion convention. The conformal metric gives \(\Gamma^x_{xx}=0\). Consequently
\[
 \alpha_d=0,\qquad \alpha_u=(3c_s^2-2)H_x,\qquad
 H_x=K(e_x,e_x)
\]
in the orthonormal frame of the actual corrected slice. The Gaussian spacetime conditions here fix the needed first metric derivatives. Assigning Gaussian lapse and shift values only at the slice does not fix their normal derivatives.

There is a further distinction between changing variables and freezing the equations. For example multiply the perturbation density \(d\) by \(\exp(\beta(t-t_*))\) on a compact interval about the freezing time. This smooth real change has a bounded inverse and is the identity at \(t_*\). If applied before freezing, the new time derivative adds \(\beta\) to the density diagonal, with every principal coefficient and all off-diagonal entries at the cell equal to their old values. Thus it shifts \(\Delta\) by \(\beta\). A fixed time-independent change of frozen variables gives a similarity. The density example shows why the subprincipal spectral statement must specify the variable convention used before freezing.

The full calculation concerns the derivative-compatible harmonic equations. Exact finite-frequency harmonic and normal subsidiary constraint satisfaction and the nonlinear cold limit remain open.

## Replay

The standard-library replay checks the exact normalized double-root coefficients and follows both split pairs in a retained oscillator fixture and a companion with a specified real diagonal correction. The analytic expansion gives the small-parameter orders.

~~~sh
python3 -B ch39-cold-pressure-double-root.py
~~~
