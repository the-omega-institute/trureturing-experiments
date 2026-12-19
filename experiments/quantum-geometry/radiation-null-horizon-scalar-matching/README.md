# Distributional scalar matching and symplectic transfer at the positive-area horizon

On the explicit continuous affine null metric, the complete nonzero-longitudinal-frequency test-scalar solution has a bounded distributional matching criterion. The regular Frobenius amplitude must agree on the two sides, while the oscillatory amplitudes are independent. Conserving the full sesquilinear mode current restricts complex-linear transfers to a phase on the oscillatory amplitude. For zero longitudinal frequency, the corresponding locally integrable solution can have a logarithmic branch, and the allowed current-preserving transfer of a single real oscillator is a shear.

## Metric and distributional mode equation

Use the affine null metric
\[
 g=-\nu^{-1}d\phi\,d\xi+F(\xi)d\phi^2+a(\xi)^2(dy^2+dz^2),
 \qquad
 \begin{cases}
 a=a_c+d\xi^{1/3},\quad F=\xi a_c/a,&\xi>0,\\
 a=a_c,\quad F=\xi,&\xi\le0
 \end{cases}
\]
with \(a_c,d,\nu>0\). The coordinates \(\phi,y,z\) are periodic. In these coordinates the determinant density is \(a^2/(2\nu)\), and \(g^{\phi\phi}=0,\ g^{\phi\xi}=-2\nu,\ g^{\xi\xi}=-4\nu^2F\). The extension metric is continuous and nondegenerate. [Exact affine geometry and regular scalar flux](https://github.com/the-omega-institute/trureturing-experiments/blob/c951441b17bc68a233757e6d8d7dca58645111da/experiments/quantum-geometry/radiation-null-horizon-scalar-flux/README.md)

For the mode \(e^{ik\phi+i\mathbf k_\perp\cdot(y,z)}v(\xi)\) of the minimally coupled test field of mass \(\mu\ge0\), put
\[
 c(\xi)=a^2F,\qquad
 U(\xi)=\frac{|\mathbf k_\perp|^2+\mu^2 a^2}{4\nu^2}.
\]
On each open side its scalar equation is
\[
 (c v')'+\frac{ik}{\nu}a^2 v'
                    +\frac{ik}{\nu}aa'v+Uv=0.
\]
Define the normal mode current
\[
 J=c v'+\frac{ik}{\nu}a^2v .
\]
Then the mode equation can be written
\[
                   J'=\frac{ik}{\nu}aa'v-Uv.                 \tag{1}
\]
Here \(c=a_c a\,\xi\) on the positive side and \(c=a_c^2\xi\) on the negative side. In particular \(c\) is locally Lipschitz across zero, \(a^2\) is locally absolutely continuous and bounded, and \(a'=O(\xi^{-2/3})\) on the positive side with \(a'=0\) on the negative side.

Equation (1) gives a distributional interpretation also for the nonregular modes. For a function \(v\) smooth away from zero with \(v=O(1+|\log|\xi||)\), define the weighted derivative \(cv'\) by
\[
                          cv'=(cv)'-c'v
\]
in distributions. The product \(c'v\) is locally integrable. The other potentially singular factor \(a'v\) is also locally integrable, since \(\xi^{-2/3}(1+|\log \xi|)\) has finite integral near zero. In the Frobenius classes below, \(cv\) has zero one-sided limits and its piecewise derivative is locally integrable. Thus \(cv\) is locally absolutely continuous, and the defined weighted derivative coincides with its classical value away from zero, with no extra measure concentrated on the horizon.

This interpretation follows directly from the scalar variational divergence form. In particular the densitized normal derivative is \(-2\nu J\) times the Fourier mode. The tangential \(\phi\)-current contains \(a^2v'\). For the derivative of this product in the mode equation one uses \(a^2v'=(a^2v)'-(a^2)'v\), well-defined by the same locally integrable factors. The transverse and mass terms are bounded coefficients times \(v\). Consequently (1) is equivalent to the mode equation with these conservative products, even for a bounded oscillatory \(v\) without a continuous trace at zero. For logarithmic modes local integrability is sufficient.

Since \(J\) is locally integrable and its one-sided derivatives satisfy (1) with locally integrable right-hand side, it has finite one-sided limits. Its distributional derivative has a delta term \((J(0+)-J(0-))\delta_0\) in addition to the ordinary derivatives. Thus gluing two smooth side solutions gives a distributional solution of (1) precisely when their normal current limits agree.

## Complete nonzero-frequency matching

Let \(k\ne0\), and set \(\kappa=k/\nu\). Normalize the positive-side regular and oscillatory Frobenius solutions as
\[
 f_+(\xi)=1+O(\xi^{1/3}),\qquad
 g_+(\xi)=\xi^{-i\kappa}(1+O(\xi^{1/3})).
\]
Their analytic factors are convergent in \(s=\xi^{1/3}\) near zero and have constant coefficient one. This follows from the regular singular equation
\[
 s v_{ss}+
 (1+sd/a+3ik a/(\nu a_c))v_s
 +(3ikd/(\nu a_c)+9s^2 U/(a_ca))v=0
\]
whose roots are \(0,-3i\kappa\). Their difference is noninteger.

On the negative side the equation is particularly simple:
\[
       \xi v''+(1+i\kappa)v'+(U_0/a_c^2)v=0,\qquad
       U_0=(|\mathbf k_\perp|^2+\mu^2a_c^2)/(4\nu^2).
\]
Its roots are \(0,-i\kappa\). With \(r=-\xi>0\) the two independent solutions are normalized as
\[
                      f_-=1+O(r),\qquad
                g_-=r^{-i\kappa}(1+O(r)).
\]
Their analytic factors in \(r\) likewise have constant coefficient one. The derivative \(\xi\partial_\xi r^{-i\kappa}=-i\kappa r^{-i\kappa}\) has the same sign on both sides because \(\xi=-r\).

Write the piecewise solution in these bases,
\[
                    v_\pm=A_\pm f_\pm+B_\pm g_\pm .
\]
For fixed coefficients, these functions are bounded near zero. Put \(r=|\xi|\), \(p_+=1/3,\ p_-=1\). The convergent Frobenius expansions give the common forms
\[
 v_\pm=A_\pm+B_\pm r^{-i\kappa}+O(r^{p_\pm}),\qquad
 \xi v_\pm'=-i\kappa B_\pm r^{-i\kappa}+O(r^{p_\pm}).
\]
Since \(a\to a_c\) and \(F/\xi\to1\), the oscillatory terms cancel in \(J\). The result is
\[
             J(0\pm)=i\kappa a_c^2 A_\pm .
\]
By (1), the necessary and sufficient distributional matching condition is
\[
                                  A_-=A_+.                       \tag{2}
\]
The coefficients \(B_+,B_-\) can be prescribed independently. In particular data of the regular branch can be matched to another regular branch by choosing both \(B\)'s zero. Full continuous transmission requires this choice, since \(r^{-i\kappa}\) has no limit at zero when \(\kappa\ne0\).

The oscillatory branch is bounded, yet its ordinary derivative has order \(r^{-1}\) and fails local \(L^1\) at the endpoint. The conservative definition of its distributional derivative is therefore essential. The full bounded mode is a distributional scalar solution under (2), and the conserved prescription (1) accounts for the interface without treating its unweighted derivative as an integrable function.

## Conserved mode flux and the full linear transfer

On each open side, the real coefficients \(c,U,a\) give the conserved quadratic current
\[
 \mathcal J(v)=c\,\operatorname{Im}(\bar v v')
                             +\frac{k}{2\nu}a^2|v|^2.
\]
Taking the imaginary part of the scalar equation multiplied by \(\bar v\) proves conservation, since the first-order term contributes
\((k/\nu)a^2\operatorname{Re}(\bar v v')\), and the zeroth-order imaginary term contributes \((k/\nu)aa'|v|^2\). Together these equal the derivative of the second current summand.

Using the normalized expansions on either side, \(c/\xi\to a_c^2\), and \(|r^{-i\kappa}|=1\), all regular-oscillatory cross terms cancel in the limit. Hence the exact conserved value is
\[
             \mathcal J(v_\pm)
                =\frac{k a_c^2}{2\nu}
                            (|A_\pm|^2-|B_\pm|^2).               \tag{3}
\]
The oriented sesquilinear form associated to this real quadratic current follows by complex polarization. In coefficient coordinates its matrix is a scalar multiple of \(\operatorname{diag}(1,-1)\). In particular the regular and oscillatory branch spaces are orthogonal for that pairing and have opposite signs.

A complex-linear per-mode transfer from all positive-side solutions to negative-side solutions compatible with (2) has the form
\[
             \begin{pmatrix}A_-\\ B_-\end{pmatrix}
                  =\begin{pmatrix}1&0\\ u&v\end{pmatrix}
                    \begin{pmatrix}A_+\\ B_+\end{pmatrix}.
\]
Conserving (3) for every pair of inputs is equivalent to \(|uA+vB|^2=|B|^2\) for all \(A,B\in\mathbb C\). Taking \(B=0\) forces \(u=0\), and then taking \(A=0\) forces \(|v|=1\). Thus every full complex-linear current-preserving transfer, with the same orientation of the \(\xi\)-normal on both sides, is
\[
                   A_-=A_+,\qquad B_-=e^{i\theta}B_+            \tag{4}
\]
for a real phase \(\theta\) modulo \(2\pi\). Conversely each such phase defines an invertible distributional matching preserving the complete sesquilinear mode current. For a real scalar, the Fourier pair \((k,\mathbf k_\perp)\) and \((-k,-\mathbf k_\perp)\) must have conjugate branch coefficients and conjugate transfer phases.

The formal analytic continuation of the leading complex power \(\xi^{-i\kappa}\) through argument \(+\pi\) or \(-\pi\) yields \(|\xi|^{-i\kappa}e^{+\pi\kappa}\) or \(|\xi|^{-i\kappa}e^{-\pi\kappa}\), respectively. Neither multiplier has modulus one for \(k\ne0\). Thus using that multiplier to relate the two oscillatory amplitudes violates (3). This comparison concerns the complex-power factor of the normalized local branches. The prescribed negative metric is given independently on \(\xi<0\), so its full analytic Frobenius factors are determined by its own equation.

## Zero longitudinal frequency

For \(k=0\) the side equations have real coefficients and the indicial root is repeated. The normalized real regular modes satisfy \(f_+(0)=f_-(0)=1\). Their derivatives are bounded at the respective endpoints, as one sees from the positive-side series starting with \(1+O(s^3)\) and the negative-side regular analytic series in \(r=-\xi\). On a sufficiently small punctured interval they have no zeros. Choose the second real solution on each side by reduction of order,
\[
                 g_\pm=f_\pm\int_{\xi_{\pm,*}}^\xi
                                     \frac{d\zeta}{c(\zeta)f_\pm(\zeta)^2}
\]
for some fixed nonzero base point \(\xi_{\pm,*}\) on that side. These choices fix the additive constants in \(g_\pm\), and satisfy
\[
                 c(f_\pm g_\pm'-f_\pm' g_\pm)=1 .
\]
Since \(c=a_c^2\xi(1+O(r^{p_\pm}))\), each second solution has leading logarithm
\(g_\pm=a_c^{-2}\log r+O(1)\) and \(c g_\pm'\to1\). The latter follows directly by differentiating the reduction-of-order expression, since \(cf_\pm'\) is \(O(r)\).

For arbitrary real branch amplitudes \(A_\pm,B_\pm\), the resulting \(v_\pm=A_\pm f_\pm+B_\pm g_\pm\) are locally integrable, with at most logarithmic growth. They belong to the conservative distributional class above. Their \(J=cv'\) limits are \(B_\pm\). Therefore the exact distributional condition now becomes
\[
                                  B_-=B_+.                       \tag{5}
\]
The finite regular amplitude \(A\) need not agree across the horizon. When \(B=0\), a jump of the regular amplitude represents a bounded distributional solution since multiplication by \(c\), which vanishes at the horizon, removes its derivative delta in the normal current. Continuity, if additionally imposed, requires agreement of the amplitudes.

The real oriented Wronskian pairing of two solutions with coordinates \((A,B)\) and \((\widetilde A,\widetilde B)\) is
\[
       c(v\widetilde v'-v'\widetilde v)
                    = A\widetilde B-B\widetilde A .
\]
The physical densitized scalar momentum multiplies this pairing by \(-2\nu\) in the chosen orientation. For a single real transverse profile, a real-linear transfer on all branch coordinates preserving (5) is of the form
\((A_-,B_-)=(tA_++\gamma B_+,B_+)\) with real \(t,\gamma\). Preservation of the symplectic pairing is equivalent to determinant one, hence
\[
                   A_-=A_++\gamma B_+,\qquad B_-=B_+,\qquad
                                  \gamma\in\mathbb R .           \tag{6}
\]
Each such shear is invertible and preserves the full real Wronskian. For a nonzero transverse frequency there are two real spatial modes. Applying the construction to the cosine and sine components separately gives the same shear on each real oscillator. If real-linear mixing of those two spatial components is allowed, use vectors \(A,B\in\mathbb R^2\). The preserved pairing is \(A\cdot\widetilde B-B\cdot\widetilde A\). The general real-linear symplectic transfer preserving \(B\) then has \(A_-=A_++S B_+\) for a real symmetric matrix \(S\), by block-matrix preservation of that pairing. Any translation-invariant such transfer has \(S=\gamma I\). These statements concern the chosen oriented normal form on the two sides.

Complex analytic continuation of \(\log\xi\) through argument \(+\pi\) or \(-\pi\) adds an imaginary constant \(\pm i\pi\) to the leading logarithm on the other side. This factor rule maps real logarithmic amplitudes to complex regular shifts of size \(\pm i\pi B/a_c^2\). It does not produce a real symplectic transfer (6) for general real input.

## Obstruction to reconstruction from regular traces

For a fixed nonzero longitudinal pair of real spatial modes, the full solution space has four real coordinates \((\operatorname{Re}A,\operatorname{Im}A,\operatorname{Re}B,\operatorname{Im}B)\). Its physical symplectic form, from the densitized normal derivatives in this orientation, is the real form induced by (3), with the two planes having nonzero opposite symplectic signs. In a normalized real cosine and sine basis each plane has symplectic area magnitude \(2a_c^2|k|\). Thus the regular-only trace space \(B=0\) is a symplectic plane, and its projection \(v\mapsto A\) drops the other nondegenerate plane.

A full linear symplectic reconstruction from regular-only traces would have to invert this projection on the full branch space. This cannot hold since every nonzero oscillatory input lies in its kernel. More generally a linear map from a two-real-dimensional trace plane has image of dimension at most two, so cannot surject onto the full four-real-dimensional branch space. Its pullback can at most represent the regular two-dimensional CCR algebra specified by that trace pairing. The oscillatory branch supplies a further conjugate pair with nonzero symplectic area, and is required for a full CCR-preserving inverse. The projection fails to preserve the full symplectic form on every mode space containing a nonzero oscillatory pair, since it kills both members of that pair with their nonzero pairing. This prevents a symplectic inverse of the actual regular-trace projection even on a space with infinitely many Fourier modes. At zero longitudinal frequency the single-real-profile regular trace line \(B=0\) has zero restricted symplectic form, whereas the full real branch plane has nonzero Wronskian pairing. The analogous obstruction is then already present at the level of nondegeneracy.

This also explains the distinction between the regular transmission choice and (4) or (6). Those full transfers preserve the complete branch coordinates, with an unfixed phase or shear. A rule which discards the extra branch cannot preserve the full canonical commutators. Here CCR preservation refers to the linear symplectic form giving the commutators of the corresponding linear observables.

These are exact distributional and algebraic flux statements for the specified continuous extension. The \(\xi<0\) slices have timelike longitudinal tangent because \(F=\xi<0\), so the matched normal flux gives algebraic transmission data across the characteristic surface. A causal initial-value evolution, a full quantum state on the extended metric, and stress-energy transmission have distinct requirements. In particular the previously established divergent null stress of the continuous nonzero-frequency branch remains present in these distributional solutions. [Regular scalar null stress](https://github.com/the-omega-institute/trureturing-experiments/blob/c951441b17bc68a233757e6d8d7dca58645111da/experiments/quantum-geometry/radiation-null-horizon-scalar-flux/README.md)

## Replay

The standard-library companion pins the scalar-flux source, checks the full normalized regular and oscillatory Frobenius coefficients on both sides, and verifies the complex current cancellation, logarithmic Wronskian and transfer criteria. It checks 64 Frobenius and flux fixtures, 54 explicit logarithmic fixtures and 40 transfer fixtures, together with the nonunit-modulus analytic-continuation factors and the discarded canonical pairing. The distributional classification follows from (1) and the analytic one-sided limits above.

~~~sh
python3 -B ch39-radiation-null-horizon-scalar-matching.py
~~~

Use the optional `--source` argument for the pinned scalar-flux manuscript when it is outside the sibling layout.
