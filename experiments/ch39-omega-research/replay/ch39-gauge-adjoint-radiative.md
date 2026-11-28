# Radial curvature from the split adjoint vector tower

On the Standard Model breaking ray $\Sigma=\varphi\operatorname{diag}(-2,-2,-2,3,3)$ set $x=\varphi^2$ and $x_*=v^2$, with $v=2\times10^{15}$ GeV. Use the classically flat tree potential $\operatorname{tr}\Sigma^4-7(\operatorname{tr}\Sigma^2)^2/30$. The trace-ratio inequality makes this potential nonnegative and the octet and triplet tree masses along the ray are $10x$ and $40x$ in squared units. These are the charged scalar masses of the gauge test at $x_*$. The neutral radial mode is flat at tree level. Fix $g_U^2=4\pi/C$ at each matched crossing and keep it constant when differentiating the background. [Charged scalar mass spectrum and crossing inputs](ch39-gauge-adjoint-scalars.md)

Use the following explicit one-loop potential restricted to this ray, up to an additive constant:
$$
 U(x)=b_1x+b_2x^2+\sum_i\frac{n_i}{64\pi^2}
 (\delta_i+a_i x)^2\left[\log\frac{\delta_i+a_i x}{Q^2}-c_i\right].
$$
For each of the nineteen split vector levels take $n_i=36$ from twelve real broken generators with three massive polarizations each, $a_i=25g_U^2$, and $\delta_i=(76\kappa h_{5i})^2$. The eight real octet and three real triplet modes have $\delta_i=0$, $a_i=10,40$ and $n_i=8,3$, respectively. This is a specified bosonic one-loop radial model, with the remaining tower masses held fixed. The two finite counterterms impose $U'(0)=U'(x_*)=0$ separately for each spectrum and fitted coupling. The prime denotes $d/dx$. These conditions choose the renormalized mass at the origin and the scale of the stationary vacuum.

The third derivative is scheme independent within these polynomial subtractions:
$$
 U'''(x)=\sum_i\frac{n_i a_i^3}{32\pi^2(\delta_i+a_i x)}>0,\qquad x>0.
$$
Hence $U'$ is strictly convex, continuous at zero, negative between its two zeros and positive beyond $x_*$. Consequently $x_*$ is the unique radial minimum on $[0,\infty)$. Integration by parts gives
$$
 U''(x_*)=\frac1{x_*}\int_0^{x_*}tU'''(t)\,dt,\qquad
 U(0)-U(x_*)=\frac12\int_0^{x_*}t(x_*-t)U'''(t)\,dt .
$$
The endpoint terms exist since $t\log t$ tends to zero. For $y_i=\delta_i/(a_i x_*)$ define
$$
 f(y)=1-y\log(1+1/y),\qquad
 h(y)=\tfrac12+y-y(1+y)\log(1+1/y),
$$
with $f(0)=1$ and $h(0)=1/2$. Their respective integral forms on $[0,1]$ have integrands $u/(y+u)$ and $u(1-u)/(y+u)$. The canonical radial field is $\sqrt{60}\,\varphi$. The potential curvature in that field and the vacuum energy difference obey
$$
 \frac{m_{\mathrm{rad}}^2}{v^2}=\frac{\sum_i n_i a_i^2 f(y_i)}{480\pi^2},
 \qquad
 \frac{U(0)-U(x_*)}{v^4}=\frac{\sum_i n_i a_i^2 h(y_i)}{64\pi^2}.
$$

Across the fourteen spectra and the full certified crossing range $36.34<C<37.26$, the sum of $f(y_j)$ over the nineteen vector levels lies between $4.72$ and $4.82$. The split masses thus enter with quite different weights. Monotonicity of the integral kernels and interval evaluation give
$$
 1.933<m_{\mathrm{rad}}/v<1.980,\qquad
 0.6657<m_{\mathrm{rad}}/M_X<0.6733,\qquad
 12.97<[U(0)-U(x_*)]/v^4<13.57 .
$$
For the vector-mass ratio, differentiating its square with respect to $a=25g_U^2$ reduces the sign check to $36\sum_j f(y_j)>5600/a^2$, sufficient since each vector weight increases with $a$. The replay checks this throughout the coupling enclosure. These bounds use the curvature of the chosen one-loop potential and a difference of vacuum energies. A pole mass, a transverse one-loop minimum and the absolute cosmological constant require additional information. The two imposed renormalization conditions leave the selected value of $v$ as input. [Fourteen interval certificates](ch39-gauge-adjoint-radiative.py) · [Coleman and Weinberg, Phys. Rev. D 7, 1888](https://doi.org/10.1103/PhysRevD.7.1888)
