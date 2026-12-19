# State-dependent endpoint stress on the logarithmic FLRW background

Fix the flat compact FLRW metric from the inverse-logarithm calculation,
\[
 a(t)=a_0t^{1/2}L_t^\gamma e^{f(1/L_t)}A(t^\nu),\qquad
 L_t=\log(t_0/t),\qquad f(0)=0,\quad A(0)=1.
\]
The factors are smooth at zero as functions of their arguments, and \(\nu>0\). Use the same locally covariant renormalization convention for two fixed Hadamard states of the minimally coupled free scalar. For an observable write \(\Delta\) for state two minus state one. In the formulas involving spatial derivatives use \(\nabla^2=\sum_i\partial_i^2\).

## Endpoint Cauchy maps

Use the coordinate torus normalization of the inverse-logarithm calculation and define
\[
 T(t)=\int_{t_*}^{t}\frac{ds}{a(s)^3},\qquad
 \Pi=a^3\partial_t\phi,\qquad
 I(t)=\int_0^t a(s)T(s)\,ds .
\]
The smooth positive factors give \(T\sim -2a_0^{-3}t^{-1/2}L_t^{-3\gamma}\) and \(I\sim-2a_0^{-2}t L_t^{-2\gamma}\). For each Fourier mode, \(\Pi'=-a|k|^2\phi-a^3\mu^2\phi\). With \(\Omega^2=|k|^2/a^2+\mu^2\), the mode energy satisfies
\[
 \frac{d}{dt}\big(|\dot\phi|^2+\Omega^2|\phi|^2\big)
 \ge -6H\big(|\dot\phi|^2+\Omega^2|\phi|^2\big)
\]
on a small expanding interval. Hence the two real fundamental modes from unit field and canonical momentum data on a fixed slice satisfy \(|\Pi|\le C\langle k\rangle\) and \(|\phi|\le C\langle k\rangle(1+|T|)\). The derivative of \(\Pi\) is integrable at zero with a polynomial bound in \(k\), since \(a|T|=O(L_t^{-2\gamma})\). Therefore \(\Pi=B+O(tL_t^{-2\gamma})\), where the constant in the error has at most polynomial growth in \(k\). This bound is integrable against \(a^{-3}\,dt\), so \(\phi-TB\to A_0\). Substituting once more in the momentum equation gives
\[
 \Pi=B+ I(t)\nabla^2 B+O_{\rm poly(k)}(t^{3/2}L_t^\gamma),
 \qquad
 \phi=A_0+TB+O_{\rm poly(k)}(t^{1/2}L_t^{-5\gamma}).
\]
In the first remainder the constant term of \(\phi-TB\) integrates against \(a\) with the given order. The mass term from \(TB\) is \(O(t^2)\) in the integrated equation. These estimates also hold for a possible massless homogeneous mode, where \(\Pi\) is constant. The two real maps from regular Cauchy data to \((A_0,B)\) preserve their Wronskian. In fact the conserved canonical Wronskian is \(\phi_1\Pi_2-\Pi_1\phi_2\); the \(T B_1 B_2\) terms cancel and \(T(\Pi-B)=o(1)\). Thus all finite real endpoint data on any finite collection of modes can be realized by smooth solutions.

## Stress difference and cancellation

The smooth difference of the two Hadamard two-point functions has rapidly decaying double Fourier coefficients on the fixed slice, including its momentum blocks. This permits termwise use of the polynomial bounds in both variables, with any fixed number of spatial derivatives. Write \(C(x,x')=\Delta\langle B(x)B(x')\rangle_{\mathrm{sym}}\) for the resulting endpoint momentum difference kernel. The kernel convention includes full second moments, including coherent means. Let
\[
 D(x)=C(x,x),\quad M_{ij}(x)=\left.\partial_i\partial_{j'}C(x,x')\right|_{x'=x},
 \quad K(x)=\left.\nabla_x^2 C(x,x')\right|_{x'=x},\quad G(t)=T(t)^2/a(t)^2 .
\]
Symmetry implies \(K=\tfrac12\nabla^2 D-\operatorname{tr}M\). Local renormalization terms cancel in the difference, so the classical split stress formula and the mode estimates give, in the comoving orthonormal frame,
\[
 \begin{aligned}
 \Delta\rho &= \frac{D}{2a^6}+\frac{I}{a^6}K+\frac G2\operatorname{tr}M
                     +O_{C^r}(t^{-3/2}L_t^{-5\gamma}),\\
 \Delta T_{\hat i\hat j}
    &=\frac{D}{2a^6}\delta_{ij}+\frac{I}{a^6}K\delta_{ij}
      +G(M_{ij}-\tfrac12\delta_{ij}\operatorname{tr}M)
                     +O_{C^r}(t^{-3/2}L_t^{-5\gamma}).
 \end{aligned}
 \tag{1}
\]
Here \(r\) is any fixed nonnegative integer. The kinetic cross term is \(IK/a^6\), since the two momentum factors contribute equally. Products of the affine constant and \(T B\) in the spatial derivatives are bounded by \(a^{-2}|T|=O(t^{-3/2}L_t^{-5\gamma})\). The mass contribution \(O(T^2)\) and the square of the momentum correction are lower order. Keeping \(I\) exactly preserves inverse-logarithm corrections within this next time power. Since \(I/a^6\sim-G/2\), the next leading spatial coefficients simplify to
\[
 \Delta\rho-\frac{D}{2a^6}=G(\operatorname{tr}M-\nabla^2D/4)+o_{C^r}(G),
 \qquad
 \Delta T_{\hat i\hat j}-\frac{D\delta_{ij}}{2a^6}
    =G(M_{ij}-\delta_{ij}\nabla^2D/4)+o_{C^r}(G).
\]
For energy flux use the covariant component \(T_{\hat0\hat i}\). Its state difference is
\[
 \Delta T_{\hat0\hat i}
   =a^{-4}\big[(T/2)\partial_iD+S_i\big]+o_{C^r}(a^{-4}),
 \qquad
 S_i=\left.\partial_{i'}\Delta\langle B(x)A_0(x')\rangle_{\mathrm{sym}}\right|_{x'=x}.
\]
Indeed \(\Pi-B=O(tL_t^{-2\gamma})\) and \(\phi-TB-A_0=O(t^{1/2}L_t^{-5\gamma})\), so the next terms in the flux numerator tend to zero. All these formulas apply to inhomogeneous states.

Two homogeneous stiff charges can cancel the diagonal \(a^{-6}\) term pointwise precisely when \(D\) is constant and \(J_2^2-J_1^2=-D\), with nonnegative squared charges. If comparing only spatial averages, replace \(D\) in this criterion by its spatial average. Pointwise cancellation also removes the gradient of \(D\) from the leading flux. At the required \(\gamma=-1/720\), the ratio \(G/a^{-4}\sim4a_0^{-4} L_t^{-4\gamma}\) diverges. Thus a finite adjustment of conserved comoving radiation cannot cancel a nonzero next averaged energy coefficient \(\overline{\operatorname{tr}M}\), after the stiff adjustment. Spatial derivatives integrate to zero on the torus. The spatial mean of the three diagonal pressures has one third of this coefficient. The trace-free spatial part depends on the full tensor \(M\).

In particular, suppose two such states gave the same exact FLRW metric with the same gravitational couplings and possibly different conserved homogeneous stiff and radiation charges. Subtract their field equations at that fixed metric. The classical equations provide no flux. The \(a^{-6}\) balance first requires constant \(D\) with the indicated stiff shift. The remaining flux balance requires \(S_i=0\). At \(\gamma=-1/720\) the \(G\)-order spatial balance requires \(M_{ij}=0\) pointwise, because the remaining classical radiation term is \(o(G)\). These are necessary conditions on the state difference. They follow solely from equality of the two prescribed-metric sources.

## Coherent state witness

On a rectangular torus take a reference Hadamard state with zero one-point function. Use the Wronskian map above to define two real solutions with endpoint \(A_0=0\) and with \(B=b\cos(kx_1)\), \(B=b\sin(kx_1)\) for some allowed \(k\ne0\). The average of the two corresponding coherent states is Hadamard, since their two-point differences are smooth products of the classical fields. Its endpoint kernel relative to the reference is \(C(x,x')=(b^2/2)\cos(k(x_1-x_1'))\). Thus \(D=b^2/2\) is constant, while \(M_{11}=k^2b^2/2\) and the other \(M_{ij}\) vanish. A stiff-charge shift can cancel the complete leading diagonal term, provided the original charge is large enough. The next spatially averaged energy is positive, its longitudinal pressure has the same leading coefficient, and the two transverse coefficients vanish. This realizes the obstruction to absorbing state information into two homogeneous classical charges even at the level of stress means on the fixed geometry.

## Replay

The companion verifies the neighboring source and checks the mode transfer and coherent stress in the exactly soluble radiation metric. [Inverse-logarithm expansion](https://github.com/the-omega-institute/trureturing-experiments/blob/1caccab38a33138400243672bad1e60fc2749231/experiments/quantum-geometry/radiation-log-profile-response/README.md)

~~~sh
python3 -B ch39-radiation-log-endpoint-state-momentum.py
~~~
