# A strictly timelike Wick response at finite pulse strengths

Use the spatially flat radiation conformal metric, the massless minimally coupled scalar, and the incoming conformal vacuum. Fix the two nonnegative compact smooth potentials of the separated null-chain experiment. Write \(X_0=(4,0)\), \(Y_0=(3,e_1)\) and \(Z_0=(2,e_1+e_2)\). The later potential \(V\) is positive near \(Y_0\) and the earlier potential \(W\) is positive near \(Z_0\). Their supports are strictly ordered in time. A small observation neighborhood \(O\) of \(X_0\) is strictly to the timelike future of every point in \(\operatorname{supp}W\), and the two potentials vanish on \(O\). Then there is a fixed \(\epsilon>0\) such that the normalized Wick square \(J=a^2\langle\phi^2\rangle_{\rm ren}\) satisfies
\[
 \partial_\mu J_{\lambda,\mu}(X_0)<0
 \qquad (0<\lambda\le\epsilon,\;0\le\mu\le\epsilon).
\]
Here \(\lambda\) multiplies the later pulse and \(\mu\) multiplies the earlier one. With \(\lambda=0\), the entire normalized Wick square on \(O\) agrees exactly with its unperturbed value for small \(\mu\). The earlier source is supported strictly inside the observation point's past light cone. [Separated null chain and conformal metric realization](https://github.com/the-omega-institute/trureturing-experiments/blob/26c6f0facf23e0a9b5db677c66e937ede11b00c5/experiments/quantum-geometry/radiation-timelike-wick-variation/README.md)

## Retarded response inside the cone

Set \(P_0=\partial_t^2-\Delta\), \(U=\lambda V+\mu W\), and \(P_U=P_0-U\). The conformal factors solve \(P_0a=Ua\) with incoming data \(a=At\) before the pulses. They are uniformly positive on the chosen finite slab for small \(|\lambda|,|\mu|\), by the bounded retarded integral of \(P_0\) and the incoming positive lower bound. Thus \(\phi=\chi/a\) on the prescribed conformal metric and \(P_U\chi=0\). Denote its retarded kernel by \(G_U\) and the flat kernel by \(G_0\). Products of retarded kernels here integrate against the flat conformal spacetime volume.

For \(U\ge0\), every term in the retarded Dyson series \(\sum_{j\ge0}(G_0 U)^jG_0\) is a positive measure. It is bounded term by term by \(\|U\|_\infty^j G_0^{*(j+1)}\). In four spacetime dimensions the first convolution is the null-cone measure \(\delta(t-|x|)/(4\pi|x|)\). For \(j\ge1\), with \(s=t^2-|x|^2\), the \((j+1)\)-fold convolution has density
\[
 G_0^{*(j+1)}(t,x)=\frac{\mathbf1_{t\ge |x|}\,s^{j-1}}{8\pi\,4^{j-1}j!(j-1)!}.
\]
The first density follows from integrating two cone measures. The higher coefficients follow from applying \(P_0\) to the displayed cone functions, or from the flat Riesz distributions. In particular, \(P_0 s^r=4r(r+1)s^{r-1}\) in four dimensions, and the cone function for \(r=0\) differentiates to \(G_0\) with the coefficient \(1/(8\pi)\). The positive bounds give a convergent measure series on every compact time slab, including convergence of the higher terms as locally bounded densities. The series solves the retarded inverse equation by termwise convolution. Zero-incoming uniqueness identifies it with \(G_U\). It follows that \(G_U\ge\lambda G_0 V G_0\) as distributions for \(\lambda,\mu\ge0\). [Flat Riesz kernels and Cauchy uniqueness](https://arxiv.org/abs/0806.1036)

The lower kernel is positive on a nonempty open subset of \(\{X_0\}\times\{W>0\}\). For separated timelike endpoints \(X,Z\), put \(T=X^0-Z^0\) and \(r=|\mathbf X-\mathbf Z|>0\). Set \(r_1=|\mathbf Y-\mathbf Z|\), \(r_2=|\mathbf X-\mathbf Y|\), \(R=r_1+r_2\), and \(S=r_1-r_2\). In ellipsoidal coordinates the spatial measure is \((r_1r_2/(2r))dR\,dS\,d\varphi\). The two flat Green kernels set \(R=T\) and \(Y^0=Z^0+(T+S)/2\), so
\[
 (G_0 V G_0)(X,Z)=\frac{1}{32\pi^2 r}
  \int_{-r}^r\!\int_0^{2\pi}V\bigl(Z^0+(T+S)/2,\mathbf Y(T,S,\varphi)\bigr)\,d\varphi\,dS .
\]
At the given null chain \(Y_0\) lies on this nondegenerate ellipsoid with \(|S|<r<T\). The positive patch of the integrand persists as \(Z\) varies in a small open neighborhood of \(Z_0\). The formula gives a smooth lower kernel on those strict timelike boxes.

## The joint smooth two-point kernel on these boxes

Let \(w_U\) be the two-point function of the conformal field evolved from the flat vacuum. To control its sign uniformly in the pulse strengths, consider the incoming spatial Fourier mode of frequency \(k=\rho\theta\), \(\rho\ge1\), \(|\theta|=1\). For arbitrary \(N\ge1\) solve it in the form
\[
 u_k(t,x)= e^{i\rho(\theta\cdot x-t)}\sum_{j=0}^N\rho^{-j} a_j(t,x,\theta)+r_N,
 \qquad a_0=1 .
\]
The higher amplitudes have zero incoming value and satisfy the transport equations
\[
 2i(\partial_t+\theta\cdot\nabla)a_{j+1}=P_Ua_j .
\]
This cancels the terms through order \(\rho^{-N+1}\), leaving the residual \(\rho^{-N}e^{i\rho(\theta\cdot x-t)}P_U a_N\). Each amplitude with \(j\ge1\) is smooth in the endpoint, direction and pulse strengths by transport along straight lines. It is supported on a uniformly bounded spatial set on the slab. Indeed the first source is \(-U\), and support at each later step stays in the finite future propagation region of the potential supports. The spatial and time derivatives of the residual cost at most one factor of \(\rho\) each. The exact correction \(r_N\) solves the forced hyperbolic equation with zero incoming data. For any finite number of endpoint and parameter derivatives, the corresponding energy estimates followed by Sobolev embedding give \(r_N=O(\rho^{-N+C})\) with finite \(C\) independent of \(N\) and locally uniform in the parameters and direction. To see the parameter estimate, differentiate the equation successively. Each new source is a derivative of the residual or a derivative of the zeroth-order coefficient times an earlier derivative of \(r_N\), so induction at the same finite spatial regularity preserves the inverse power. Differentiating in time uses the equation and only a fixed number of additional source derivatives. The opposite frequency modes follow by conjugation. The same energy argument for the mode minus its incoming plane wave gives bounded derivatives at \(0\le\rho\le1\), since the forcing there is a compact smooth potential times a bounded plane wave. [Smooth Cauchy solution map and energy estimates](https://arxiv.org/abs/0806.1036)

The flat incoming vacuum gives the mode representation with measure \(\hbar\,d^3k/[(2\pi)^3,2|k|]\). On closed strict timelike boxes \((X,Z)\) surrounding \((X_0,\operatorname{supp}W)\), its high-frequency phase in the two mode slots has radial derivative \(\theta\cdot(\mathbf X-\mathbf Z)-(X^0-Z^0)\), whose absolute value has a fixed positive lower bound. Use an Abel factor \(e^{-h\rho}\), \(h>0\), and a smooth low-frequency cutoff to define the oscillatory integral. After any fixed finite number of endpoint and parameter derivatives, take \(N\) large enough that every remainder term is absolutely integrable with the radial measure \(\rho\,d\rho\). Each of the finitely many transport-amplitude terms is a power of \(\rho\) times the cutoff and a smooth coefficient independent of \(\rho\). Integration by parts in \(\rho\) against the nonzero phase gives a smooth Abel limit on the boxes, uniformly on compact parameter neighborhoods. This follows equivalently from the smoothness away from zero of the Fourier transform of each cutoff power, with its derivatives obtained by adding powers of \(\rho\). The low-frequency measure is integrable. The Abel regularizations converge to the vacuum-evolved distribution by continuity of the Cauchy propagator on test data, or by the same expansion in distributions. Thus \(w_U\) is jointly smooth in the two arguments and the two pulse strengths on these boxes. Its symmetrization \(w_U^{\rm sym}=w_U+w_U^{\rm T}\) stays uniformly negative there for small \(|\lambda|,|\mu|\), because the flat value is \(-\hbar/[2\pi^2((X^0-Z^0)^2-|\mathbf X-\mathbf Z|^2)]\). On this strictly future-ordered product the causal commutator gives \(G_U\) as a constant multiple of the antisymmetric part of \(w_U\), so \(G_U\) is smooth there as well. The positive distribution inequality for the retarded kernel therefore holds pointwise there.

## Differentiate the exact Wick reading

The first derivative in \(\mu\) of an exact mode obeys \(P_U\partial_\mu\chi=W\chi\) with zero incoming data. On \(O\times O\), differentiating the two-point distribution consequently gives the kernel with one factor \(G_U W\) inserted in each slot and summed. The derivative is jointly smooth on this product. Indeed every \(Z\) in the integral lies in the earlier compact support, and both \(G_U(X,Z)\) and \(w_U(Z,X')\) are smooth on the strict timelike boxes just proved. This also justifies taking coincidence after the derivative. On \(O\) the curvature is \(R_g=6a^{-3}P_0a=0\), so the local equation agrees there with the conformally coupled equation. The normalized Wick square consequently has the same coincident local subtraction as the conformal flat vacuum, up to a curvature term that vanishes. Integrating the smooth two-point derivative over the amplitude interval gives the smooth difference on \(O\times O\), with the same subtraction in \(J\). Thus
\[
 \partial_\mu J_{\lambda,\mu}(X_0)
 =\int G_U(X_0,Z)W(Z)w_U^{\rm sym}(X_0,Z)\,dZ .
\]
The sign is strict for \(\lambda>0\) and \(\mu\ge0\) in the chosen small rectangle. The integrand is nonpositive throughout the earlier support, and the lower ellipsoid kernel supplies a nonempty open patch with both Green kernel and \(W\) strictly positive. [Conformal coincidence and curvature subtraction, Lemma 2.5](https://arxiv.org/pdf/0806.0803#page=9)

When \(\lambda=0\) the exact field obeys \(\chi=\chi_0+\mu G_0 W\chi\). The last insertion is separated strictly inside the past cone, so \(G_0 W\) has zero kernel into \(O\) and both observation slots equal their incoming vacuum values there. Equivalently the exact earlier-only two-point distribution equals the conformal vacuum on \(O\times O\). The same local subtraction then makes \(J_{0,\mu}=J_{0,0}\) there. This uses the conformal vacuum and prescribed conformal metric trials.

## Replay

Run `python3 -B ch39-radiation-finite-timelike-wick.py`. The companion checks the Riesz coefficients and a positive-volume ellipsoid fixture. It also tests the exact differentiated two-point observation in an ordered finite causal model. Supply the pinned mixed second-response README if the adjacent copy has changed.
