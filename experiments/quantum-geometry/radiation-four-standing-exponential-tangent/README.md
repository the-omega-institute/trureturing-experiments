# Large-amplitude quantum limit along the four-standing critical rays

At a fixed phase-space offset from a large multiple of a four-standing critical direction, the exact trace energy has an exponential profile in one shape coordinate. With the fixed coherent-state rule, this profile determines the strong resolvent limit of the translated and rescaled quantum operators. The corresponding rescaled propagators converge strongly, with their adjoints, across the threshold interval. The limit is independent of the positive completion outside the exact cone, within the class with a global exponential upper bound and a uniform relative time bound.

## The limiting symbol

Use the fixed raw canonical chart of the exact-symbol crossing. Write \(z\) for its physical phase-space coordinate and \(z_*\) for a representative of one oriented critical ray. Take its first standing shape coefficient to have absolute value one. Let \(\theta_*\) be the reflection point where its normalized shape has its minimum. Put
\[
       \ell(z)=-u_z(\theta_*),\qquad \nu_*=\ell(z_*)>0 .
\]
Here \(\ell\) is a fixed real linear functional of the raw shape coordinates. It is independent of the reference scale. The strict first-harmonic derivative dominance keeps the same unique minimum for all directions in a sufficiently narrow cone. The uniform large-amplitude asymptotic of the exact trace gives
\[
        H_{\rm ex}(t,z)\,e^{-\ell(z)}\longrightarrow c(t)>0
\]
there as \(|z|\to\infty\), uniformly in the normalized shape and momentum on smaller cones and in \(t\) on the compact interval of the crossing. In the conformal clock \(c(t)\) is the fixed positive energy normalization times \(\sqrt{X(t)}\,\mathcal I\), where \(\mathcal I\) is the integral of the universal trace profile. Any strictly increasing smooth reparametrization multiplies it by the corresponding positive clock factor. [Exact trace energy asymptotic](https://github.com/the-omega-institute/trureturing-experiments/blob/f220415ac78849f9e463026904a826eb2ef9549b/experiments/quantum-geometry/radiation-four-standing-energy-asymptotic/README.md)

Let \(F_t\) be a positive completed symbol that equals \(H_{\rm ex}\) on a fixed cone about this oriented ray for all sufficiently large radii. Assume \(F_t(z)\le C e^{b|z|}\) globally on the compact time interval and \(|F_t-F_s|\le C|t-s|F_s\). The exact-symbol construction provides such a family on both sides of the threshold. [Completed exact-symbol crossing](https://github.com/the-omega-institute/trureturing-experiments/blob/3cb1bd582e7d147e1857047ec72d237c165127b8/experiments/quantum-geometry/radiation-four-standing-coherent-crossing/README.md) Set
\[
     F_{a,t}(w)=e^{-a\nu_*}F_t(az_*+w),\qquad a>0 .
\]
For bounded \(w\), the argument of \(F_t\) eventually lies in the exact cone. By the energy asymptotic and linearity of \(\ell\),
\[
              F_{a,t}(w)\longrightarrow c(t)e^{\ell(w)}
\]
uniformly on compact offsets and times. There is also a uniform integrable majorant after Gaussian testing. In a fixed range \(|w|\le\eta a\) with sufficiently small \(\eta>0\), the direction remains in a smaller cone and the energy asymptotic gives \(F_{a,t}(w)\le C e^{\ell(w)}\). Outside that range \(a\le |w|/\eta\), and the original global upper bound gives \(F_{a,t}(w)\le C e^{b(1+|z_*|/\eta)|w|}\), using \(e^{-a\nu_*}\le1\). Thus for all sufficiently large \(a\) the translated symbols have a common upper bound \(C e^{B|w|}\) with a fixed \(B\).

## Strong resolvent convergence

Let \(W(d)\) be the unitary Weyl translation with \(W(d)\varphi_w\) equal to \(\varphi_{w+d}\) up to a scalar phase. Write \(A_t\) for the positive self-adjoint operator of the coherent-state form of \(F_t\). Translation covariance of the coherent-state transform gives
\[
     A_{a,t}=e^{-a\nu_*}W(az_*)^* A_t W(az_*) ,
\]
the operator associated with \(F_{a,t}\). Indeed the equality holds for the closed positive forms, including equality of their translated domains. Write \(\mathcal C\) for the fixed coherent-state transform. Finite Hermite vectors belong to all these operator domains and to the domain of the operator of \(c(t)e^\ell\), because \(e^{B|w|}\mathcal C f(w)\) is square integrable there. For each such vector \(f\), dominated convergence of the squared integral gives
\[
     \sup_t\|A_{a,t}f-A_{\infty,t}f\|\longrightarrow0,
     \qquad A_{\infty,t}f=\mathcal C^*(c(t)e^\ell\,\mathcal C f).
\]
The Gaussian majorant and uniform compact convergence in time give the stated uniformity. [Positive coherent-state forms](https://github.com/the-omega-institute/trureturing-experiments/blob/7e7c1edb426995867cba57d9a6f3e72201f9710e/experiments/quantum-geometry/radiation-four-standing-positive-form/README.md)

Use an orthogonal symplectic rotation to send \(\ell\) to \(\kappa q_1\) with \(\kappa=\|\ell\|>0\) in the fixed oscillator units. Its metaplectic operator preserves the finite Hermite span and the coherent-state rule. Integrating the coherent-state form first in every momentum gives the position multiplication weight. The three unused position Gaussian integrals equal one, and the remaining kernel gives
\[
 \int_\mathbb R\frac{e^{-(x_1-q_1)^2}}{\sqrt\pi}e^{\kappa q_1}\,dq_1
       = e^{\kappa^2/4}e^{\kappa x_1}.
\]
The identity holds on the full form domain by Tonelli's theorem and Plancherel, since for each fixed Gaussian center the windowed position function is square integrable. Hence in this rotated representation the self-adjoint limit is multiplication by \(c(t)e^{\kappa^2/4} e^{\kappa x_1}\).

Finite Hermite vectors are an operator core for multiplication by \(e^{\kappa x_1}\). To see this, remove the common Hermite Gaussian and use the graph norm in the weighted space with density
\[
                   (1+e^{2\kappa x_1})e^{-|x|^2}\,dx .
\]
Polynomials are dense for this density. If a square-integrable function is orthogonal to all polynomials, multiply its complex conjugate by the density. The resulting integrable function has an entire Laplace transform in four complex variables by Gaussian integrability and Cauchy–Schwarz. Its derivatives at zero all vanish by orthogonality. The transform vanishes identically, and Fourier uniqueness makes the original function zero. Thus graph convergence on the finite Hermite span gives strong resolvent convergence for each fixed \(t\). Directly, apply the uniformly bounded resolvent of \(A_{a,t}\) to \((A_{\infty,t}-i)f\) for finite Hermite \(f\), use graph convergence there and then density of these vectors. The associated frozen unitary convergence is strong and uniform for evolution parameters in compact intervals by the spectral theorem.

## The quantum propagator limit

Let \(U_a(t,s)\) be the propagator of \(A_{a,t}\). In the original variables this is the translated evolution generated by \(e^{-a\nu_*}A_t\). The scalar normalization is part of this limit. The relative time estimate of the symbols is unchanged by translation and multiplication by a positive constant, with constants independent of \(a\). For any finite Hermite \(f\) the initial form energies of \(A_{a,s}\) are uniformly bounded by the exponential majorant. The estimate for piecewise frozen propagators therefore bounds the squared norm of their error from \(U_a(t,s)f\) by \(C_f\) times the time mesh, uniformly for all large \(a\) and both endpoints in the compact interval. The same holds for the limiting symbols. In applying the energy comparison here, the form norm can use the Hilbert norm plus the positive energy. The Hilbert norms of the step trajectories are preserved, and the comparison of energy values uses only the relative time bound. No lower coercivity uniform in \(a\) is required.

Keep a fixed finite time mesh and apply the strong resolvent limit at each sampled reading. Strong convergence of the corresponding finite unitary products is uniform in both endpoints, since each varying step has a compact range of duration and each limiting intermediate vector ranges over a compact Hilbert set. Then refine the mesh using the uniform energy estimate. Density and unitarity extend the result to all Hilbert inputs. Reversing the source and target gives the same uniform strong limit of the adjoints. The limit is explicit in the rotated chart:
\[
       U_\infty(t,s)
       =\exp\!\left[-i\,e^{\kappa^2/4}
                    \left(\int_s^t c(r)\,dr\right)e^{\kappa Q_1}\right],
\]
where \(Q_1\) denotes multiplication by \(x_1\). This limit describes a large-amplitude local scaling of the completed coherent-state dynamics. The completed finite-amplitude operators can depend on the completion, as witnessed by their different vacuum expectations.

## The original dynamics on short intervals

Write \(U(t,s)\) for the unitary propagator of the original completed operators. Fix an interior reading \(t_0\), and define \(\epsilon_a=e^{-a\nu_*}\). On every compact interval of \(\tau\),
\[
 W(az_*)^*U(t_0+\epsilon_a\tau,t_0)W(az_*)
     \longrightarrow \exp\!\left(-i\tau c(t_0)e^{\kappa^2/4}e^{\kappa Q_1}\right)
\]
strongly and uniformly, including adjoints. In the \(\tau\) variable the translated generator is the form of \(F_{a,t_0+\epsilon_a\tau}\). Its relative time Lipschitz constant is at most \(C\epsilon_a\). Thus the frozen-product estimate over any fixed compact \(\tau\)-interval gives a squared norm error at most \(C_f\epsilon_a\) on each finite Hermite input relative to the single autonomous step at \(t_0\). The same estimate holds for the inverses. Apply the frozen strong resolvent convergence from the preceding section and extend by density. This identifies an original-clock observable consequence of the exponential energy scale.

## Replay

The standard-library replay checks the Gaussian completion of the square, exact translated shape factors and additivity of the phase time. It also tests one-dimensional Gaussian smoothing of the normalized exponential by quadrature. The form and graph arguments above establish the operator limits.

`python3 ch39-radiation-four-standing-exponential-tangent.py`
