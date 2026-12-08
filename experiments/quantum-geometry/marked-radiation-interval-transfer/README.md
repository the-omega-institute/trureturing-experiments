# The endpoint-fixed planar radiation transition

In the planar marked ADM radiation model, the same-direction one-to-two transition has a nonzero first derivative in the cubic coupling on every positive-length interval at positive volume. The transition uses fixed endpoint occupation readouts in the specified linear curvature chart. A time-dependent cubic coordinate change preserves it when the endpoint vectors transform with the chart. [Research issue #2186](https://github.com/the-omega-institute/trureturing-experiments/issues/2186) · [Marked cubic trace-row calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/2185)

## A finite observable

Take the marked, irrotational planar scalar sector with homogeneous log-volume clock and fixed rest law \(\rho(n)=C_{\rm mat} n^{4/3}\). Use conformal time \(t=\eta-\eta_{\rm B}>0\), \(a=a_{\rm rad}t\), \({\cal H}=1/t\), and \(c=1/\sqrt3\). The fixed linear curvature chart gives the free oscillator energies \(\omega_j=c|j|\). For positive axial integers \(p,q\), set \(k=p+q\). Let \(u=|k\rangle\) and \(v=|p,q\rangle\) be normalized occupation states, with the usual \(1/\sqrt{2!}\) factor in the repeated mode state.

Take a finite occupation projection commuting with \(H_0\) and containing \(u,v\). In this finite space use \(H_\lambda(t)=H_0+\lambda H_3(t)\), where \(H_3\) is the projected Wick-ordered cubic of the marked chart. Define the interaction-picture propagator by conjugating the two ends of \(U_\lambda(t_1,t_0)\) with \(e^{iH_0t_1}\) and \(e^{-iH_0t_0}\). Differentiating its finite-dimensional evolution at \(\lambda=0\) gives an integral of the free interaction-picture matrix element. The free phases cancel because \(\omega_k=\omega_p+\omega_q\). With \(A_{k;p,q}(t)\) the ordered coefficient of \(a_k^\dagger a_p a_q\), the result is
\[
 \left.\partial_\lambda\langle v,U_{\lambda,I}(t_1,t_0)u\rangle\right|_{\lambda=0}
 =-\frac{2i}{\sqrt{1+\delta_{pq}}}
       \int_{t_0}^{t_1}\overline{A_{k;p,q}(t)}\,dt .
\]
For distinct daughter modes there are two orderings. For a repeated mode there is one and the creation matrix element is \(\sqrt2\). The derivative depends only on these two projected occupation states. In this finite model the corresponding transition probability starts at order \(\lambda^2\), with coefficient equal to the squared modulus of the displayed derivative.

## Exact integral and nonvanishing

Put \(x=k^2-pq=p^2+pq+q^2>0\), \(I_j=\int_{t_0}^{t_1} t^jdt\), and \(I_{-1}=\log(t_1/t_0)\). The identity \(p^2q^2+k^2(p^2+q^2)=x^2\) combines the real terms in the cubic. With the constant \(L=(3M c a_{\rm rad})^{-1}\) of the curvature chart and the coordinate torus volume \({\cal V}\), write
\[
 P=\frac{M^2a_{\rm rad}^2L^3}{4c^2\sqrt{2{\cal V}}\sqrt{\omega_k\omega_p\omega_q}}>0.
\]
The four instantaneous terms integrate to
\[
 \int_{t_0}^{t_1}A_{k;p,q}(t)\,dt
 =P\left[
 c^2x(4I_{-1}-5c^2x I_1)
 +\frac{3i}{2}c^3kpq(I_0-x I_2)\right].
\]
If the imaginary part vanishes, \(x=I_0/I_2\). On a positive interval the functions \(t^{-1}\) and \(t^2\) have opposite monotonicity. Integrating their two-point differences gives \(I_{-1}I_2\ge I_0 I_1\). Therefore
\[
 4I_{-1}-5c^2 x I_1
 \ \ge\ (4-5/3)x I_1\ >0
 \quad\text{when }x=I_0/I_2.
\]
The two parts of the integral cannot vanish together. For the repeated daughter \(p=q=1\), \(t_0=1/\sqrt7\) and \(t_1=2/\sqrt7\) give \(I_2/I_0=1/3\), so the imaginary part vanishes exactly and the transfer is still nonzero. At fixed positive endpoints, scaling \(p,q\) together at a fixed positive ratio gives leading real and imaginary degrees \(5/2\) and \(7/2\), including the oscillator normalization. The imaginary leading coefficient is nonzero since \(I_2>0\).

## Transformation of the endpoints

Let \(K(t)\) be a differentiable Hermitian generator in the finite space and transform state vectors by \(V_\lambda(t)=e^{i\lambda K(t)}\). To first order the Hamiltonian changes by \(-\lambda(K'+i[H_0,K])\). In the free interaction picture the integrand changes by minus the derivative of \(K_I(t)=e^{iH_0t}K(t)e^{-iH_0t}\). Hence the propagator derivative gains \(i(K_I(t_1)-K_I(t_0))\). If the transformation is the identity at both endpoints this term is zero. More generally the exact propagated matrix element agrees when the endpoint occupation vectors transform by the endpoint unitaries. This follows directly from \(U^{V}_\lambda=V_\lambda(t_1)U_\lambda V_\lambda(t_0)^\dagger\).

The result identifies a finite-volume-time, first-order observable of the planar model with specified marked readouts. For each fixed triad the derivative stabilizes as soon as the projection contains the two states. The growth along varying high-momentum triads leaves open the domain and nonlinear evolution when the mode and occupation cutoffs are removed.

## Replay

    python3 -B ch39-marked-radiation-interval-transfer.py

The Python replay uses NumPy and SciPy. It builds the snapshot matrix entries from the ordered four-term expression, integrates them independently and differentiates a two-state finite propagation for \(1+1\), \(1+2\) and \(2+3\). The final centered differences have relative errors below \(6.3\times10^{-7}\). The repeated-mode interval verifies the imaginary cancellation exactly in rational rescaled time. The gauge checks verify both identity endpoint transformations and nontrivial endpoint state transport.
