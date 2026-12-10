# Frozen coherent-state quantization of the exact four-standing energy

On each fixed slice near the first four-standing threshold, the positive energy obtained from the exact planar viscosity trace admits a nonnegative self-adjoint coherent-state quantization after a positive completion outside its known classical domain. It can agree with the exact energy on a neighborhood of the homogeneous state and on smaller open cones about all four escape directions. Bounded radial symbol cutoffs converge in the strong resolvent sense. Changing the completion elsewhere changes the frozen operator and can change even its vacuum expectation.

## Completing the positive classical symbol

Use the canonical four-mode phase space \(\mathbb R^8\) and fix a reading in the interval of the exact ray comparison. Write \(H_{\rm ex}(z)\) for the positive multiple of \(\int y(\theta;z)\,d\theta\) that gives the conformal energy of the negative trace. This is a continuous positive function near the homogeneous reference and in open cones at sufficiently large radii about the four oriented rays. It satisfies there an upper bound of the form
\[
                      H_{\rm ex}(z)\le C e^{b|z|}.
\]
For the cone bound, a constant subsolution for the momentum primitive is its minimum minus the square root of \(9+\max(0,\sup V)\), where \(V\) is the exact curvature potential. Comparison bounds the trace magnitude by this square root plus the oscillation of the primitive. The amplitude satisfies \(a\asymp|z|\) in those cones, the shape has \(|u|+|u'|\le Ca\), so the resulting bound is at most \(C(1+a^2)e^{Ca}\). The bound on the bounded homogeneous neighborhood follows by continuity. On the cones the integrated trace also has the proved positive exponential lower bound. [Exact energy and open ray cones](https://github.com/the-omega-institute/trureturing-experiments/blob/6cf9c5135fd30f32e01c6f8548736795c78cb42a/experiments/quantum-geometry/radiation-four-standing-nontempered/README.md) · [Near-reference exact chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2131)

Take smooth cutoffs in a smaller reference neighborhood and in four narrower cones above a slightly larger radial threshold. They equal one on the subdomains where exact agreement is required and vanish before the boundary of the known classical domain. The cones and the bounded neighborhood may be taken disjoint. Let \(\chi\) be their sum, with \(0\le\chi\le1\). A positive continuous completion is
\[
               F(z)=\chi(z)H_{\rm ex}(z)+(1-\chi(z)).
\]
The first term is extended by zero away from the support of \(\chi\). The same exponential upper bound holds globally after adjustment of constants. The classical cutoff can be chosen to leave an open ball in the complementary region.

## The closed positive form

Use unit oscillator coherent states \(\varphi_z\) in \(L^2(\mathbb R^4)\) and put \(\mathcal C f(z)=\langle\varphi_z,f\rangle\). With the measure \(d\mu(z)=(2\pi)^{-4}dz\), \(\mathcal C\) is an isometry. The convention is \(|\langle\varphi_z,\varphi_{z_0}\rangle|^2=\exp(-|z-z_0|^2/2)\). Define the form
\[
 q_F[f]=\|\sqrt F\,\mathcal C f\|_{L^2(d\mu)}^2,\qquad
 D(q_F)=\{f:\sqrt F\,\mathcal C f\in L^2(d\mu)\}.
\]
The closedness of multiplication by \(\sqrt F\) and boundedness of \(\mathcal C\) make \(\sqrt F\,\mathcal C\) a closed operator. The finite Hermite span lies in its domain because each Hermite coherent-state coefficient is a polynomial times the Gaussian \(e^{-|z|^2/4}\) in absolute value. Thus the form is dense and closed and defines its unique nonnegative self-adjoint representative \(A_F\). In fact for every vector in the finite Hermite span, and for every individual coherent vector, \(F\mathcal C f\in L^2(d\mu)\). On these vectors the operator is \(A_F f=\mathcal C^*(F\mathcal C f)\) by the defining form identity. In particular the Gaussian expectation at the center \(z_0\) is
\[
          \langle\varphi_{z_0},A_F\varphi_{z_0}\rangle
                 =\int F(z)e^{-|z-z_0|^2/2}\,d\mu(z).
\]
Along smaller cones this expectation still has a positive exponential lower bound. To obtain it integrate over a fixed-radius ball about \(z_0\), lying entirely in the agreeing cone for large \(|z_0|\). The normalized amplitude differs from the center amplitude there by a bounded amount. The formula defines the coherent-state ordering even when the exact energy has no tempered Weyl extension. [Coherent-state anti-Wick quantization](https://www.math.u-bordeaux.fr/~vbruneau/bookBR_V1_2307.pdf#page=78)

For \(R\ge1\), let \(\theta_R(z)\) be a smooth radial cutoff equal to one on \(|z|\le R\), zero on \(|z|\ge2R\), increasing in \(R\). Then \(\mathcal C^* M_{\theta_R F}\mathcal C\) is a bounded positive operator. Its dense forms increase pointwise to the displayed form, with domain of finite limit exactly \(D(q_F)\) by monotone convergence. The monotone convergence theorem for closed forms gives its strong resolvent convergence to \(A_F\). This assertion uses radial cutoffs of the symbol. [Monotone convergence of positive forms](https://doi.org/10.1016/0022-1236(78)90094-0)

## Dependence on the completion

Take a nonnegative nonzero smooth function \(G\) compactly supported in the open ball where the completion is free. The input symbols \(F\) and \(F+G\) agree with each other and with the exact energy on the prescribed reference neighborhood and ray cones. Their closed forms have the same domain, since their difference is bounded on Hilbert space. The bounded form perturbation gives
\[
        A_{F+G}-A_F=\mathcal C^* M_G\mathcal C
\]
on the common operator domain. The difference is positive and trace class. Indeed it is the trace-norm integral of \(G(z)|\varphi_z\rangle\langle\varphi_z|\) against \(d\mu\), and its trace is \(\int G\,d\mu>0\). The vacuum expectation of the difference is \(\int G(z)e^{-|z|^2/2}\,d\mu(z)>0\). Thus even exact agreement of the classical symbols near homogeneous data and the escaping rays leaves frozen quantum predictions dependent on the completion. A time-dependent propagation theorem for the resulting exact-symbol forms and a choice of completion selected by the full spacetime model remain open.

## Replay

The companion checks the oscillator Gaussian moments in four modes for a Gaussian positive form and a compact radial perturbation. It checks the vacuum shift, finite trace and convergence of radial cutoff matrix elements at two radii. The closed-form and cutoff convergence arguments establish the operator assertions.

`python3 ch39-radiation-four-standing-positive-form.py`
