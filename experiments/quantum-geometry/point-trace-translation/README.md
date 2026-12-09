# Point localization of Gaussian trace translations

A mollified point mass leaves every bounded set of the Cameron–Martin space used by the projected marked trace constraints. Its exact norm growth determines the weak limits of all scalar rescalings of its translations. The only strong Weyl limit is the identity, reached when the rescaled Cameron–Martin norm tends to zero. The same limits hold for the momenta conjugated by the common transverse generator. [Research issue #2125](https://github.com/the-omega-institute/trureturing-experiments/issues/2125) · [Projected trace translation representation](https://github.com/the-omega-institute/trureturing-experiments/pull/2105)

## Norm of a mollified point profile

Use the \(2\pi\)-torus with normalized Haar measure and the real orthonormal Fourier coordinates. Give their independent Gaussian amplitudes the widths \(\sigma_k=\langle k\rangle^{-s}\) with \(s>4\). The coordinate profile then almost surely has one absolutely summable Fourier derivative. Smooth real spatial directions belong to the Cameron–Martin space, whose norm on a real profile \(v\) is
\[
 \|v\|_{\rm CM}^2=\sum_{k\in\mathbb Z^3}
          (1+|k|^2)^s|\widehat v(k)|^2 .
\]
Each nonzero real sine–cosine pair contributes the two corresponding complex Fourier coefficients. The factor of two is therefore already included in the full lattice sum. [Gaussian translations and their density](https://doi.org/10.2307/1969276)

Take a nonnegative smooth compactly supported \(\eta\) on \(\mathbb R^3\) with \(\int\eta=1\). Its Fourier transform convention is \(\widehat\eta(\xi)=\int e^{-i\xi\cdot x}\eta(x)\,dx\). Periodize the rescaled mollifier about a fixed point \(x\), using the Haar density for the resulting unit mass \(v_\epsilon\). Then
\[
 \widehat v_\epsilon(k)=e^{-ik\cdot x}\widehat\eta(\epsilon k),\qquad
 \lim_{\epsilon\downarrow0}\epsilon^{2s+3}\|v_\epsilon\|_{\rm CM}^2
   =K_s(\eta)=\int_{\mathbb R^3}
          |\xi|^{2s}|\widehat\eta(\xi)|^2\,d\xi>0 .
\]
The limit is a Riemann sum with mesh \(\epsilon\). On compact sets its integrand \((\epsilon^2+|\xi|^2)^s|\widehat\eta(\xi)|^2\) converges uniformly. The rapid decay of the Fourier transform gives a uniform tail bound by shells. The integral is positive because \(\widehat\eta(0)=1\) and the transform is continuous. Every fixed finite set of Fourier components of \(v_\epsilon\) stays bounded, even as the full norm diverges.

The ideal point mass itself has Fourier coefficients of modulus one. Its shift takes the space of profiles with one absolutely summable Fourier derivative to a disjoint translate of that space. The Gaussian and its point-shifted law are therefore mutually singular. At any fixed \(\epsilon>0\), the mollifier profile is smooth and defines a Cameron–Martin translation.

## Weyl and strong resolvent limits

Write \(T_w\) for the unitary translation by a real Cameron–Martin direction. Its vacuum amplitude is \(\langle 1,T_w1\rangle=e^{-\|w\|_{\rm CM}^2/8}\). For two cylindrical vectors depending on a finite coordinate set \(I\), their translation matrix element factors into the finite-coordinate matrix element times
\[
 \exp(-\|w_{I^c}\|_{\rm CM}^2/8).
\]
This follows by integrating the Gaussian half-density ratio over the untouched coordinates. The factor and the following limits also hold after taking the tensor product with the transverse Fock space.

Let \(w_\epsilon=a_\epsilon v_\epsilon\) for any real scalar rescaling \(a_\epsilon\), and suppose \(\|w_\epsilon\|_{\rm CM}\to L\in[0,\infty]\). If \(L<\infty\), \(a_\epsilon\to0\), so every finite-coordinate translation tends strongly to the identity. The tail norm tends to \(L\), giving the weak operator limit \(e^{-L^2/8}I\). If \(L=\infty\), the tail norm diverges for every fixed \(I\), giving the zero weak operator limit. The unitary norm bound extends both claims from cylindrical vectors to all vectors. Conversely, existence of the weak limit forces convergence of the extended norm since the vacuum amplitude is its strictly decreasing continuous function. A strong limit exists exactly for \(L=0\). In that case convergence to the identity follows from the Gaussian norm formula and density of cylinders. For \(L>0\) the vacuum norm remains one although the limit has strictly smaller norm.

For \(P_\epsilon=P(w_\epsilon)\) use \(e^{itP_\epsilon}=T_{t w_\epsilon}\). If \(0<L<\infty\), the groups converge weakly at fixed time to the characteristic function of a centered real Gaussian \(X_L\) with variance \(L^2/4\), times the identity. For nonreal \(z\) the Laplace transform of the unitary group then gives the weak resolvent limit \(\mathbb E[(X_L-z)^{-1}]I\). The squared norm of the resolvent on a fixed vector tends to \(\mathbb E[|X_L-z|^{-2}]\) times the squared vector norm, by the imaginary-part identity for the resolvent. Because the Gaussian is nondegenerate, strict Cauchy–Schwarz rules out a strong resolvent limit. For \(L=\infty\), the same Laplace transform gives the zero weak resolvent limit and the imaginary-part identity upgrades it to strong convergence to the zero operator. A resolvent of a densely defined self-adjoint operator is injective, so this limit expresses escape of spectral mass. When \(L=0\) the self-adjoint strong resolvent limit is the zero momentum operator.

At a fixed conjugation parameter the projected constraint family is \(U P(w)U^*\) for one unitary \(U\) independent of the test profile. All these statements therefore pass to that family. In particular the natural critical rescaling \(a_\epsilon=\epsilon^{s+3/2}\) produces the weak Weyl limit \(e^{-K_s(\eta)t^2/8}I\) at each parameter \(t\). These scalar operators fail the translation group law. [Common generator and conjugated Weyl translations](https://github.com/the-omega-institute/trureturing-experiments/pull/2105) · [Construction for all \(s>4\)](https://github.com/the-omega-institute/trureturing-experiments/pull/2122)

## Replay

    python3 -B ch39-point-trace-translation.py

The replay checks the lattice norm power and the subcritical, critical, and supercritical vacuum amplitudes for an analytic periodized Gaussian mollifier. That replay uses its rapidly decreasing Fourier transform directly. The continuum statement above also covers the compactly supported mollifiers.
