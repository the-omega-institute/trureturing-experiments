# Reciprocal coherent quantization of the homogeneous areal Hamiltonian

On each fixed finite Fourier space of the logarithmic material areal chart, a bounded reciprocal of the exact positive classical Hamiltonian admits a coherent-state quantization. Inverting this bounded operator gives a nonnegative self-adjoint Hamiltonian, with a common closed form domain on a compact expanding time interval and unitary time-dependent propagation. If the Fourier space contains a nonzero mean-zero trigonometric polynomial, the frozen operator has compact resolvent even when the constant mode is also included. The constant-only model instead has its spectral bottom in the essential spectrum.

## The exact positive energy

Use the smooth fixed-rest-law homogeneous material area prescription, with reference scale \(a>0\) and conformal Hubble rate \(\mathcal H>0\). Write \(R=-W=R_*e^q\), \(P=Ru\), holding \(R_*>0\) fixed. These are the canonical logarithmic variables of the expanding trace branch. Restrict \(q,P\) to the same finite-dimensional real space of trigonometric polynomials with an orthonormal real basis on the material circle. Let \(z\) consist of their coefficient vectors. The induced volume and exact signed momentum density are
\[
 V=a^3e^{3u/2},\qquad u=P/R,\qquad
 j=\frac{R}{ae^{3u/2}}\left(\tfrac23 q_x-u_x\right).
\]
The exact reduced Hamiltonian at time \(t\) is
\[
 H_t(z)=\mathcal H(t)\int\left[R+3M^2V\mathcal E(j)/R\right]dx.
\]
Here \(\mathcal E(j)=m_0 E_*(j/m_0)\), with \(m_0=C_{\rm mat}D_0^{4/3}a^{-1}e^{-u/2}\) and a positive function \(E_*\) independent of time. The exact constitutive branch gives \(\mathcal E\ge m_0\) and \(\mathcal E\ge|j|\). Indeed the latter follows from \(1+v^2/3\ge4|v|/3\). Therefore
\[
 H_t\ge c\int e^q\,dx,\qquad
 H_t\ge c\int e^{u-q}\,dx,\qquad
 H_t\ge c\,\operatorname{TV}(u-\tfrac23 q),
\]
where \(c>0\) can be chosen uniformly on a compact positive-volume expanding interval. The last inequality uses \(V|j|/R=a^2|2q_x/3-u_x|\).

The ratio \(j/m_0\) is independent of \(a\), and \(V m_0\) is \(a^2\) times a function of \(z,x\). Thus \(H_t=\mathcal H(t)[F_1+a(t)^2 F_2]\) with \(F_1,F_2\) strictly positive and independent of time. On a compact smooth expanding reference interval there is a common bound
\[
 e^{-L|t-t'|}(1+H_{t'})\le 1+H_t\le e^{L|t-t'|}(1+H_{t'}).
\]
[Exact material areal reduction](https://github.com/the-omega-institute/trureturing-experiments/blob/f75c317fe7d7f61fc1fd7703e87fbfbcee43136e/experiments/quantum-geometry/radiation-material-areal-gauge/README.md)

## Inverting a bounded coherent operator

Let \(\mathcal C_\hbar\) be the oscillator coherent-state isometry with fixed positive \(\hbar\) in the coefficient chart and the usual flat resolution measure. Define
\[
 b_t(z)=(1+H_t(z))^{-1},\qquad
 B_t=\mathcal C_\hbar^*b_t\mathcal C_\hbar,\qquad
 K_t=B_t^{-1}-1 .
\]
The continuous symbol \(b_t\) lies strictly between zero and one. The isometry gives \(0<B_t\le 1\) in the sense of quadratic forms, with zero kernel and dense range. The spectral inverse defines the densely defined, nonnegative, self-adjoint operator \(K_t\), whose resolvent at \(-1\) is exactly \(B_t\).

Order for the symbols passes to the bounded operators. For a positive bounded injective operator \(B\), spectral calculus gives the extended inverse form identity
\[
 \|B^{-1/2}\psi\|^2
 =\sup_{\phi}\big(2\operatorname{Re}\langle\psi,\phi\rangle
                       -\langle\phi,B\phi\rangle\big).
\]
This follows by completing the square on spectral subspaces bounded away from zero and taking increasing spectral cutoffs. In particular inverse form order reverses the order of bounded positive operators, including when an inverse form has value \(+\infty\). Multiplicative comparison of \(B_t\) gives multiplicative comparison of the forms of \(1+K_t\), with exactly the same exponential time modulus. They have a common dense form domain.

For example every finite Hermite vector belongs to these form domains. On any fixed centered phase ball the symbol \(b_t\) has a uniform positive lower bound, by continuity and compactness. The coherent operator of that ball indicator is diagonal in the occupation levels and has a positive eigenvalue at every finite level by radial Gaussian integration. Inverse form order then gives finite energy on each finite Hermite vector. The same argument works for a translated phase ball on its displaced Hermite vectors.

The common-domain frozen-product argument for time-Lipschitz closed positive forms gives a unitary propagator on the full Hilbert space. To describe its use here, form-energy growth under a time step is bounded by \(e^{L\Delta t}\) from the relative form comparison. Within each frozen segment the form energy is conserved. The polarized difference between two frozen forms at nearby times is bounded by \(C|t-t'|\) times the product of their form norms. Differentiating the inner product of two step trajectories on their common refined partition therefore bounds the squared Hilbert distance by \(C(\operatorname{mesh}\pi+\operatorname{mesh}\pi')\) times the initial form energy. Spectral graph truncation justifies this identity for form-domain inputs. Both forward and backward products converge strongly, uniformly in the endpoints, and their limits are inverse unitaries. This is the same time-dependent construction as for the completed exact-symbol coherent-state Hamiltonian, applied to \(1+K_t\) and then removing its scalar shift. [Frozen-product construction](https://github.com/the-omega-institute/trureturing-experiments/blob/3cb1bd582e7d147e1857047ec72d237c165127b8/experiments/quantum-geometry/radiation-four-standing-coherent-crossing/README.md)

## The reciprocal symbol at infinity

The following property gives compactness even in the presence of a constant mode. Assume the profile space contains at least one nonzero mean-zero trigonometric polynomial \(f\). For any fixed phase-space ball of radius \(D>0\), the volume of the offsets \(w\) for which \(H_t(z+w)\le E_0\) tends to zero as \(|z|\to\infty\), for each fixed \(E_0<\infty\). All norms of the finite coefficient space are equivalent. We prove the property along every diverging sequence of phase points, passing to subsequences as needed.

First suppose \(\|q_n\|\to\infty\), and pass to a subsequence such that \(q_n/\|q_n\|\) tends uniformly to a nonzero polynomial \(Q\). If \(Q\) is positive somewhere, then \(\int e^{q_n+w_q}\) tends to infinity uniformly for bounded offsets \(w_q\), because it grows exponentially on a fixed positive-length interval. Otherwise \(Q\le0\) and is strictly negative on an open interval. The polynomial \(f\) has a zero somewhere on the circle and is nonzero at some point of that open interval, since a nonzero trigonometric polynomial cannot vanish throughout an open interval. It follows that
\[
       \operatorname{TV}(e^{-q_n-w_q} f)
                          \longrightarrow+\infty
\]
uniformly for bounded \(w_q\): the function vanishes at the fixed zero of \(f\) and its value at the selected negative point diverges in modulus. Decompose the bounded momentum offsets into the coefficient \(\theta\) along \(f\) and the orthogonal coefficient offsets. For fixed other offsets, the function \(u-\tfrac23(q_n+w_q)\) varies affinely with \(\theta\), with coefficient \(e^{-q_n-w_q}f/R_*\). If two values of \(\theta\) both satisfy \(H_t\le E_0\), the total variation bound and the triangle inequality imply that their distance is at most \(C_{E_0}/\operatorname{TV}(e^{-q_n-w_q}f)\). Thus the entire set of such coefficients has vanishing diameter uniformly in the other bounded offsets. Fubini gives the desired vanishing volume.

Now suppose \(q_n\) is bounded and \(\|P_n\|\to\infty\). Pass to subsequences with \(q_n\to q_\infty\) and \(P_n/\|P_n\|\to P_\infty\ne0\) in the finite profile space. For a fixed bounded offset \(w\), a bounded-energy subsequence would force
\[
 \operatorname{TV}(P_\infty e^{-q_\infty-w_q})=0
\]
by dividing the energy variation bound by \(\|P_n\|\) and taking the limit. If \(P_\infty\) has a zero, this contradicts its being nonzero. Otherwise equality requires the function \(q_\infty+w_q-\log|P_\infty|\) to be constant in space. The allowed \(w_q\) form a proper affine subspace or the empty set, since the profile space contains the nonconstant \(f\). They have zero coefficient Lebesgue measure. For almost every offset, then, \(H_t(z_n+w)\to\infty\). Dominated convergence of the indicator of \(H_t\le E_0\) again gives the assertion. The two cases cover all diverging sequences after subsequence extraction. Hence the assertion holds as a limit at infinity.

As \(0<b_t\le1\), this proves
\[
     \sup_{|z|\ge R}\int_{|w|\le D} b_t(z+w)\,dw
                                    \longrightarrow0
                    \qquad(R\to\infty).
\]
Split the integral into the offsets of energy at most \(E_0\) and the others, whose reciprocal is at most \(1/(1+E_0)\), then let \(E_0\to\infty\). A fixed invertible linear change of canonical coefficient coordinates preserves this vanishing-local-average condition.

## Compactness and the constant mode

In oscillator complex coordinates, let \(g_\psi(\zeta)=|\mathcal C_\hbar\psi(\zeta)|^2\). There is a constant \(C\) with \(g_\psi(\zeta)\le C\int_{|\xi-\zeta|\le1}g_\psi(\xi)d\xi\). Indeed translate the coherent center to zero by the unitary Weyl translation and use the elementary submean bound for the squared modulus of its entire Bargmann function on the unit ball, where the Gaussian weight is bounded below. Translation covariance of coherent probabilities gives the displayed uniform estimate.

Use it in the positive quadratic form of the part of \(b_t\) outside a phase ball of radius \(R\). Fubini bounds this form by \(C\|\psi\|^2\) times the supremum of the local integrals of \(b_t\) centered outside radius \(R-1\). The bound tends to zero. The part supported on the phase ball gives a positive trace-class operator, since its coherent rank-one integral has finite trace. Hence \(B_t\) is a norm limit of compact operators and is compact. Equivalently \(K_t\) has compact resolvent. The argument agrees with the compactness criterion for positive Toeplitz symbols on Fock space. [Fock Toeplitz compactness](https://arxiv.org/abs/1109.0305)

When the profile space consists only of constants the energy instead has the form
\[
              H_t=\mathcal H L_x [R+C a^2 e^{P/R}/R]
\]
with \(C>0\). Take \(q=-r\), \(P=-r\), with \(r\to\infty\). On every fixed bounded offset from these points, \(R\to0\) and \(e^{P/R}/R\to0\) uniformly. The reciprocal symbol tends to one there. For the coherent vector \(\varphi_r\) centered at each such point, covariance and dominated convergence give \(\|(1-B_t)\varphi_r\|\to0\); for instance the square is bounded by the coherent expectation of \((1-b_t)^2\). The centers diverge, so the vectors converge weakly to zero. The Weyl criterion puts \(1\) in the essential spectrum of \(B_t\). Since \(B_t=(1+K_t)^{-1}\), the bottom \(0\) belongs to the essential spectrum of \(K_t\). Strict positivity of \(H_t\) excludes a kernel of \(K_t\), because \(1-b_t>0\) everywhere and the coherent transform is isometric.

## Local semiclassical comparison

The reciprocal ordering has an exact classical-symbol test in the limit of shrinking coherent width. Fix a phase point \(z_*\) and identify the displaced \(\hbar\)-oscillator with the unit oscillator by translation and scaling. In this identification \(B_{t,\hbar}\) has coherent symbol \(b_t(z_*+\sqrt\hbar\,z)\). The latter converges uniformly on each compact offset and time set to \(b_t(z_*)>0\), and is bounded by one globally. Dominated convergence in the coherent transform gives strong convergence of these bounded operators to \(b_t(z_*)1\), uniformly for time in the compact interval. For the inverse Hamiltonians this proves strong-resolvent convergence to \(H_t(z_*)1\), using the continuous function \(b\mapsto b/[1-(1+i)b]\) of a positive bounded inverse resolvent for the resolvent of \(K_t\) at \(i\).

The frozen unitaries converge strongly to their scalar comparison, uniformly for durations in compact intervals. For time-dependent propagation the displaced finite-Hermite form budgets are uniform in sufficiently small \(\hbar\), by comparison of \(b_t(z_*+\sqrt\hbar\,z)\) with a positive constant on a fixed phase ball and the inverse form identity. The frozen-product estimate then proves convergence on the compact time square to the scalar phase \(\exp[-i\int H_r(z_*)dr]\). This comparison uses the rescaled generator \(K_{t,\hbar}\) on fixed evolution durations. It leaves the dynamics on the physical semiclassical time scale with generator \(K_{t,\hbar}/\hbar\) to further analysis.

The reciprocal construction specifies an ordering for the positive exact finite-mode Hamiltonian of the smooth material areal model. The direct coherent-state form of the same logarithmic symbol has zero domain. [Direct anti-Wick obstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/8f349eb22c7ef9fac2db68d9ac01d32f4aa7c38b/experiments/quantum-geometry/radiation-areal-anti-wick-obstruction/README.md) These orderings therefore have different operator-domain properties, and no continuum-limit claim follows from the finite-mode construction.

## Replay

The standard-library companion checks pinned source documents, the multiplicative time comparison, the inverse-form variational identity on positive matrices, and the contrasting constant and nonconstant offset scaling.

~~~sh
python3 ch39-radiation-areal-reciprocal-quantization.py
~~~

Use the optional source-directory argument when the source experiments are outside the sibling layout.
