# Point-resolution limits of the acoustic Weyl phase

On the exact relational-label patch, a smooth spacetime smear of the linear spectator gives a bounded unitary Weyl phase. At resolution \(\epsilon\), its critical phase calibration is proportional to \(\epsilon\). The critical single-phase weak limit is scalar in the original representation, while joint critical-scale phases retain the massless acoustic Weyl correlations. [Curved acoustic Hadamard state](https://github.com/the-omega-institute/trureturing-experiments/tree/79c28b1b8efeebf85eb5fbdb0306e756a260e869/experiments/quantum-geometry/mediator-acoustic-hadamard) · [Research issue #1827](https://github.com/the-omega-institute/trureturing-experiments/issues/1827)

## The scaled one-particle map

Use the linear real relational scalar \(Z=g^{-1}(\delta Y,X_0)\) in its prescribed quasifree state. Let \(Kf\) be its one-particle vector and write \(\langle Kf,Kg\rangle=W(\bar f,g)\) with the inner product linear in the second entry. Work at a point where the real fiber evaluator of \(X_0\) is nonzero. In coordinates centered at that point, use compact smooth real test densities \(f_\epsilon(x)=\epsilon^{-4}f(x/\epsilon)\). Proper frame coordinates adapted to the æther can be used in the tangent space. Their acoustic metric is \(-c^2 dt^2+d\mathbf x^2\) in physical orthonormal units. Use acoustic normal coordinates composed with that fixed linear frame change.

The vector Hadamard scaling limit gives
\[
 \epsilon^2\langle Kf_\epsilon,Kg_\epsilon\rangle
    \longrightarrow W_0(\bar f,g).
\]
Here \(W_0\) is the positive massless tangent-space acoustic covariance times the positive constant obtained by applying the frozen fiber evaluator in both slots with the action's normalization. The local dilation has the power for the four-dimensional scalar CCR case. Smooth frame and density factors contribute only their values at the center. The leading fiber factor is the same positive projection which occurs in the curved local two-point function. [Sahlmann and Verch, Proposition 5.6](https://arxiv.org/pdf/math-ph/0008029#page=27)

For each fixed smooth compact test \(g\), the function obtained by smearing \(W\) in its first variable by \(\bar g\) is smooth. In the Hadamard wavefront relation the first covector is always nonzero, so integrating that slot by a fixed smooth test leaves no wavefront. Thus \(\langle Kg,K f_\epsilon\rangle\) stays bounded. The real test vectors with their complex span are dense in the corresponding one-particle space. For bounded \(a_\epsilon/\epsilon\) it follows that \(a_\epsilon K f_\epsilon\rightharpoonup0\) while \(\|a_\epsilon K f_\epsilon\|^2\) can have a finite positive limit. This uses only the Fock space of the specified covariance.

## Single phase in the original representation

Fix a test with \(v_f=W_0(f,f)>0\). Let \(U_\epsilon=\exp(iZ(a_\epsilon f_\epsilon))\) for real \(a_\epsilon\). In the conventions \(\Phi(h)=a^\dagger(h)+a(h)\) and \(\mathcal W(h)=\exp(i\Phi(h))\), the vacuum matrix element is \(\exp(-\|h\|^2/2)\). Between any two fixed coherent vectors, its matrix element is this Gaussian factor times the undressed overlap and the exponential of terms linear in the pairings of \(h\) with the two coherent labels. The real part of those linear terms is bounded in absolute value by a constant times \(\|h\|\). Coherent vectors have dense span and all the phases are unitary.

If \(|a_\epsilon|/\epsilon\to r<\infty\), the one-particle displacement is weakly zero and its squared norm tends to \(r^2v_f\). Therefore \(U_\epsilon\) converges weakly to \(e^{-r^2v_f/2}I\). When \(r=0\) it converges strongly to \(I\) by strong continuity of the Weyl representation in its one-particle norm. If \(|a_\epsilon|/\epsilon\to\infty\), the displacement norm diverges. The quadratic Gaussian decay then dominates the linear coherent factors, giving weak limit zero. For both positive \(r\) and infinite \(r\), preservation of vector norms by \(U_\epsilon\) excludes a strong limit. Conversely, any weak limit requires \(|a_\epsilon|/\epsilon\) to converge in \([0,\infty]\), as the vacuum coefficient and \(v_f>0\) determine this ratio in the limit. Strong convergence is therefore equivalent to \(|a_\epsilon|/\epsilon\to0\). In particular a fixed nonzero calibration gives weak limit zero.

## Joint phases at the critical resolution

For finitely many fixed real tests \(f_j\) and real coefficients \(r_j\), use \(U_{j,\epsilon}=\exp(iZ(r_j\epsilon f_{j,\epsilon}))\). The Weyl relations and quasifree expectation give
\[
 \lim_{\epsilon\downarrow0}\Big\langle\Omega,\prod_j U_{j,\epsilon}\Omega\Big\rangle
 =\exp\!\left[
   -i\sum_{i<j}r_i r_j\operatorname{Im} W_0(f_i,f_j)
   -\tfrac12\sum_{i,j}r_i r_j\operatorname{Re} W_0(f_i,f_j)
 \right].
\]
The order of the product fixes the sign of the phase because \([\Phi(h),\Phi(k)]=2i\operatorname{Im}\langle h,k\rangle\). The same calculation on coherent vectors gives a weak limit for each finite ordered product equal to this number times \(I\). This family of moments is the Weyl state of the massless tangent acoustic field with the frozen projection. Individual weak limits need not multiply. Take positive unit-integral \(f\) and \(g\) in two strictly metric-spacelike windows in the tangent geometry. Their cross covariance \(W_0(f,g)\) is strictly positive and real. The ratio of the product expectation limit to the product of single limits at \(r_1=r_2=1\) is \(e^{-W_0(f,g)}<1\). At each sufficiently small \(\epsilon\) the corresponding curved supports are metric-spacelike separated and the two Weyl operators commute.

The Weyl phase is a bounded unitary of a linear spacetime smear. Its joint scaling correlations describe that linear readout near the chosen material-label value. The full nonlinear quantum label map and interacting relational field remain open.

## Replay

Run the standard-library script with Python 3.

    python3 -B ch39-relational-weyl-scaling.py

The replay uses the flat massless acoustic kernel at speed \(1/2\) with its positive common normalization set to one. Two disjoint compact spacelike test cubes give exact bounds on the cross covariance and the corresponding nonfactorization ratio. The bounds hold for every pair of nonnegative unit-integral smooth bumps in the cubes, so no point-value variance or numerical quadrature is needed. Exact covariance homogeneity checks the critical calibration factor on the same windows at five resolutions.
