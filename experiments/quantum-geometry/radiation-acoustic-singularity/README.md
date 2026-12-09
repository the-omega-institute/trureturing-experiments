# The zero-volume limit of radiation acoustic propagation

Fix a final conformal time \(\eta_1>0\) on the flat, expanding radiation solution of the pure ADM marked model. On the \(2\pi\)-periodic three-torus use the reference frequency \(r/\sqrt3\), where \(r=|k|>0\). Starting at \(\eta_0=\epsilon>0\) gives an implementable linear scalar evolution. The expected number of acoustic quanta in the transported vacuum grows as \(\epsilon^{-3}\) as the initial slice approaches zero volume. [Research issue #2150](https://github.com/the-omega-institute/trureturing-experiments/issues/2150) · [Exact curvature conjugacy](https://github.com/the-omega-institute/trureturing-experiments/pull/2149)

## The radiation chart

There is one real canonical oscillator for each cosine and sine of an unordered pair \(\{k,-k\}\). Summing over these real oscillators has the multiplicity of the full nonzero lattice \(\mathbb Z^3\setminus\{0\}\). The zero mode is excluded. All times here are conformal times measured from the singular endpoint.

For either canonical pair, normalize the real coordinates as \((\sqrt{\varpi}\,q,p/\sqrt{\varpi})\) with \(\varpi=r/\sqrt3\). Put \(x=r\eta\), \(D=x^2+6\). The radiation chart from the marked acoustic oscillator to the comoving-curvature oscillator has matrix
\[
 T(x)=\frac{1}{\sqrt D}
 \begin{pmatrix}
   -\sqrt3(1+x^2/D)&-x\\
   x^3/D&-2\sqrt3
 \end{pmatrix}.
\]
It has determinant one. Its creation part with respect to \(z=(Q+iP)/\sqrt2\) in these normalized coordinates is
\[
  \beta_T(x)=\frac{3(\sqrt3-ix)}{(x^2+6)^{3/2}},\qquad
  G(x)=|\beta_T(x)|^2=\frac{9(x^2+3)}{(x^2+6)^3}.
\]
Both \(T\) and \(T^{-1}\) are bounded for \(x\ge0\). The chart gives a rotation at high \(x\) and tends to \(\operatorname{diag}(-1/\sqrt2,-\sqrt2)\) at \(x=0\). In particular \(G(0)=1/8\).

The curvature oscillator evolves by the free rotation \(R(\theta)\) whose complex action is multiplication by \(e^{-i\theta}\) with \(\theta=\varpi(\eta_1-\epsilon)\). The actual marked acoustic transfer is
\[
 M_{\epsilon}(r)=T(r\eta_1)^{-1}R(\theta)T(r\epsilon).
\]
Write \((\alpha_0,\beta_0)\) and \((\alpha_1,\beta_1)\) for the complex linear and antilinear coefficients of the two charts. Then
\[
 \beta_{M_\epsilon}=\overline{\alpha_1}\,e^{-i\theta}\beta_0
                      -\beta_1 e^{i\theta}\overline{\alpha_0}.
\]
Replacing \(\overline{\alpha_1}\) by its phase costs \(O(|\beta_1|^2)\), since \(|\alpha_1|^2=1+|\beta_1|^2\). The difference between \(\beta_{M_\epsilon}\) and a phase times \(\beta_0\) thus has bounded lattice \(\ell^2\)-norm uniformly in \(\epsilon\). Here \(\alpha_0,\beta_0\) are uniformly bounded, and \(\beta_1\) with the fixed positive final time is square summable.

## Particle-number growth

Let \(N_\epsilon=\sum_{k\ne0}|\beta_{M_\epsilon}(|k|)|^2\). The uniform \(\ell^2\) difference bounds the absolute difference of the norms \(\sqrt{N_\epsilon}\) and \((\sum_{k\ne0}G(\epsilon|k|))^{1/2}\) by a constant. The scaled lattice sum converges by Riemann sums on compact balls and a uniform tail bound. Specifically, for \(R\ge1\) the decay \(G(x)=O(x^{-4})\) and the count \(O((2^jR/\epsilon)^3)\) in each dyadic shell \(\epsilon|k|\in[2^jR,2^{j+1}R)\) bound the scaled tail by \(O(1/R)\). Thus
\[
\begin{aligned}
 \lim_{\epsilon\downarrow0}\epsilon^3 N_\epsilon
 &=\int_{\mathbb R^3}G(|\xi|)\,d^3\xi\\
 &=36\pi\int_0^\infty \frac{x^2(x^2+3)}{(x^2+6)^3}\,dx
 =\frac{63\pi^2}{8\sqrt6}.
\end{aligned}
\]
For the last equality, set \(x=\sqrt6\,t\). The two integrals of \(t^4/(1+t^2)^3\) and \(t^2/(1+t^2)^3\) are \(3\pi/16\) and \(\pi/16\), respectively.

## The limiting maps

Uniform boundedness of the real matrices and their inverses extends the finite-mode limits to strong limits on the real one-particle Hilbert space. The limits are inverse symplectic maps. For the boundary transfer replace \(T(r\epsilon)\) by \(T(0)\) and the free phase by that at \(\epsilon=0\). The high-frequency creation magnitude of this boundary transfer tends to \(1/(2\sqrt2)\), because the final chart tends to a rotation and the initial squeeze remains fixed. Its creation part fails the Hilbert–Schmidt criterion, so the boundary transfer has no implementer in the fixed acoustic Fock representation. There is also no operator-norm limit on the real one-particle Hilbert space, because at each positive \(\epsilon\) the creation magnitude decays to zero at large \(r\). [Shale's implementability criterion](https://doi.org/10.1090/S0002-9947-1962-0137504-6)

Every choice of phases for the positive-time Fock implementers has weak-operator limit zero. For two Fock vectors supported in finitely many oscillator modes, the corresponding matrix element factors into a bounded finite-mode matrix element and the complementary vacuum overlap. Its magnitude is
\[
  \prod_{\text{complement }k}(1+|\beta_{M_\epsilon}(|k|)|^2)^{-1/4}.
\]
The sum of the squared coefficients in the complement diverges as \(\epsilon\) goes to zero. The coefficients remain uniformly bounded, so \(\log(1+x)\) bounds a fixed positive multiple of \(x\) for the squared coefficients. The product tends to zero. Density and the unitary norm bound extend the result to all Fock vectors. Each vacuum image has norm one, so there is no strong Fock limit.

This identifies the zero-volume behavior in the fixed marked acoustic polarization. The curvature formulation has a regular free oscillator at each mode, and the comparison chart ceases to be unitarily implementable at the endpoint. The nonlinear singularity and the coupled interacting system remain open.

## Replay

    python3 -B ch39-radiation-acoustic-singularity.py

The replay fixes \(\eta_1=1\). It checks the matrix signs, determinant and exact creation profile, then compares the scaled lattice sum to radial quadrature at a fixed scaled cutoff. It evaluates the continuum tail separately and bounds the omitted lattice contribution. The asymptotic sum and convergence statements follow from the analytic estimates above.
