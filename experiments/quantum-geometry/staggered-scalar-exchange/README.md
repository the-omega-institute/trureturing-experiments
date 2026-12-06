# Four-scalar exchange on the strict-CFL staggered lattice

The three metric exchange channels for the period-six fixture give a stripped sum \(1367/432\). With counting-average normalization, the quadratic metric and prescribed Ward cubic contribute \(-\kappa^2\,1367/432\) to the fully polarized quartic coefficient. This calculation uses an explicit projection of the mean tensor source and a prescribed periodic Pauli–Fierz inverse. [Research issue #1438](https://github.com/the-omega-institute/trureturing-experiments/issues/1438) · [Staggered Ward coupling](../offshell-staggered-ward/README.md)

## Projected inverse and saturated source

Take signature \(\eta=\operatorname{diag}(-1,1,1,1)\) and
\[
 S_g=\tfrac12\langle h,Kh\rangle,\qquad S_{\rm int}=\tfrac{\kappa}{2}\langle h,J\rangle,\qquad J=\Pi T'[\phi],
\]
where the signed tensor pairing uses counting averages and \(\Pi\) removes the zero Fourier mode. The metric equation is solved on the zero-mean sector. For a nonconstant real free scalar at strict CFL the mean \(T'_{00}\) is positive. The unprojected periodic metric equation would require its mean source to vanish. The strict massless triad identity also makes every nonzero null component of \(T'\) vanish on the scalar shell, so the only sourced channels after projection are nonnull. Homogeneous metric modes may be set to zero. [Staggered source](../staggered-point-split-source/README.md) · [Mean charge in #1427](https://github.com/the-omega-institute/trureturing-experiments/issues/1427)

Write \(K\) in trace-reversed variables \(\bar h=h-\eta\,\operatorname{tr}h/2\), with covector \(R\), \(w_\nu=R^\mu\bar h_{\mu\nu}\), and normalization
\[
 (Kh)_{\mu\nu}=R^2\bar h_{\mu\nu}-R_\mu w_\nu-R_\nu w_\mu+\eta_{\mu\nu} R^\alpha w_\alpha.
\]
For a conserved \(J\) at \(R^2\ne0\), one solution is \(\bar h=J/R^2\). The kernel consists of pure gauge at that covector, because its shift changes \(w\) by \(R^2\) times the label, and \(w=0\) reduces the homogeneous equation to \(R^2\bar h=0\). Contracting a pure-gauge term with a conserved second source \(J'\) gives zero. Thus the saturated inverse is
\[
 \langle J',K^{-1}J\rangle_R
 =\frac{J:J'-\tfrac12\operatorname{tr}J\,\operatorname{tr}J'}{R^2}.
\]
The contraction pairs opposite modes and extends the real pairing complex bilinearly. Completing the square on the sourced sector gives \(-\kappa^2\langle J,K^{-1}J\rangle/8\). [Periodic Pauli–Fierz symbol](../periodic-spin2-source/README.md)

## Four legs and phase matching

Use period six in each direction and spacings \(a=(1,3,3,3)\), so the CFL sum is \(1/3\). In angle units of \(\pi/3\) the four outgoing modes are
\[
 p=(1,2,2,2),\quad q=(1,-2,-2,-2),\quad -u=(-1,-2,-2,2),\quad -v=(-1,2,2,-2).
\]
They sum to zero without folding. In every leg \(k_\mu=2\sin(p_\mu/2)/a_\mu\) has time component squared one and each spatial component squared \(1/3\), so the leg is massless. For a pair of scalar angles \(m,n\), use the unwrapped \(r=m+n\) and the covectors
\[
 R_\mu=\frac{2\sin(r_\mu/2)}{a_\mu},\qquad
 B_\mu=\frac{\sin((m_\mu-n_\mu)/2)}{a_\mu}.
\]
The source kernel is \(T=B\otimes B+(R^2\eta-R\otimes R)/4\). The trace correction involving the scalar Euler residual vanishes on these legs. The identity \(R\cdot B=(k(m)^2-k(n)^2)/2=0\) makes \(T\) conserved. At the other vertex the unwrapped output is \(-r\), so the physical half-grid phases cancel in the contraction. Shifting a representative by \(2\pi N\) multiplies component \(\mu\nu\) by \((-1)^{N_\mu+N_\nu}\). Folding both opposite outputs gives matching rephasings and preserves the contraction. [Staggered Fourier stress](../staggered-point-split-source/README.md)

| Pairing | Signed \(R^2\) | \(T:T'\) | Both traces | Saturated exchange |
|---|---:|---:|---:|---:|
| \((p,q)\mid(-u,-v)\) | \(-3\) | \(95/72\) | \(-2\) | \(49/216\) |
| \((p,-u)\mid(q,-v)\) | \(1/3\) | \(55/72\) | \(-1/3\) | \(17/8\) |
| \((p,-v)\mid(q,-u)\) | \(2/3\) | \(5/9\) | \(-1/6\) | \(13/16\) |

The denominators are nonzero. Each of these sources survives \(\Pi\). Let \(\alpha_p,\alpha_q,\bar\alpha_u,\bar\alpha_v\) be the coefficients of the four outgoing modes in the Fourier expansion. Each unordered pair of distinct legs contributes twice the pair kernel to \(T'\), and each partition occurs in both orders in \(\langle J,K^{-1}J\rangle\). The factor \(2\cdot2\cdot2\) cancels the \(1/8\) from metric elimination. The coefficient of \(M=\alpha_p\alpha_q\bar\alpha_u\bar\alpha_v\) is therefore \(-\kappa^2(49/216+17/8+13/16)=-\kappa^2\,1367/432\). For a real field the conjugate monomial is present with the same coefficient.

For smooth on-shell momenta, the limiting vertex is \(-\tfrac12(k\otimes \ell+\ell\otimes k-\eta\, k\cdot\ell)\). The corresponding signed channel expression is \(-tu/(4s)\) with its crossed terms, matching the continuum tree pole structure in this tensor normalization. At the fixed lattice momenta the three signed denominators in the table sum to \(-2\) and the lattice vertices retain their trigonometric factors. The finite periodic coefficient is defined by classical elimination. Open-time quantum scattering would require asymptotic state and propagator boundary prescriptions. [Anber and Donoghue, equation 35](https://arxiv.org/abs/1111.2875)

## Contact term and exact gauge

In the exact-action chart of #1427, explicitly restrict to zero mean metric. This condition is preserved because the flat shift has zero mean and the field correction is in the orthogonal complement of the free Hessian kernel, which contains constant coframes. The residual cubic on the joint free shell couples only the mean metric to the mean stress. With that metric coordinate removed it vanishes, so the selected normal-form action is exactly quadratic and has zero quartic coefficient on the free shell in those coordinates. [Exact finite action #1427](https://github.com/the-omega-institute/trureturing-experiments/issues/1427)

In the original horizontal fields, this same action supplies a contact term at order \(\kappa^2\). At zero horizontal coframe and free \(\phi\), the Hessian homotopy of #1427 shifts the metric by \(\kappa K^{-1}J/2\) up to gauge and has zero scalar component. Evaluating the free quadratic gives \(+\kappa^2\langle J,K^{-1}J\rangle/8\). On scalar shell it cancels the bare exchange from the prescribed quadratic and cubic when the sourced metric is eliminated through order two.

There is also freedom to add a separate contact term. In the chart the mean-zero labels shift only the displacement coordinate. A constant label \(c\) acts on scalar amplitude \(\alpha_m\) by the phase with generator \(i\sum_\mu c^\mu\sin(m_\mu)/a_\mu\). For the four outgoing legs the sum of \(\sin(m_\mu)\) is zero in every component. Thus \(M\) is invariant, and adding \(2\lambda\kappa^2\operatorname{Re}M\) in the chart preserves the exact gauge action and the first-order data. It shifts the real-field coefficient of each conjugate monomial by \(\lambda\kappa^2\). The bare exchange value and the total quartic coefficient refer to these distinct prescriptions.

## Exact replay

The replay uses standard-library rational arithmetic. It checks all four free legs, the metric equation on each paired source, pure-gauge shifts of its solution, the channel contractions, folding at both vertices, and the contact monomial resonance. A paired reciprocal shift also tests a component with a nontrivial half-grid sign.

~~~sh
python3 experiments/quantum-geometry/staggered-scalar-exchange/ch39-staggered-scalar-exchange.py
~~~
