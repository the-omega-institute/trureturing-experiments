# Which variable principal coefficients are bounded after the frozen radiation inverse

Consider the retarded frozen scalar inverse \(R\) whose transform at Laplace rate \(a>m\) is \(H(z)=[z\operatorname{Log}(z/\mu^2)/2-C]^{-1}\), with \(z=(a+i\tau)^2+|k|^2\) and positive pole \(m^2\). Write \(L_a^2\) for the norm \(\|e^{-at}u\|_{L^2(\mathbb R^{1+3})}\). Let \(Q=\sum_{\alpha,\beta=0}^3 c^{\alpha\beta}(t,x)\partial_\alpha\partial_\beta+\sum_{\alpha=0}^3 b^\alpha(t,x)\partial_\alpha+d(t,x)\), with smooth compactly supported real coefficients and \(c^{\alpha\beta}=c^{\beta\alpha}\). In the derivative convention define \(q_{t,x}(\tau,k)=\sum_{\alpha,\beta}c^{\alpha\beta}(t,x)\zeta_\alpha\zeta_\beta\) for \(\zeta=(\tau,k)\). Then \(Q R\) is bounded on \(L_a^2\) if and only if \(q_{t,x}\) is pointwise a scalar multiple of the quadratic wave form \(\tau^2-|k|^2\). Every violating symbol gives compact source packets whose output grows at least as \(N/\log N\) relative to their input norm. [Frozen causal response](https://github.com/the-omega-institute/trureturing-experiments/blob/55e51aa64641bc93ef715344ac8fd2655d914a32/experiments/quantum-geometry/radiation-frozen-spacetime-response/README.md)

## Wave principal parts

If \(q_{t,x}\) is a multiple of the wave form, then \(Q=\beta(t,x)(\partial_t^2-\Delta)+B\), with \(\beta\) bounded and \(B\) of order at most one with bounded coefficients. The weighted wave multiplier of \((\partial_t^2-\Delta)R\) is \(zH(z)\), which is bounded. The weighted multipliers of the first derivatives of \(R\) are also bounded by the global estimate \(|H(z)|\lesssim[\langle\zeta\rangle\log(e+\langle\zeta\rangle)]^{-1}\). Multiplication by the coefficients preserves \(L_a^2\). This gives the bound. [Global near-null multiplier estimate](https://github.com/the-omega-institute/trureturing-experiments/blob/cc19bb91b99849ccc3f6ac714d84cdbe6dea3e7b/experiments/quantum-geometry/radiation-near-null-regularity/README.md)

A smooth compactly supported divergence-form perturbation has the same conclusion, since converting it to the displayed form contributes first derivatives of its coefficients to \(B\).

## A localized null packet

Suppose at some point and some \(\theta\in S^2\) the symbol \(q(1,\theta)\) is nonzero. Choose a nonzero \(\psi\in C_c^\infty(\mathbb R^{1+3})\) supported in an open neighborhood where \(|q(1,\theta)|\) is bounded below by a positive constant. Use \(D_j=-i\partial_j\), let \(B_\theta=\theta\cdot D_x-D_t+ia\), and put
\[
 f_N=e^{at}e^{iN(t+\theta\cdot x)} B_\theta\psi .
\]
Its weighted input norm is the fixed positive number \(\|B_\theta\psi\|_2\). With offsets \(\zeta=(\tau,k)\) and \(b=\theta\cdot k-\tau+ia\), the translated symbol is \(z_N=2Nb+z\). Since \(|b|\ge a\), for each fixed offset
\[
 N\log N\,H(z_N)b\ \longrightarrow\ 1 .
\]
Indeed \(z_N/(2N)\to b\), and the principal logarithm divided by \(\log N\) tends to one.

To get convergence in every fixed ordinary Sobolev norm after removing the modulation, use the estimate \(|z_N|\ge aN\) when \(|\zeta|\le N/2\), from \(\operatorname{Im}z_N=2a(\tau+N)\). There \(N\log N\,|H(z_N)|\) is bounded independently of \(N\). When \(|\zeta|>N/2\), use the global boundedness of \(H\) and \(N\log N\le C\langle\zeta\rangle^2\). Multiplication by \(b\,\widehat\psi(\zeta)\) then gives a dominating Schwartz tail times a fixed polynomial power in any fixed Sobolev norm. In particular
\[
 v_N=N\log N\,e^{-at}e^{-iN(t+\theta\cdot x)}R f_N
   \ \longrightarrow\ \psi\qquad\text{in }H^2 .
\]
After conjugation by the two exponential factors, every derivative in \(Q\) becomes \(\partial_\alpha+ a\delta_{\alpha0}+iN(1,\theta)_\alpha\). The second-order terms with both derivatives on the oscillatory modulation give \(-N^2 q(1,\theta)v_N\). All other terms are \(O(N)\) in \(L^2\), since \(v_N\) is bounded in \(H^2\). It follows that
\[
 \frac{\log N}{N}\,e^{-at}e^{-iN(t+\theta\cdot x)}Q R f_N
  \ \longrightarrow\ -q(1,\theta)\psi\qquad\text{in }L^2 .
\]
The limit is nonzero. Boundedness on real sources would imply boundedness of the complexification, so the same obstruction applies to real inputs.

## The null-cone classification

If \(Q R\) is bounded, every \(q_{t,x}(1,\theta)\) vanishes. Every nonzero real null covector admits a nonzero temporal coordinate and is proportional to one of \((1,\theta)\), so \(q_{t,x}\) vanishes on the entire reference null cone. The real quadratic-form theorem `D5/S0/Certificates/MinkowskiNullConeRigidity.eq_smul_minkowski_of_null` identifies \(q_{t,x}\) as a multiple of \(\tau^2-|k|^2\). The multiple is the time-time coefficient from evaluating at \((1,0)\). This uses the Lean-frozen algebraic rigidity and an analytic packet estimate for the operator. It identifies the obstruction for composing this inverse with general principal coefficients on the fixed weighted Sobolev scale. [Frozen Minkowski null-cone rigidity](https://github.com/the-omega-institute/trureturing/blob/4bbd8d4fa7f117602c78af78605cbe2c1b1a7e69/Golden/Frozen/state/D5/S0/Certificates/MinkowskiNullConeRigidity.lean.json)

## Replay

Run `python3 -B ch39-radiation-principal-perturbation.py`. The Python companion checks the exact translated symbol, convergence at fixed Fourier offsets, and a finite null-direction witness for the real coefficient classification. Supply the pinned frozen-spacetime and near-null response READMEs in that order if the neighboring files have changed.
