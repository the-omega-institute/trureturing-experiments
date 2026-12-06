# Mean stress on the strict staggered massless shell

For a finite periodic staggered lattice with strict CFL, the mean stress of a massless field is a positive sum of timelike tensors. Every nonzero mean stress has strictly negative Lorentzian trace. This gives a source projection on the constant conformal metric mode. [Research issue #1429](https://github.com/the-omega-institute/trureturing-experiments/issues/1429) · [Staggered point-split source](../staggered-point-split-source/README.md) · [Exact-action diagnostic #1427](https://github.com/the-omega-institute/trureturing-experiments/issues/1427)

## Mean and sign of the trace

Let \(a_0=\tau>0\), \(a_i>0\) for \(1\le i\le3\), \(\eta=\operatorname{diag}(-1,1,1,1)\), \(w_i=(\tau/a_i)^2\), and \(C=\sum_i w_i<1\). The massless vertex shell in step angles \(p_\mu\) is
\[
 s_0^2=\sum_i w_i s_i^2,\qquad s_\mu=\sin(p_\mu/2).
\]
Expand a real scalar field in periodic characters with \(\phi(n)=\sum_p \alpha_p e^{ip\cdot n}\) and \(\alpha_{-p}=\overline{\alpha_p}\). Average each component of the stress on its own staggered grid. Only conjugate pairs contribute. For the unwrapped pair \(p,-p\), the total difference symbol vanishes and the opposite-shift symbol is \(b_\mu(p)=\sin(p_\mu)/a_\mu\). Thus
\[
 \overline T_{\mu\nu}=\sum_p|\alpha_p|^2 b_\mu b_\nu.
\]
This sum counts each character once, including both members of a conjugate pair. The same computation can use principal representatives because the sign of a wrapped component symbol is compensated by the corresponding half-grid phase. The off-shell trace improvement vanishes on the massless shell. [Staggered Ward coupling](../offshell-staggered-ward/README.md)

Put \(x=s_0^2\). Using \(\sin^2 p_\mu=4s_\mu^2(1-s_\mu^2)\) and the shell relation,
\[
 \frac{\tau^2}{4}\eta^{\mu\nu}b_\mu b_\nu
 =x^2-\sum_i w_i s_i^4\le-(1/C-1)x^2 .
\]
This is the weighted Cauchy–Schwarz inequality. Equality holds exactly when all three \(s_i^2\) agree. A nonconstant on-shell character has \(0<x\le C<1\), so \(b_0\ne0\) and \(b\) is timelike. The constant character has \(b=0\).

For each timelike \(b\), choose its sign so its raised vector is future-directed. For any future timelike observer \(u\), the current of the tensor \(b_\mu b_\nu\) is \(-b^\mu(b_\nu u^\nu)\), a future timelike vector. A sum with positive weights remains future timelike if it contains a nonzero term. The sum therefore satisfies the dominant energy condition and has strictly negative Lorentzian trace whenever the mean stress is nonzero.

## Hermitian matrix fields

The same decomposition applies to a finite Hermitian matrix field with Fourier coefficients \(F_p\), \(F_{-p}=F_p^\dagger\), using the Jordan product in the bilocal formula. Replace \(|\alpha_p|^2\) by
\[
 J_p=\tfrac12(F_pF_p^\dagger+F_p^\dagger F_p)\succeq0 .
\]
For a fixed density matrix \(\rho\) of trace one, the real tensor \(\operatorname{tr}(\rho\overline T_{\mu\nu})\) is the corresponding positive mixture with weights \(\operatorname{tr}(\rho J_p)\). It obeys the same energy condition. Its energy density vanishes exactly when
\[
 F_p\sqrt{\rho}=F_p^\dagger\sqrt{\rho}=0
 \quad\text{for every nonconstant on-shell character }p .
\]
Indeed the weight is half the sum of the squared Hilbert–Schmidt norms of these two operators, and each such character has \(b_0^2>0\). This is also the criterion for zero expected mean stress. Equivalently, the support of \(\rho\) lies in the common kernel of all the \(F_p\) and \(F_p^\dagger\) at nonconstant \(p\). The operator \(-\eta^{\mu\nu}\overline T_{\mu\nu}\) is positive semidefinite and has this same common kernel.

## Speed and isotropic pressure

For a nonconstant shell character, differentiating the dispersion relation gives \(\partial(p_0/\tau)/\partial(p_i/a_i)=b_i/b_0\) locally on the dispersion branch. With the convention \(e^{i(k\cdot x-\omega t)}\), the physical group velocity is \(v_i=-b_i/b_0\). Its squared magnitude is
\[
 |v|^2=\frac{1-\sum_i w_i s_i^4/x}{1-x}
 \le\frac{1-x/C}{1-x}<1 .
\]
The equality condition in the upper bound is again equality of the three \(s_i^2\). For isotropic mean stress with energy density \(\mathcal E>0\) and pressure \(P\), the ratio \(3P/\mathcal E\) is the average of \(|v|^2\) weighted by the modal energies \(E_p=|\alpha_p|^2 b_0^2\), or by their Hermitian counterparts. Thus \(0\le P/\mathcal E<1/3\). More generally the trace satisfies
\[
 -\eta^{\mu\nu}\overline T_{\mu\nu}\ \ge\
 (1/C-1)\sum_p E_p\frac{x_p}{1-x_p},
\]
where the sum is over nonconstant modes and uses the relevant scalar or density-matrix weights. An ensemble invariant under spatial coordinate reflections and permutations gives isotropic stress when the spatial spacings agree.

Along refining lattices with uniformly bounded spatial physical frequencies on exact shells, \(\max_i s_i^2\to0\) and \(x\le C\max_i s_i^2\). The exact speed identity gives \(0\le1-|v|^2\le\max_i s_i^2/(1-x)\). This proves \(P/\mathcal E\to1/3\) along such isotropic families with nonzero energy.

The cubic Ward coupling uses the pairing \(\langle h,T'\rangle/2\) with indices raised by \(\eta\) and a common cell weight. On the joint free shell, taking constant \(h=\eta\) gives the projection \(\eta^{\mu\nu}\overline T_{\mu\nu}/2\) per unit-weight cell. The free linearized metric operator annihilates that constant test, so a nonzero projection obstructs solving its periodic sourced equation.

## Exact replay

Use period six and spacings \((1,3,3,3)\), giving \(C=1/3\). The real field \(\phi(n)=\cos(\pi n_0/3)\prod_i\cos(2\pi n_i/3)\) has sixteen modal coefficients \(1/16\). All share \(s_0^2=1/4\), \(s_i^2=3/4\), \(b_0^2=3/4\), and \(b_i^2=1/12\). The actual midpoint stencils give \(\mathcal E=3/64\), \(P=1/192\), trace \(-1/32\), and conformal action projection \(-1/64\) per unit-weight cell. The squared speed is \(1/3\), attaining the bound.

A second fixture uses \(\phi=X\cos(p\cdot n)+Z\sin(p\cdot n)/\sqrt3\) at \(p=(\pi/3,2\pi/3,2\pi/3,2\pi/3)\). The Pauli matrices \(X,Z\) act on the first two coordinates of \(\mathbb C^3\), with zero action on the third. They do not commute, while \(X\circ Z=0\) and \(X^2=Z^2=\Pi\), the projector onto their block. The nonzero Fourier weights are \(J_p=J_{-p}=\Pi/3\). The replay uses rational vertex values and the same tensor stencils. It checks mean energy \(\Pi/2\) and the zero-stress third basis state.

~~~sh
python3 experiments/quantum-geometry/strict-mean-stress/ch39-strict-mean-stress.py
~~~
