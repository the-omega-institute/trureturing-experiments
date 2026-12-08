# The nonresonant radiation phonon normal form

In the prescribed conformal radiation pressure model, the nonresonant cubic normal form has two distinct ultraviolet obstructions. The least nonzero three-mode detuning is asymptotic to \(2cR^{-3}\) under a sharp triple cutoff, where \(c=1/\sqrt3\). At the same time, even a single fixed one-phonon input has a diverging two-phonon output under the equal-time homological law. [Research issue #2174](https://github.com/the-omega-institute/trureturing-experiments/issues/2174) · [Radiation pressure cubic](https://github.com/the-omega-institute/trureturing-experiments/pull/2173)

## The smallest positive mismatch

Use the \(2\pi\)-periodic three-torus and the positive free frequencies \(\omega_k=c|k|\). Let \(p,q,k=p+q\) be nonzero lattice momenta, \(P=|p|\), \(Q=|q|\), and \(K=|k|\). The normalized detuning is \(\delta=P+Q-K\), and the free frequency mismatch is \(\Delta=c\delta\). Exact resonances are the pairs \(p,q\) on the same directed ray.

For nonparallel inputs, rationalizing twice gives
\[
 \delta=\frac{2|p\times q|^2}
  {(PQ+p\cdot q)(P+Q+K)},\qquad
 PQ+p\cdot q=\frac{K^2-(P-Q)^2}{2}.
\]
The cross product has integer components and thus \(|p\times q|^2\ge1\). Under the triple cutoff \(P,Q,K\le R\), with \(R\ge1\), this gives
\[
                4\le R^2\delta(\delta+2R).
\]
The remaining positive-gap collinear case has opposite directions and \(\delta=2\min(P,Q)\ge2\), so it obeys the same bound. Solving the quadratic lower inequality gives \(\delta\ge \sqrt{R^2+4/R^2}-R\).

Take \(p_n=(n,1,0)\), \(q_n=(n+1,1,0)\), and \(R_n=|p_n+q_n|\). Here the cross square is one, \(|P-Q|\le1\), and \(P,Q\le R_n\). The same identity gives
\[
                \delta_n R_n(R_n^2-1)\le2 .
\]
These inequalities yield \(R_n^3\Delta_n\to2c\). Since \(R_{n+1}/R_n\to1\), choosing the largest member of the family within an arbitrary large cutoff gives
\[
          \lim_{R\to\infty}R^3\min_{\substack{P,Q,K\le R\\ \Delta>0}}\Delta=2c.
\]
The bound uses all three momentum radii.

## The divided vertex

For the pressure model with the normalization of the preceding calculation, let \(g_3\) be its real cubic coefficient and \({\cal V}=(2\pi)^3\). The ordered coefficient of \(a_k^\dagger a_p a_q\) is
\[
 A_{k;p,q}=\frac{-i g_3}{2\sqrt{2{\cal V}}\sqrt{\omega_k\omega_p\omega_q}}\,
 \bigl[\omega_k p\cdot q+\omega_p k\cdot q+\omega_q k\cdot p
                                     -3\omega_k\omega_p\omega_q\bigr].
\]
For a fixed finite cutoff, a generator of the cubic normal form that removes this nonresonant term must have the corresponding divided matrix entry, of magnitude \(|A_{k;p,q}|/\Delta\) per ordering. This follows from the commutator with \(H_0=d\Gamma(c|k|)\) on its finite-occupation algebraic core. The choice of phase convention for the generator has no effect on its magnitude.

Along the near-collinear family, \(P/R_n,Q/R_n\to1/2\) and all mutual direction cosines tend to one. Thus
\[
 \frac{|A_{k_n;p_n,q_n}|}{\Delta_n R_n^{9/2}}
       \longrightarrow \frac{3 |g_3|\sqrt c}{4\sqrt{2{\cal V}}}.
\]
This constant is also the leading supremum of the ordered divided entry over the triple cutoff. To see this, a sequence with positive normalized divided amplitude must have \(\Delta R^3\) bounded, because \(|A|\le C\sqrt{KPQ}\). The lower gap bound rules out a nonzero normalized ratio when either leg divided by \(R\) tends to zero. Otherwise, pass to a subsequence with \(P/R\to a\), \(Q/R\to b\), and \(K/R\to x=a+b\le1\). Its directions converge to collinearity in the scalar products. The exact gap inequality with \(K\) in the third-radius bound gives \(\liminf R^3\Delta\ge2c/x^3\). The resulting divided coefficient is bounded by \((3|g_3|\sqrt c/(2\sqrt{2{\cal V}}))x^3\sqrt{xab}\), which is maximized by \(x=1\) and \(a=b=1/2\).

## A fixed one-phonon input

Now keep \(k\ne0\) fixed and set \(q=k-p\). As \(P\to\infty\), the two outgoing momenta are nearly opposite and \(Q=P+O_k(1)\). Their mismatch is \(\Delta=2cP+O_k(1)\). Uniformly in the direction of \(p\), the bracket in the ordered vertex equals
\[
                -2cK P^2+O_k(P).
\]
One contribution \(-cK P^2\) comes from \(p\cdot q\). The second comes from the time-derivative term with \(3c^2=1\). The other two spatial terms combine to \(O_k(P)\) because \(k\cdot p+k\cdot q=K^2\). It follows that
\[
 \frac{|A_{k;p,k-p}|}{\Delta}
      =\frac{|g_3|\sqrt K}{2\sqrt{2{\cal V}}c^{3/2}}+O_k(P^{-1}).
\]

Let \(\Pi_2\) project onto the two-phonon sector, and let \(G_R\) be a solution of the nonresonant homological matrix law at cutoff \(R\). This law fixes the unequal-energy entries of \(\Pi_2 G_R|k\rangle\). A distinct normalized unordered pair gets twice the ordered amplitude. Passing from lattice vectors \(p\) to unordered pairs divides the count by two. The diagonal pair and the excluded exact resonances contribute finitely many states for fixed \(k\). The intersection of \(|p|\le R\) and \(|k-p|\le R\) has \(4\pi R^3/3+O_k(R^2)\) lattice points, since the shifted boundary differs by only a fixed-width shell. The \(O_k(P^{-1})\) error contributes \(O_k(R^2)\) to the sum. Thus the required unequal-energy part has squared norm
\[
                 \frac{\pi g_3^2|k|}{3{\cal V}c^3}\,R^3+O_k(R^2).
\]
This calculation rules out a Fock-vector output on the one-phonon input satisfying the weak equal-time nonresonant homological law, even when the matrix test uses only finite free-energy bras. An addition commuting with \(H_0\) leaves these unequal-energy matrix entries the same. The divergence uses arbitrarily large mismatches, and occurs also for fixed input independent of the near-collinear small-divisor family. The result is for this cubic and this normal-form operation. The time-smeared or gravitationally coupled problem remains open.

## Replay

    python3 -B ch39-radiation-phonon-normal-form.py

The recorded replay used Python 3 and NumPy 2.5.5. It checks finite triple-cutoff detuning inequalities, the near-collinear family, the occupation multiplicities, and the axial and oblique fixed-input creation sums.
