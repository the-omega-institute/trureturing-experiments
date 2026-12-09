# Sharp weak-coupling factorial order of a unitary radiation triad

Use one noncollinear oriented traveling triad of the fixed marked ADM scalar radiation chart at sufficiently large simultaneous lattice dilation. Keep its actual time-dependent Hamiltonian through quartic order with the quartic in pure degree-four Wick order. The conformal interval \(I\) is compact at positive volume. The smooth nonnegative envelope \(f\) is positive in the interior of \(I\) and monotone toward its zero near each endpoint. It multiplies the cubic, and \(f^2\) multiplies the quartic. These assumptions allow the unitary occupation limit on the closed interval. A compact subinterval with no zero of the switch can also be used. [Time-dependent occupation limit](https://github.com/the-omega-institute/trureturing-experiments/blob/5ab3d5ffebae34a7b01a65c7f6425f7eddcccd66/experiments/quantum-geometry/radiation-triad-propagator/README.md) · [Unitary limits at the switching endpoints](https://github.com/the-omega-institute/trureturing-experiments/blob/f6227d524f58db6356bd770fbe5a21977f29c768/experiments/quantum-geometry/radiation-triad-switched/README.md)

For every finite occupation vector \(\psi\) the real-coupling expansion of this unitary has Gevrey order \(1/2\) in the coefficient and remainder convention
\[
 \left\|U_\lambda(t,s)\psi-\sum_{d=0}^{N-1}\lambda^d U_d(t,s)\psi\right\|
 \le C_\psi A_\psi^N \sqrt{N!}\,|\lambda|^N .
\]
The bound holds uniformly in the two endpoints in \(I\) and on each fixed bounded real-coupling range. It is also uniform in the hard occupation cutoff when its coefficients are computed under that same cutoff. On the vacuum this order is sharp whenever the integrated interaction-picture cubic creation coefficient for the chosen interval is nonzero. In particular, a genuine unitary evolution can have a weak-coupling expansion of zero Hilbert-norm radius.

## Expanding with the exact unitary on the left

Write \(H_\lambda(t)=H_0+\lambda V_1(t)+\lambda^2 V_2(t)\), with \(H_0=\nu n\), where \(e_n=|n,n,n\rangle\). The operator \(V_1=fJ_B\) is the nearest-neighbor cubic shift, of size \(O((1+n)^{3/2})\). The operator \(V_2=f^2(\alpha n^2+\beta n)\) is the quartic diagonal. Their coefficients are bounded on the chosen interval. At finite occupation cutoff apply Duhamel in the form
\[
 U_\lambda(t,s)=U_0(t,s)-i\int_s^t U_\lambda(t,u)
 (\lambda V_1(u)+\lambda^2 V_2(u))U_0(u,s)\,du .
\]
For cutoff statements one can restrict to the finite matrix and project \(\psi\) there. For comparison on the same Hilbert space one can also pad with the exact diagonal; its cubic part is zero on the tail. Expansion on each branch preserves the exact unitary in the leftmost factor, so every \(V_r\) acts on a finite-support vector obtained from free evolution and earlier right-hand insertions. This allows norm estimates without any coupling-uniform common graph norm.

Assign weight one to \(V_1\) and two to \(V_2\). Recursively apply Duhamel to the leftmost unitary until the weight of a word first reaches \(N\). The terms of weight less than \(N\) have the free left factor and form the ordinary coefficient operators \(U_d\). Each remainder word has weight \(d=N\) or \(N+1\). If it has \(a\) cubics and \(b\) quartics, write \(j=a+b\) for its length and \(d=a+2b\) for its weight. The free evolution preserves occupation. If \(\psi\) is supported up to \(n_0\), the largest support after \(j\) insertions is at most \(n_0+j\). Each factor is bounded on that support by \(C(n_0+j+1)^{3/2}\) or \(C(n_0+j+1)^2\). The ordered simplex has volume \(|t-s|^j/j!\). With the norm of the exact left factor equal to one, the word contributes at most
\[
 \|\psi\|\,|\lambda|^d
 C^j\frac{|t-s|^j}{j!}(n_0+j+1)^{j+d/2}.
\]
The same estimate holds with reversed endpoints. The inequalities \(j!\ge(j/e)^j\) and \(d!\ge(d/e)^d\), together with \(j\le d\), give a bound \(C_\psi^d\sqrt{d!}\) on the prefactor of \(|\lambda|^d\). At most \(2^{N+1}\) words reach the stopping boundary, because their lengths are at most \(N\). The factor \(\sqrt{N+1}|\lambda|\) at weight \(N+1\) can be absorbed in a larger \(A_\psi^N\). This proves the remainder estimate.

At each fixed order the finite coefficients stabilize exactly once the cutoff includes all right-hand supported occupations. The uniform strong occupation limit carries this estimate to the true propagator on both closed endpoints. Taking the integer \(N\) proportional to \(|\lambda|^{-2}\) with a sufficiently small fixed constant gives an exponentially small upper bound \(O(e^{-c_\psi/|\lambda|^2})\) for the error of this truncation. This is an upper bound on the real-coupling remainder.

## Vacuum coefficient at the maximum occupation

In the interaction picture relative to time \(s\), write
\[
 B_{[s,t]}=-i\int_s^t f(u)B(u)e^{i\nu(u-s)}\,du .
\]
At coupling order \(N\), only \(N\) successive cubic raisings can reach \(e_N\) from \(e_0\). Any quartic uses two coupling orders without increasing the occupation. All raising factors have the same scalar time profile, so the ordered time integral divides its \(N\)th power by \(N!\). The ladder product is \(\prod_{j=1}^N j^{3/2}=(N!)^{3/2}\). Thus in the interaction picture the order-\(N\) component at \(e_N\) is exactly
\[
 B_{[s,t]}^N\sqrt{N!}.
\]
In the Schrödinger picture its absolute value is unchanged by the free phase. This identity holds at every cutoff at least \(N\). If \(B_{[s,t]}\ne0\), the coefficient norms cannot satisfy a bound \(C A^N (N!)^q\) for any \(q<1/2\). Any remainder estimate of smaller factorial order would imply such a coefficient bound by taking \(\lambda\to0\) at each fixed \(N\) after subtracting successive truncations.

A fixed triad and full switching interval can have a vanishing integrated coefficient. The scalar nonvanishing calculation for integer similitudes supplies infinitely many rotated lattice similitudes with unbounded dilation factors and nonzero \(B_{[s,t]}\) for a fixed nonzero smooth compactly supported window over its full support. Indeed if all but finitely many samples vanished, the same entire function would still have more than linearly many zeros, and Fourier inversion would still force the window to vanish. The dilation can therefore be large enough for the quartic positivity used in the occupation evolution. The weak-coupling result is a real-axis asymptotic expansion of the isolated three-mode model. Its complex-coupling continuation and summation remain open. [Scalar all-window nonvanishing](https://github.com/the-omega-institute/trureturing-experiments/blob/e612314e0fb857873602076b3c87a355f57f8909/experiments/quantum-geometry/marked-radiation-all-orders/README.md)


## Replay

    python3 -B ch39-radiation-triad-gevrey.py

The script uses NumPy, SciPy and mpmath. From a standalone copy, supply the switched triad, unswitched propagator, nonplanar scalar tensor and quartic tensor scripts, in that order. [Switched triad](https://github.com/the-omega-institute/trureturing-experiments/blob/f6227d524f58db6356bd770fbe5a21977f29c768/experiments/quantum-geometry/radiation-triad-switched/ch39-radiation-triad-switched.py) · [Unswitched propagator](https://github.com/the-omega-institute/trureturing-experiments/blob/5ab3d5ffebae34a7b01a65c7f6425f7eddcccd66/experiments/quantum-geometry/radiation-triad-propagator/ch39-radiation-triad-propagator.py) · [Nonplanar scalar tensor](https://github.com/the-omega-institute/trureturing-experiments/blob/b954957520092aaef66e47856612e039e71251f2/experiments/quantum-geometry/marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py) · [Quartic tensor](https://github.com/the-omega-institute/trureturing-experiments/blob/3d58ac4e2c2a1eed443b9520050635df0dd8044a/experiments/quantum-geometry/marked-radiation-quartic-wick/ch39-marked-radiation-quartic-wick.py)

The actual-profile replay compares coefficients through order eight across occupation cutoffs. It checks the highest occupation formula through order five, and at the smallest tested real coupling the remainders after orders three, five and seven agree with the first omitted terms to within \(0.1\%\). A separate rotating-phase fixture cancels the free-gap phase while keeping the switch, quartic and instantaneous cubic modulus. It makes the highest occupation coefficient large enough to test through order eight.
