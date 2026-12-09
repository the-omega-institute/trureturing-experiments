# The genuine radiation quartic confines the isolated triad

Fix a positive conformal time \(t\) in the marked ADM radiation scalar chart. Retain the three oriented traveling-wave modes of a noncollinear lattice triad, with their cubic and quartic coefficients from the reduced Hamiltonian. Use exactly the pure degree-four Wick ordering for the quartic and put its coefficient at order \(\lambda^2\), with the cubic at order \(\lambda\). This test is autonomous at the chosen reading. [Quartic scalar kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/3d58ac4e2c2a1eed443b9520050635df0dd8044a/experiments/quantum-geometry/marked-radiation-quartic-wick/README.md) · [Isolated cubic domain test](https://github.com/the-omega-institute/trureturing-experiments/pull/2263)

For every fixed triad shape and all sufficiently large lattice dilations, the actual quartic diagonal is strictly positive at the highest occupation degree. Adding it gives a unique self-adjoint closure on the finite occupation core for every nonzero real \(\lambda\), with compact resolvent. In a normalized small-coupling range specified below, the hard occupation limit is unique uniformly in coupling and dilation. The normalized weak-coupling limit holds in norm resolvent sense.

## Coefficients on the occupation ladder

Write \(k_1+k_2+k_3=0\), \(r_i=|k_i|\), \(C=|k_1\times k_2|^2>0\), and dilate every \(k_i\) by the positive integer \(L\). The free diagonal on \(|n,n,n\rangle\) is \(\nu_L n=cL(r_1+r_2+r_3)n\), with \(c=1/\sqrt3\). Select a mode phase to make the cubic coefficient \(B_L>0\). Its occupation action is the symmetric tridiagonal term with weight \(B_L(n+1)^{3/2}\). A momentum-conserving quartic supported on these three oriented modes has equal signed occupation increments in all three modes. A nonzero common increment would require at least three slots, and the parity of its total absolute increment must agree with the even degree four. The smallest possible nonzero even common increment requires six slots. Thus all quartic monomials preserve the individual occupations.

The number-preserving quartic is therefore diagonal. For distinct modes its coefficients \(q_{ij,L}\) multiply \(n_i n_j\), and for equal modes \(q_{ii,L}\) multiplies \(n_i(n_i-1)\). On the vacuum ladder write the diagonal as \(\alpha_L n^2+\beta_L n\), so \(\alpha_L=\sum_{i\le j}q_{ij,L}\) and \(\beta_L=-\sum_i q_{ii,L}\).

Let \({\cal V}=(2\pi)^3\), \(M=M_P\), \(a=a_{\rm rad}t\), and \(d=M^2a/(2h)\) with \(h\) the proper-time Hubble rate. In the leading quadratic trace for two normalized real waves, the cross term is
\[
 \frac{d^2}{2h M^2 V}|p\times q|^2 u_p u_q,\qquad V=a^3 .
\]
For distinct nonparallel inputs of radii \(P,Q\), the mean square of the gradient of their product has four Fourier contributions. The sum of their derivative weights is \(2|p+q|^2+2|p-q|^2=4(P^2+Q^2)\). The leading oscillator intensity of a wave of radius \(P\) is \(L_\chi^2 cP/(2{\cal V})\), with \(L_\chi=(3Mc a_{\rm rad})^{-1}\). Inserting these values into the leading pressure term \(2\int|\nabla T_{2,\mathrm{lead}}|^2/(9sa)\), \(s=4M^2 a/t^2\), gives
\[
 q_{ij,L}=\frac{t^{10} C^2}{31104 M^2 a_{\rm rad}^2{\cal V}}\,
       r_i r_j(r_i^2+r_j^2)L^{12}+O(L^{11}),\qquad i\ne j .
\]
Every same-mode contribution has zero leading scalar area, so \(q_{ii,L}=O(L^{11})\), even after the repeated-mode normalization. The remainder estimates are uniform on compact positive-time intervals at fixed triad shape. The earlier all-creation symbol, with its full distinct-mode normalization, similarly gives
\[
 \frac{B_L^2}{\nu_L}=
 \frac{t^{10} C^2}{124416 M^2 a_{\rm rad}^2{\cal V}}\,
   (r_1+r_2+r_3)r_1r_2r_3\,L^{12}+O(L^{11}).
\]
[Leading all-creation symbol](https://github.com/the-omega-institute/trureturing-experiments/blob/29135e382103a7c8a287f68146d5adfd25edc82c/experiments/quantum-geometry/marked-radiation-dyson-vacuum/README.md) · [Leading quartic pressure square](https://github.com/the-omega-institute/trureturing-experiments/blob/3d58ac4e2c2a1eed443b9520050635df0dd8044a/experiments/quantum-geometry/marked-radiation-quartic-wick/README.md)

The limiting normalized quadratic diagonal is consequently
\[
 \lim_{L\to\infty}\frac{\alpha_L\nu_L}{B_L^2}
   =4\frac{\sum_{i\ne j} r_i^2/r_j}{r_1+r_2+r_3}\ge 8.
\]
For each unordered pair \(i,j\), the excess of \(r_i^2/r_j+r_j^2/r_i\) over \(r_i+r_j\) is \((r_i+r_j)(r_i-r_j)^2/(r_i r_j)\). Equality holds precisely at equal radii, which is attained by \((1,1,0),(-1,0,1),(0,-1,-1)\) on the integer lattice. The normalized linear quartic coefficient \(\beta_L\nu_L/B_L^2\) tends to zero. These limits use fixed shape and simultaneous dilation.

## Uniform small-coupling coercivity

Use the common occupation basis and divide the Hamiltonian by \(\nu_L\). Set \(x=|\lambda|B_L/\nu_L\), \(\kappa=\alpha_L\nu_L/B_L^2\), and \(b=\beta_L\nu_L/B_L^2\). A diagonal phase can absorb the sign of \(\lambda\) in the off-diagonal term. Write \(n\) for the diagonal number and \(J\) for the cubic shift with weights \((n+1)^{3/2}\). The normalized operator is
\[
 h_L(x)=n+xJ+x^2(\kappa n^2+b n).
\]
After increasing the threshold of \(L\), \(\kappa\ge4\), \(|b|\le1\), and \(\kappa\) is uniformly bounded above at fixed shape. For finite sequences the absolute off-diagonal form is at most the expectation of \(x[n^{3/2}+(n+1)^{3/2}]\). If \(0\le x\le1/4\), then
\[
 \begin{split}
 x[n^{3/2}+(n+1)^{3/2}]
 &\le 2xn^{3/2}+\tfrac32 x\sqrt{n+1}\\
 &\le 2x^2 n^2+\tfrac12 n+\tfrac38+\tfrac3{16}n .
 \end{split}
\]
The last bound uses the square inequality and \(\sqrt{1+n}\le1+n/2\). The linear quartic coefficient can reduce the diagonal by at most \(n/16\). Therefore
\[
 h_L(x)\ \ge\ \tfrac14 n+2x^2n^2-\tfrac38
\]
in the stated uniform range. At fixed nonzero \(x\), the \(n^2\) diagonal is self-adjoint on \(D(n^2)\). The cubic shifts have arbitrarily small relative bound with respect to this diagonal, since their amplitudes grow as \(n^{3/2}\). Kato–Rellich gives self-adjointness on \(D(n^2)\), with the finite span as a core. This argument applies for all fixed \(x>0\) when \(\kappa>0\). At \(x=0\) the operator is \(n\) on its usual domain.

## Occupation and weak-coupling limits

Let \(P_K\) project on \(0\le n\le K\). For comparison on one Hilbert space extend the finite compression by the free diagonal \(n\) on \((1-P_K)\ell^2\). This choice keeps the same form bound \(\tfrac14 n-\tfrac38\), independent of the dilation and of \(0\le x\le1/4\). The closed full operator satisfies the same bound. For \(z\notin\mathbb R\), the resolvent bound and \(h(h-z)^{-1}=I+z(h-z)^{-1}\) then give a uniform \(D(n^{1/2})\) estimate. With either the full or padded operator,
\[
 \|(1-P_K)(h-z)^{-1}\|\le C_z (K+1)^{-1/2} .
\]
Applying the estimate at \(\bar z\) gives the right-sided tail bound as well. Each of these resolvents is compact.

Now let \(K\to\infty\) along any sequence with coefficients \((x,\kappa,b)\) in the bounded range above. On any subsequence with convergent parameters, the full operator and its padded truncation both converge on each finite sequence to the same limiting Jacobi operator. The limiting operator is self-adjoint with finite core even if its coupling is zero. To see the resulting strong resolvent convergence, take the dense range of the limiting \(h-z\) on its core. On this range the resolvent difference is bounded by \(1/|\operatorname{Im}z|\) times the difference of generator values on the core. The two-sided tail estimate upgrades this convergence to norm resolvent convergence by taking finite blocks. Parameter compactness proves uniformity of the occupation limit across sufficiently large dilations and the stated normalized coupling range. The same core and tail argument for \(x\to0\) gives norm resolvent convergence to \(n\), uniform over the same dilation family. For increasing dilation the restriction \(x\le1/4\) requires the physical \(|\lambda|\) to scale at most as \(L^{-11/2}\).

The weak-coupling convergence has rate \(O(x)\) at the common real resolvent point \(-1\). Write \(R_x=(h_L(x)+1)^{-1}\) and \(W=1+n\). The stronger form bound gives uniform bounds for \(W^{1/2}R_x\) and \(xnR_x\), hence also for their adjoints. The weighted shift \(W^{-1/2}J R_0\) is bounded because its weights have net order \(-1/2+3/2-1=0\), and \(nR_0\) is bounded. On finite sequences the resolvent identity splits the difference into the three terms
\[
 -x(R_xW^{1/2})(W^{-1/2}J R_0)
 -x\kappa(R_x xn)(nR_0)
 -x^2 bR_x(nR_0).
\]
Their uniform bounds extend the identity by density and yield \(\|R_x-R_0\|=O(x)\).

This argument concerns the autonomous three-mode Hamiltonian with terms through quartic order at a fixed conformal reading. The cutoff and dynamics for the full time-dependent interacting model remain open.


## Replay

    python3 -B ch39-radiation-triad-quartic-stability.py

The replay uses NumPy and mpmath and the adjacent [full scalar tensor row](https://github.com/the-omega-institute/trureturing-experiments/blob/b954957520092aaef66e47856612e039e71251f2/experiments/quantum-geometry/marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py) and [quartic tensor replay](https://github.com/the-omega-institute/trureturing-experiments/blob/3d58ac4e2c2a1eed443b9520050635df0dd8044a/experiments/quantum-geometry/marked-radiation-quartic-wick/ch39-marked-radiation-quartic-wick.py). From a standalone copy, supply those two paths in that order. It evaluates the complete cubic and quartic symbols of equilateral, right and scalene triads in unit background, including equal-mode polarization factors. At dilation \(512\) the normalized quadratic coefficients are \(8.00035\), \(8.68750\), and \(9.27477\), approaching the predicted \(8\), \(8.68629\), and \(9.27458\). It also checks a sampled diagonal form bound through occupation \(2047\) and the vacuum cutoff resolvent for a fixed small normalized coupling.
