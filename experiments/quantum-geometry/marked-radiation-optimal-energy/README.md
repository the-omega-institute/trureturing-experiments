# The sharp free-energy power for the smooth marked scalar cubic

The closed first-order three-scalar cubic in the marked ADM radiation model contains the \(11/2\) power domain of the free energy on the full Fock space. Sharp momentum cutoffs converge strongly on this domain. This is the smallest exponent with that domain inclusion. [Research issue #2211](https://github.com/the-omega-institute/trureturing-experiments/issues/2211) · [One-particle asymptotic](https://github.com/the-omega-institute/trureturing-experiments/pull/2201) · [Number and energy bounds](https://github.com/the-omega-institute/trureturing-experiments/pull/2210)

## A column with one lower-frequency daughter

Use the three-scalar projection of the pure marked radiation barotrope, fixed material density, homogeneous log-volume clock, and fixed linear scalar curvature variables on the flat three-torus. Let \(f\) be a nonzero real compact smooth function at positive conformal times. The operator \(T_f\) is the integrated Wick cubic in the free interaction picture, with first coupling derivative \(-iT_f\). The free energy is \(H_0=d\Gamma(c|k|)\) with \(c=1/\sqrt3\) and nonzero lattice momenta.

Consider the one-to-two part \(B\) with nonzero momenta \(p+q=k\), lengths \(K,P,Q\), and lengths ordered as \(Q\le P\). Write \(\delta=P+Q-K\ge0\), and partition the frequency difference \(c\delta\) into intervals \([j,j+1)\), \(j\ge0\). In the near part \(\delta\le K\), take dyadic momentum bands \([L,2L)\) for the parent, \([L',2L')\) for the higher daughter, and \([M,2M)\) for the lower daughter, with all radii at least one. Then \(L'\) is comparable to \(L\) and \(M\lesssim L\), since \(K/2\le P\le2K\).

Set \(q_\parallel=q\cdot k/K\) and \(q_\perp=q-q_\parallel k/K\). Projecting \(p=k-q\) onto \(k/K\) gives \(P\ge K-q_\parallel\), so \(Q-q_\parallel\le\delta\). This gives the refined angular estimate
\[
   |k\times q|^2=K^2(Q-q_\parallel)(Q+q_\parallel)
       \le 2 K^2 Q\,\delta .
\]
The scalar angular coefficient and remainder estimates give, before time smearing and after any fixed number of time derivatives,
\[
   |A_{k;p,q}|\le C \sqrt{KPQ}\,
     \bigl(|k\times q|^2(1+\delta)+(K+\delta)^3\bigr)
\]
on compact positive time intervals. The constant may depend on the time derivative. Combining the refined angular bound with \(K,P\asymp L\), \(Q\asymp M\) shows \(|A_{k;p,q}|\le C L^4 M^{1/2}(1+\delta)^b\) for some fixed \(b\). Repeated integration against \(f(t)e^{ic\delta t}\) gives any inverse power of \(1+j\), with the subsequent constants depending on that power and on \(f\). These bounds include the zero-frequency shell using the compact time integral directly. [Scalar cubic angular terms and remainder](https://github.com/the-omega-institute/trureturing-experiments/pull/2201)

For a fixed parent and lower-daughter band, all possible \(q\)'s in the shell lie in a cylinder of longitudinal length \(O(M)\) and transverse radius \(O(\sqrt{M(1+j)})\). The length follows from \(|q_\parallel|\le Q<2M\), and the transverse estimate follows from the same inequality. Enlarging by the radius of a unit lattice cube bounds the number of points by \(C M^2(1+j)\), uniformly in the parent direction. Each ordered-pair column is supported on total momentum \(k\). Cauchy–Schwarz within the column and the orthogonality of different \(k\)'s give the bounded operator estimate
\[
  \|B_{j,L,L',M}\|\le C_b L^4 M^{3/2}(1+j)^{-b}
\]
for any \(b>0\). The band restriction on the two children is interpreted symmetrically. The occupation normalization contributes a bounded factor even when the children are the same mode.

## Lifting a localized column

Decompose the Fock space into the joint eigenspaces of the number operators for all dyadic momentum bands. A fixed parent/child band choice changes the band occupations by a fixed vector. Different incoming occupation vectors of the bands therefore give orthogonal outputs for this choice.

On an occupation block, annihilate the parent factor in its own band, insert the localized two-output kernel, and symmetrize separately in the two output bands. If the band occupations on the input are \(\nu_L,\nu_{L'},\nu_M\), this gives the norm bound
\[
 C\sqrt{\nu_L(\nu_{L'}+2)(\nu_M+2)}\,\|B_{j,L,L',M}\|.
\]
Indeed annihilation in the parent band gives \(\sqrt{\nu_L}\). Each creation adds the square root of the updated occupation in its own band, with a factor at most two inside the square root when the two children share a band. If the parent band coincides with a child band the annihilation first decreases that band's occupation. The tensor symmetrizers have norm one. This proves the bound both when all bands differ and when some coincide. The reverse channel is the adjoint of this band map. Starting from the higher-particle side it has the same type of bound using its two annihilated occupations and its created occupation plus at most two.

Restrict the incoming total free energy to \([E,E+1)\) with \(E\) a nonnegative integer. In the raising map \(c K\le E+1\) on a contributing block. In the reverse map \(c(P+Q)\le E+1\), so \(cK\le E+1\) there as well. All active band scales in the near part are thus \(O(1+E)\). The occupation in a band of radius \(R\) satisfies \(\nu_R\le (E+1)/(cR)\). Combining the three number factors with the localized column gives the bound
\[
   C_b(1+E)^{3/2} L^3 M (1+j)^{-b}
\]
on the energy bin, since \(L'\asymp L\). Orthogonality of distinct band occupation blocks permits using this bound without a factor for their number. For each \(L\) there are a bounded number of possible \(L'\). Summing dyadically over \(M\lesssim L\) gives \(O(L)\), and summing \(L^4\) over \(L\lesssim 1+E\) gives \(O((1+E)^4)\). Hence both the near raising and lowering maps for a fixed detuning shell have norm at most \(C_b(1+E)^{11/2}(1+j)^{-b}\) on the energy bin.

For the far part \(\delta>K\), all three momenta on a fixed detuning shell are \(O(1+j)\). Their coefficients and all time derivatives have polynomial growth, and the number of outgoing pairs per parent is \(O((1+j)^3)\). Smooth time smearing and the orthogonality of momentum columns give \(\|B_{j,\mathrm{far}}\|\le C_b(1+j)^{-b}\) for every \(b\). The raising and lowering bounds with the entire number operator now suffice, since \(\mathcal N\le H_0/c\) and the factors grow only as \((\mathcal N+1)^{3/2}\).

## Assembly and sharpness

For a fixed \(j\), the raising map shifts free energy by an amount in \([j,j+1)\), and the reverse map shifts by its negative. The images of the unit energy bins can overlap only a bounded number of times. Squaring the norm after summing over energy bins therefore costs a constant independent of \(j\). Summing the resulting operator bounds over \(j\), with \(b>1\), gives \(\|T_f\psi\|\le C_f\|(1+H_0)^{11/2}\psi\|\) for the two mixed creation-annihilation terms. The triple-creation vacuum column is square summable because its mismatch is the sum of its positive free frequencies. The triple-creation block and its adjoint have the number bound \(C_f(\mathcal N+1)^{3/2}\), which fits the same energy estimate. This proves the bound for the full cubic.

All these estimates hold uniformly when the three interaction momenta are sharply cut off. They use restricted columns and kernel norms, and the energy shifts remain in the same intervals. The cutoff operators converge in norm on finite occupation vectors. The finite occupation span is dense in \(D((1+H_0)^{11/2})\) in its energy norm. Thus the strong limit on this domain lies in the closure of the symmetric cubic.

Conversely, on unit one-particle inputs \(|k\rangle\) the squared two-particle column grows as a positive constant times \(|k|^{11}\). Any smaller free-energy exponent fails the uniform operator estimate on these inputs. If the full domain \(D((1+H_0)^r)\) with \(r<11/2\) were contained in the closure, the closed graph theorem applied with the graph norm \(\|\psi\|+\|(1+H_0)^r\psi\|\) would give that uniform estimate. This proves optimality of \(11/2\) among pure energy powers. The maximal many-particle domain and a cutoff-free nonlinear propagator remain open.

## Replay

    python3 -B ch39-marked-radiation-optimal-energy.py

The Python replay uses NumPy. It checks exact integer detuning inclusion against 70-digit direct distance comparisons on small fixtures. On axial and oblique bands it verifies the transverse bound and records the corresponding integer counts. Exact occupation tests cover distinct and repeated daughters and show that occupations in unrelated bands leave the localized factors unchanged.
