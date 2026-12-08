# Which material means preserve the frozen Laurent Jacobi identity

Let \(A:\mathbb C[z,z^{-1}]\to\mathbb C\) be complex-linear with \(A(1)=1\). Write \(\widehat f=f-A(f)\), \(D(z^m)=mz^m\), and \(B_A(f,g)=\widehat f D\widehat g-\widehat g D\widehat f\). We classify the normalized means for which the left-nested cyclic sum \(J_A\) of \(B_A\) vanishes on all Laurent polynomials. [Weighted coframe counterexample](https://github.com/the-omega-institute/trureturing-experiments/pull/2005) · [Lean formalization issue #41597](https://github.com/the-omega-institute/trureturing/issues/41597)

The ordinary vector-field bracket \([f,g]=fDg-gDf\) satisfies Jacobi because \(D\) is a derivation. Iterating \(B_A\) adds the term \(-A(B_A(f,g))Dh\) to \([[\widehat f,\widehat g],\widehat h]\). The ordinary terms therefore cancel in the cyclic sum. Let \(a_j=A(z^j)\). The mean of the inner bracket of \(z^i,z^j\) is
\[
A(B_A(z^i,z^j))=(j-i)(a_{i+j}-a_i a_j).
\]
At any third frequency \(k\) distinct from \(i,j\), only the first inner bracket contributes to the \(z^k\) coefficient. The coefficient is \(-k(j-i)(a_{i+j}-a_i a_j)\).

If Jacobi holds, for any unequal \(i,j\) choose \(k\notin\{0,i,j\}\). The isolated coefficient forces \(a_{i+j}=a_i a_j\). For \(i=j\ne0\), use the unequal pairs \((i,-i)\) and \((2i,-i)\) to get \(a_i a_{-i}=1\) and \(a_{2i}a_{-i}=a_i\). They give \(a_{2i}=a_i^2\). The zero pair follows from normalization. Thus \(a_j=a_1^j\) on the integers, with \(a_1\ne0\), and linearity gives evaluation at \(a_1\) on every Laurent polynomial.

Conversely an evaluation at any nonzero complex value makes \(A\) multiplicative. In this case \(A(\widehat f)=0\) and \(A(B_A(f,g))=0\) for all inputs, so all three residual terms vanish. The same proof gives the equivalence between Jacobi and multiplicativity.

## Positive measures on a circle

Suppose \(A(f)=\int_{\mathbb S^1} f(z)\,d\mu(z)\) for a Borel probability measure. If Jacobi holds then \(a_1a_{-1}=1\) and \(a_{-1}=\overline{a_1}\), so \(|a_1|=1\). The normalized second moment about \(a_1\) is
\[
\int_{\mathbb S^1} |z-a_1|^2\,d\mu(z)=1-|a_1|^2=0 .
\]
Thus \(\mu\) is concentrated at \(a_1\); a point mass conversely gives evaluation. Every other probability measure violates Jacobi already in the doubled-frequency coefficient of \((z,z^{-1},z^2)\). In particular every smooth positive coframe lies on the failure side. For the real spatial derivative the same points are selected, since the physical derivative differs by a constant complex factor and the real cyclic operation extends complex-linearly. The field-dependent canonical bracket uses variation terms that are absent from the frozen operation. [Canonical Dirac cancellation](https://github.com/the-omega-institute/trureturing-experiments/pull/1999)

## Replay

    python3 -B ch39-frozen-jacobi-classification.py

The rational replay checks the isolated coefficient on a range of signed triples, vanishing for several evaluation functionals on finite nonmonomial inputs, and the doubled-frequency defect for exact mixtures of antipodal point masses.

[Experiment issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2015)
