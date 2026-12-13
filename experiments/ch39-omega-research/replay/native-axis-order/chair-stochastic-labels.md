# How often may a Chair44 detector misread the Dirichlet probe?

Observe the corner-column labels on integer shells and retain the registered positive arcs \(A_n=\int_n^{n+1}2/(t^2+2)\,dt\). The ideal detector accepts precisely native label 21, selecting the identity class of the odd residues modulo eight. A calibrated stochastic detector instead accepts shell \(n\) with a Bernoulli reading \(B_n\). At odd shells, its acceptance probabilities depend on the actual labels 21, 78, 83 through three fixed rates \(a,b,c\), respectively. The label word therefore gives rates \((a,c,b,c)\) in residue order \((1,3,5,7)\). Allow arbitrary acceptance probabilities at even shells. Assume the readings for different shell indices are independent. The shell heights, weights \(\Lambda(n)\), and arcs are supplied exactly in this model. [Actual period and Dirichlet criterion](chair-column-characters.md)

With \(S=a+b+2c\), use the observable and calibrated main term
\[
E_B(x)=\sum_{n>x}\Lambda(n)A_n B_n-\frac{S}{2x}.
\]
Suppose a true 21 is missed with probability at most \(\delta\) and each other odd label is accepted with probability at most \(\delta\). If \(0\le\delta<1/3\), then with probability one each of the eventual one-sided error bounds
\[
E_B(x)\ge -C x^{-3/2}\log^2(2x),\qquad
E_B(x)\le C x^{-3/2}\log^2(2x)
\]
is equivalent to the critical-line condition for every Dirichlet function of modulus eight, using its underlying primitive function. Each bound permits its own finite, realization-dependent \(C\) and threshold. The threshold \(1/3\) is sharp for retaining a strictly positive coefficient for every character throughout the whole rate box. At that endpoint the conductor-four character can vanish from the analytic observable.

## Calibrated means and visible zeros

Let \(\mu_n=\mathbb E B_n\). In the character basis (principal, conductor four, and the two primitive conductor-eight characters), the Fourier coefficients of the odd-sector rates are
\[
\tfrac14\bigl(S,\ a+b-2c,\ a-b,\ a-b\bigr).
\]
This follows by multiplying the four sign rows of the actual period calculation by \((a,c,b,c)\). The main term from the principal coefficient is \(S/(2x)\). Even prime powers are exactly \(2^k\), so their contribution with any bounded rates is \(O(x^{-2})\). The Dirichlet transform of the even part is holomorphic in \(\Re s>-2\) by geometric convergence.

For the stated rate box, \(a\ge1-\delta\), \(0\le b,c\le\delta\). Thus \(a+b-2c\ge1-3\delta\), \(a-b\ge1-2\delta\), and \(S\ge1-\delta\). All four logarithmic-derivative coefficients consequently have the same strict sign in the arithmetic transform. At a zero shared by any of the four functions the positive weighted multiplicities add. The fixed-modulus partial-summation argument, real-axis nonvanishing of the three nonprincipal characters, and one-sided Mellin–Landau converse in the calibrated ideal experiment now apply with these four Fourier coefficients. Explicitly, after the replacement \(A_n=2n^{-2}+O(n^{-3})\), the singular part is minus twice their weighted sum of \(L'(s+2,\chi)/L(s+2,\chi)\). At its real pole the principal term cancels the Mellin transform of \(S/(2x)\). This proves the claimed equivalence for the expected reading. For the endpoint example \((a,b,c)=(2/3,0,1/3)\), the conductor-four coefficient is zero. A zero of that function which belongs to none of the remaining functions would leave no pole from this channel. This is an exact loss of a coefficient in the observer and does not assume a zero off the critical line. [One-sided analysis and frozen input](chair-column-characters.md)

The three strict OmegaMath roots check the two algebraic margin decompositions in arbitrary integer units and the denominator-three endpoint. They replay through 171 transitive declarations with zero axioms. The common-sign deduction over the real rate box uses the displayed inequalities. [Strict identities](OmegaChairSensor.lean) · [Replay](ReplayChairSensor.lean)

## One observation history

Put \(Y_n=\Lambda(n)A_n(B_n-\mu_n)\). The centered readings are independent and the weighted series is absolutely convergent by Chebyshev summation. In the dyadic block \([2^j,2^{j+1})\),
\[
\sum \operatorname{Var}Y_n\ll 2^{-4j}\sum_{n<2^{j+1}}\Lambda(n)^2
  \ll 2^{-3j}(j+1).
\]
The last bound uses \(\Lambda(n)\le\log n\) and \(\sum_{n\le x}\Lambda(n)\ll x\). Kolmogorov's maximal inequality bounds the probability that any initial partial sum of a block exceeds \(2^{-3j/2}(j+1)^{1+\epsilon}\) in absolute value by \(O((j+1)^{-1-2\epsilon})\). For fixed \(0<\epsilon<1\) this bound is summable. Borel–Cantelli therefore gives the maximal partial-sum bound in every sufficiently late block, almost surely. A remaining segment within one block is a difference of two initial sums. Adding the geometrically decreasing bounds for subsequent blocks gives for all sufficiently large real cutoffs
\[
\left|\sum_{n>x}Y_n\right|=O_\omega\bigl(x^{-3/2}\log^{1+\epsilon}(2x)\bigr).
\]
It follows on this event of probability one that either one-sided test on the observed history is equivalent to the corresponding test on the expected reading. Independence concerns distinct shell measurements. Arbitrary correlated readings would need a separate maximal fluctuation bound.
