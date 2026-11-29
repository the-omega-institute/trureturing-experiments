# Nikiforov’s rank-six symmetric sign matrices

Question 2.20 asks whether the class of real symmetric sign matrices of arbitrary finite order with precisely six equal nonzero singular values is empty. The argument below reduces the full question to a finite verification and rules out every case. [Extrema of graph eigenvalues, Question 2.20 and Proposition 2.14](https://arxiv.org/pdf/1502.00359v1) · [Beyond graph energy, Question 3.12](https://arxiv.org/pdf/1510.02850v2)

## Reduction

Suppose such a matrix $A$ has order $n$. The common nonzero singular value is $n/\sqrt{6}$ because the squared Frobenius norm is $n^2$. Symmetry makes the six nonzero eigenvalues equal to $\pm n/\sqrt{6}$. The integer trace forces three of each sign, so $A^3=(n^2/6)A$ and a positive diagonal entry exists. After bringing it to the first position, simultaneous row and column sign changes make the first row and column all ones.

A nonsingular principal $6\times6$ block $B$ contains this index. Pivot on the first diagonal entry and take a nonsingular principal block of size five in the symmetric Schur complement of rank five. In general, symmetric elimination pivots on a nonzero diagonal entry or on a two-by-two principal block with zero diagonals and a nonzero off-diagonal entry. It continues until the residual rank vanishes. The chosen indices form a nonsingular principal block of size equal to the rank. The full rank identity gives $A=UB^{-1}U^\mathsf{T}$, where $U$ consists of the six columns of $A$ indexed by $B$. Congruence with the nonsingular block and zero residual gives inertia $(3,3)$ for $B$.

Each distinct row type $v_i^\mathsf{T}$ of $U$ belongs to $\{1\}\times\{-1,1\}^5$. The types contain the six rows of $B$ and are pairwise compatible, including self-pairs, in the sense $v_i^\mathsf{T} B^{-1}v_j\in\{-1,1\}$. Enlarge the support to a maximal compatible set containing the same core rows and assign weight zero to the added types. Let $w_i$ be the type frequencies, and let $C=\sum_i w_i v_i v_i^\mathsf{T}=n^{-1}U^\mathsf{T}U$. The cubic equation and full column rank of $U$ give $CB^{-1}C=B/6$.

Set $S_{ij}=v_i^\mathsf{T} B^{-1}v_j$ and $K=\operatorname{diag}(\sqrt w) S \operatorname{diag}(\sqrt w)$. On the normalized type-indicator vectors, $A/n$ is represented by $K$, with additional zero rows and columns for types assigned weight zero. The matrix $6K^2$ is an orthogonal projection, and $(K^2)_{ii}=w_i$, so $0\le w_i\le1/6$. The two classes of signs $S_{ii}=\pm1$ each have total weight $1/2$ because $\operatorname{tr}(K)=0$. Each class therefore contains at least three types.

The matrix $C$ is positive definite because $U$ has full column rank. For $H=C^{-1/2}BC^{-1/2}$, the identity gives $H^{-1}=H/6$, so the spectrum of $H$ lies in $\{-\sqrt{6},\sqrt{6}\}$. Congruence yields $C\pm B/\sqrt{6}\succeq0$. In particular, $C\pm(408/1000)B\succeq0$ since $6\cdot408^2<1000^2$.

## Exact verification

Each certificate combines finitely many inequalities obtained by evaluating one of the two positive semidefinite matrices on an integer vector $x$. A test vector $x$, sign $\sigma$ and positive integer multiplier give the inequality

$$
\sum_i (x^\mathsf{T} v_i)^2 w_i \ge -\sigma (408/1000)x^\mathsf{T} Bx .
$$

Within either sign class, the maximum of the combined linear expression is at most one sixth of the sum of its three largest coefficients. The certificates contradict this bound after clearing denominators.

Run `python3 verify_separators.py` from this directory using Python 3.12 or newer. The verifier uses only the standard library and integer and rational arithmetic. It exhausts the 32,768 normalized cores modulo the 120 permutations fixing the first index. The 14,179 cores of inertia $(3,3)$ give 169 orbits and 2,827 maximal compatible extensions. Ten violate the sign-class cardinality requirement. The other 2,817 have exact strict certificates, with minimum integer margin 20,585,214,848 under the verifier’s scaling.

The optional generator runs with NumPy and SciPy using `python3 separate.py`. Its floating-point search supplies the separating vectors and multipliers. The standalone verifier checks the enumeration and every certificate independently of the generator.

Independent mathematical review reproduced the exact check. The Lean proof and frozen delivery are pending. GPT Pro via NyxID identified the problem and the principal-core reduction. Codex CLI derived and checked the positive semidefinite obstruction and the integer certificates.
