# A signed Wick smearing with two Fourier cutoff limits

Take the fixed-clock equal-weight Wick density on the marked Fourier ray. For the real spatial test \(f(x)=2\cos x\), its one-particle operator on smooth mean-zero functions has deficiency indices \((2,2)\). Sharp even and odd Fourier cutoffs converge in strong resolvent sense to two distinct self-adjoint extensions. The same separation holds on Fock space. [Mixed Wick density](https://github.com/the-omega-institute/trureturing-experiments/tree/1e968ce9e000e503e11c7b799df2c74a1e417f79/experiments/quantum-geometry/mixed-wick-density) · [Research issue #1897](https://github.com/the-omega-institute/trureturing-experiments/issues/1897)

## Fourier blocks and endpoint traces

Suppress the common positive scale \(2b\). Since \(|D|e^{inx}=|n|e^{inx}\) and the zero mode is omitted, the Fourier matrix of \(|D|M_{2\cos x}|D|\) splits into two identical blocks on the positive and negative modes. Each block is the real Jacobi matrix \(J\) on \(\ell^2(\mathbb N_{\ge1})\), with off-diagonal entries \(a_n=n(n+1)\) and zero diagonal. The matrix acts initially on finite sequences. Finite sequences are a graph core for its restriction to rapidly decreasing sequences, since the coefficients grow quadratically and Fourier truncation converges in every weighted norm on a rapidly decreasing sequence. The adjoint of the finite-sequence operator is the maximal Jacobi operator \(J_{\max}\), on sequences with the matrix action in \(\ell^2\). This follows by testing the adjoint against the coordinate vectors and then summing against each finite test vector. [General limit-circle Jacobi framework](https://www.mathjournals.org/jot/2023-089-001/2023-089-001-005.html)

For \(u\) in this maximal domain, put \(v_n=nu_n\) and \(v_0=0\). Then
\[
 v_{n+1}+v_{n-1}=(J_{\max}u)_n/n.
\]
The right side is summable by Cauchy–Schwarz. The recurrence therefore has finite traces
\[
 \alpha(u)=\lim_{j\to\infty}(-1)^j v_{2j+1},
 \qquad
 \beta(u)=\lim_{j\to\infty}(-1)^j v_{2j+2}.
\]
Indeed the successive increments in either signed subsequence are, up to a sign, terms of the summable right side. Taking the boundary limit in finite summation by parts gives
\[
 \langle J_{\max}u,w\rangle-\langle u,J_{\max}w\rangle
 =\beta(u)\overline{\alpha(w)}-\alpha(u)\overline{\beta(w)},
\]
where the inner product is linear in its first entry. Both trace coordinates are independent. The sequences with signed odd values \(v_{2j+1}=(-1)^j\), zero even values, and with signed even values \(v_{2j+2}=(-1)^j\), zero odd values, respectively, give \(u_n=v_n/n\) in the maximal domain with traces \((1,0)\) and \((0,1)\). Their matrix actions are supported at most at the first mode.

Consequently \(J_\alpha=J_{\max}|_{\alpha=0}\) and \(J_\beta=J_{\max}|_{\beta=0}\) are self-adjoint. Each is symmetric by the boundary identity. A vector in its adjoint domain lies in the maximal domain because the extension contains the finite sequences. Testing the boundary identity against the solution with the complementary nonzero trace then forces the same zero trace for the adjoint vector. The two extensions differ by their domains.

## Deficiency and the two resolvent limits

For any \(z\) off the real axis, solve the homogeneous eigenvalue recurrence with \(v_0=0\), \(v_1=1\):
\[
 \binom{v_{n+1}}{v_n}=
 \begin{pmatrix}z/n^2&-1\\1&0\end{pmatrix}
 \binom{v_n}{v_{n-1}} .
\]
The free matrix is a unitary rotation. At step \(n\) the perturbation has norm \(|z|/n^2\). The successive products have norms bounded by \(\prod_{n\ge1}(1+|z|/n^2)<\infty\). Thus the solution \(h_n=v_n/n\) is in \(\ell^2\) with \(J_{\max}h=zh\). There is one such independent solution at each \(z\) in each block because the left endpoint fixes \(v_0=0\). This yields the deficiency indices \((2,2)\) for the two-block operator. The boundary identity for \(h\) gives
\[
 \operatorname{Im}\bigl(\beta(h)\overline{\alpha(h)}\bigr)
  =\operatorname{Im}(z)\|h\|_2^2.
\]
In particular neither trace of \(h\) vanishes.

Let \(J_N=P_NJP_N\) on one block, extended by zero on the unused modes. Set \(u=(J_\alpha-z)^{-1}g\) for \(g\in\ell^2\) and take \(N\) even. The vector
\[
 u^{(N)}=P_N\left(u-\frac{u_{N+1}}{h_{N+1}}h\right)
             -z^{-1}(I-P_N)g
\]
equals \((J_N-z)^{-1}g\). The expression inside \(P_N\) solves the forced recurrence and vanishes at \(N+1\). The denominator is nonzero since its vanishing would give a nonreal eigenvalue of the finite real symmetric matrix. Since \(N+1\) is odd, the ratio in the formula tends to zero by \(\alpha(u)=0\), \(\alpha(h)\ne0\). Both projection errors tend to zero in norm. This proves strong convergence of the even resolvents. For \(N\) odd, use \(u=(J_\beta-z)^{-1}g\) and the even trace to get the other strong limit. Both limits act on the corresponding positive and negative blocks. The full sequence has no strong resolvent limit.

On the chosen Fock factor the one-particle parity limits lift via the unitary groups and their symmetrized tensor powers, as for the nonnegative density. The resulting second quantizations differ already on the one-particle sector. Thus a generic definition by one sharp Fourier cutoff sequence cannot extend the fixed-clock nonnegative construction to all real spatial tests. This example fixes one spatial projection and says nothing about alternative regulators for general signed tests or the full spacetime observable.

## Replay

The Python standard-library replay uses rational arithmetic at spectral parameter \(i\) to verify the finite one-particle resolvent and the separation of the two cutoff sequences on the first Fourier mode.

~~~sh
python3 -B ch39-signed-wick-cutoff.py
~~~
