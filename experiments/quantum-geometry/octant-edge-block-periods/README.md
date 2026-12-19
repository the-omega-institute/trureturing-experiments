# Finite period check on the quadratic octant edge

For the root-edge rule with $\lambda=\sqrt{2}-1$, this replay checks every primitive mixed block word of length 2 through 36. Each block represents two identical edge steps. No word satisfies the cycle trace equation, so there is no mixed cycle of period at most 72 over $\mathbb Q(\sqrt{2})$. The step-by-step height argument forces every mixed cycle over that field to have even runs, including across the cyclic boundary. It therefore suffices to check the block words. [Finite-period question](https://github.com/the-omega-institute/trureturing-books/issues/9513) · [Even-run proof](https://github.com/the-omega-institute/trureturing-books/issues/9601)

From the repository root, use a C++20 compiler with thread support.

```sh
c++ -std=c++20 -O3 -pthread experiments/quantum-geometry/octant-edge-block-periods/replay.cc -o /tmp/octant-edge-block-periods
/tmp/octant-edge-block-periods
```

The replay prints the number of primitive rotation classes and the number of matches at each block length. Its final line is `3933898962 primitive mixed block words, 0 matches`.

## Trace comparison

Let $\theta=1+\sqrt2$ and write $\theta^j=u_j+v_j\sqrt2$. For a word of $m$ blocks, the block reduction represents the trace equation in positive integer matrices
$$
a=\begin{pmatrix}3&1\\1&1\end{pmatrix},\qquad
b=\begin{pmatrix}1&1\\1&3\end{pmatrix}.
$$
The transformation uses the adjugate, which reverses the word. Reversal preserves the set of primitive rotation classes. Each pair of matrices has even entries. The replay divides each complete pair by two, so it compares the scaled trace $\operatorname{tr}(W)/2^{\lfloor m/2\rfloor}$ with $2u_j$ for even $m$ and $4v_j$ for odd $m$. The target index satisfies $0\le j\le m$ and $j\equiv m\pmod2$. The range follows by writing the two original eigenvalues as $\theta^k$ and $\theta^{2m-k}$ and setting $j=|m-k|$. Integrality of the scaled trace gives the parity condition. [Integer block reduction](https://github.com/the-omega-institute/trureturing-books/issues/9603)

The binary Lyndon generator visits one word in each primitive rotation class. The program checks the number visited at each length against the primitive-word recurrence. All matrices and targets are evaluated as integers. The search uses ten worker threads. A positive match would be printed with its word and would cause a nonzero exit status. The bound of 72 is finite, and the general block trace equation remains open.
