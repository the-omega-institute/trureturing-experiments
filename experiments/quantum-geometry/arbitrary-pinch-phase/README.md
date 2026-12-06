# How the coherent phase changes the computational-pinching threshold

For a balanced coherent Walsh-spin probe with relative phase $e^{i\phi}$, a controlled involution, and fixed computational-basis pinching, the reduced spin–side output is separable exactly when
$$
(1-t^2)M\sin^2\phi\ \ge\ t(M^2-1).
$$
Here $t=1-\eta$ is the retained coherence of the pinching channel and $M$ is the maximum generalized eigenvalue of the two side states. The computational and Walsh bases and the classical whitening preparation are specified in the preceding experiments. [Experiment #1117](https://github.com/the-omega-institute/trureturing-experiments/issues/1117) · [Aligned probe and classical input #1108](../computational-pinch-entanglement/README.md) · [Classical whitening criterion #1091](../walsh-carried-clock/README.md)

## Partial transpose in the filtered side frame

Use the balanced input $(|0\rangle+e^{i\phi}|1\rangle)/\sqrt2$ in the Walsh control basis. Let $A$ be a positive definite side density, $U=U^\dagger=U^{-1}$ the controlled unitary and $B=UAU$. In this basis, computational pinching of the reduced spin–side output mixes the identity and the path swap with respective weights $p=(1+t)/2$ and $q=(1-t)/2$. This is also the reduced output of full specimen computational pinching followed by the spectator trace. The unpinched joint state is

$$
\frac12\begin{pmatrix}
A & e^{-i\phi}AU\\
e^{i\phi}UA & B
\end{pmatrix}.
$$

After pinching and path partial transpose, conjugation by $\operatorname{diag}(I,U)$ gives equal diagonal blocks $(pA+qB)/2$ and upper-right block $(pe^{i\phi}B+qe^{-i\phi}A)/2$. Set $S=(A+B)/2$. The local side filter $S^{-1/2}$ commutes with $U$, sends $A,B$ to $I+D,I-D$, and preserves positivity of the partial transpose in both directions. The Hermitian $D=S^{-1/2}(A-B)S^{-1/2}/2$ satisfies $UDU=-D$ and has eigenvalues in $(-1,1)$.

The filtered partial transpose after the specified conjugation splits over eigenvalues $d$ of $D$. Each $2\times2$ path block has diagonal entries $(1+td)/2$ and upper-right entry
$$
\frac{\cos\phi(1-td)+i\sin\phi(t-d)}2.
$$
The diagonal entries are positive. Four times the determinant of that block is
$$
g(d)=4td+(1-t^2)(1-d^2)\sin^2\phi.
$$
This quadratic is concave in $d$, so the least value on the spectral interval occurs at an endpoint. The spectrum is symmetric because $UDU=-D$. For $t\ge0$, the negative endpoint gives the smaller value. If $M=\lambda_{\max}(B^{-1/2}AB^{-1/2})$, the largest eigenvalue of $D$ is $(M-1)/(M+1)$ because the generalized eigenvalue of the filtered pair on a $d$-eigenvector is $(1+d)/(1-d)$. Substituting the negative endpoint gives the stated inequality.

## Separability and endpoint cases

The same filter on the actual joint output preserves separability in both directions. Pair each eigenvector in an orthonormal basis of the positive eigenspaces of $D$ with its $U$-image in the negative eigenspaces. On $\ker D$, diagonalize $U$. All joint blocks preserve the resulting orthogonal side subspaces of dimension at most two, since they are built from $I,D,U$. A positive partial transpose restricts to each of those blocks. The positive-partial-transpose criterion for a pair of qubits gives a separable decomposition of each normalized two-dimensional side block. The one-dimensional side blocks are product states. Summing the blocks and undoing the side filter gives separability of the original state. Peres's necessity gives the reverse implication. [Peres](https://arxiv.org/abs/quant-ph/9604005) · [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038)

When $M=1$ the side states coincide, and every phase and $0\le t\le1$ gives a separable output. At $t=0$ the output is separable for every $M$. At $t=1$ separability requires $M=1$. For $M>1$, putting $s=\sin^2\phi$, the same criterion gives
$$
t\le \frac{2Ms}{M^2-1+\sqrt{(M^2-1)^2+4M^2s^2}}.
$$
At $s=0$ this requires $t=0$. At $s=1$ it becomes $t\le1/M$, recovering the quadrature phase in the earlier result.

## Exact rational replay

Run from the repository root with Python 3 and its standard library.

```sh
python3 experiments/quantum-geometry/arbitrary-pinch-phase/ch39-arbitrary-pinch-phase.py
```

The replay constructs the controlled output, the swap mixture, and the partial transpose in Gaussian rational arithmetic. For the noncommuting $M=3$ fixture at $\eta=2/3$, the phase $(4+3i)/5$ gives a negative determinant $-32/75$ for the lowest filtered block before restoring the common factor $1/2$. The quadrature phase $i$ gives zero and hence separability at the same strength. For the diagonal side pair with $M=5/2$ and phase $(4+3i)/5$, equality is exact at $\eta=5/6$. The replay checks opposite signs at retained coherences $1/7$ and $1/5$ and checks coincident side states for three phases and both visibility endpoints.
