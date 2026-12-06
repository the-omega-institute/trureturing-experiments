# Exact Walsh whitening and surviving path–clock entanglement

The same controlled involution supports two different preparations. A classical Walsh label selects a conditional clock state for exact heralded whitening. A coherent balanced path input gives a bipartite state whose entanglement can survive pinching. For positive definite clock states related by the involution, separability and positive-probability whitening can occur together exactly when the pinching strength is at least $2-\sqrt2$ and the clock contrast lies in the interval below. [Experiment #1098](https://github.com/the-omega-institute/trureturing-experiments/issues/1098)

## The two thresholds

Let $A$ be a trace-one positive definite side state in finite dimension. Let $U=U^\dagger=U^{-1}$, put $B=UAU$, and let $t=1-\eta$ be the retained path coherence. Work first with $0<\eta<1$. Define $M=\lambda_{\max}(B^{-1/2}AB^{-1/2})$. Conjugation by $U$ identifies the pencil $(A,B)$ with $(B,A)$, whose generalized eigenvalues are reciprocal to those of $(A,B)$. The smallest generalized eigenvalue is therefore $1/M$, and $M\ge1$.

For the classical preparation, the specimen starts in the pinched Walsh state for a label $(s,j)$ and the side register independently carries $A$ if $s=0$ and $B$ if $s=1$. Exact whitening means balancing the two spin weights while preserving their conditional spectator distributions. The specimen's matching and opposite spin have probabilities $P=1-\eta/2$ and $Q=\eta/2$. The established projective criterion requires the ratio of the two extreme generalized eigenvalues to be at least $(P/Q)^2$. It covers arbitrary joint success maps and gives an explicit fixed side POVM for sufficiency. Here the criterion is $M\ge (2-\eta)/\eta$. The input is the written proof with exact replay in the laboratory record. [Carried-clock whitening #1091](https://github.com/the-omega-institute/trureturing-experiments/pull/1091)

For the coherent preparation use an initial balanced path and side state $A$. The path basis is the same basis used for pinching. The controlled paths apply $I$ and $U$, so the output and its partial transpose on the path are

$$
\rho_t=\frac12\begin{pmatrix}A&tAU\\ tUA&B\end{pmatrix},
\qquad
\rho_t^{T_{\rm path}}=\frac12\begin{pmatrix}A&tUA\\ tAU&B\end{pmatrix}.
$$

Conjugating the transpose by $\operatorname{diag}(I,U)$ gives $\tfrac12\left(\begin{smallmatrix}A&tB\\tB&A\end{smallmatrix}\right)$. A normalized path Hadamard diagonalizes it into $(A+tB)/2$ and $(A-tB)/2$. The first block is positive. The second is positive semidefinite exactly when $t\le1/M$. Peres's criterion implies entanglement whenever $tM>1$. [Peres, partial-transpose criterion](https://arxiv.org/abs/quant-ph/9604005)

To prove sufficiency in every finite side dimension, apply the same invertible local filter $W=((A+B)/2)^{-1/2}$ on the side in both paths. It commutes with $U$. The transformed side matrices are $I+D$ and $I-D$ with $UDU=-D$ and $D=D^\dagger$. For an orthonormal eigenbasis of the positive eigenspaces of $D$, pair each basis vector with its image under $U$ in the corresponding negative eigenspace. Diagonalize $U$ on $\ker D$. The resulting side subspaces have dimension at most two. They are mutually orthogonal and invariant under $D$ and $U$, so the filtered controlled state is block diagonal across them. Local filtering and restriction to a side block preserve positivity of the path partial transpose. Each nonzero block can be normalized and is separable by the Horodecki criterion in dimensions $2\times1$ or $2\times2$. The sum is separable, and applying the inverse local filter preserves separability. The same criterion has an independent six-product decomposition in the linked Lean-checked research draft. Its first freeze is pending. [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038) · [Mixed-clock research draft #40629](https://github.com/the-omega-institute/trureturing/pull/40629)

## Phase diagram

For $0<\eta<1$, let $L=(2-\eta)/\eta$ and $S=1/(1-\eta)$.

| Balanced probe | Exact whitening feasible | Exact whitening infeasible |
| --- | --- | --- |
| Separable | $L\le M\le S$ | $M\le S$ and $M<L$ |
| Entangled | $M>S$ and $M\ge L$ | $S<M<L$ |

Whitening includes equality at $L$. Separability includes equality at $S$. The rows compare two probe preparations, each with its own output. The interval for a separable balanced probe with feasible whitening is nonempty precisely when $L\le S$, or equivalently $\eta\ge2-\sqrt2$. At $\eta=2-\sqrt2$ the only common value is $M=1+\sqrt2$. Every $M\ge1$ is attained by a diagonal qubit $A=\operatorname{diag}(M,1)/(M+1)$ and the two-coordinate swap $U$.

At fixed $M$, whitening turns on at $\eta=2/(M+1)$, while entanglement disappears at $\eta=1-1/M$. At full pinching the coherent output is separable and every specimen target is already uniform. At $\eta=0$ the coherent state is separable exactly at $M=1$. The formula for the whitening target through its conditional spectator distributions uses $Q>0$. A chosen endpoint target can instead be prepared after measuring the perfectly distinguishable Walsh labels at $\eta=0$.

## Exact noncommuting example and replay

Use $U=\operatorname{diag}(1,-1)$ and $A=\tfrac15\left(\begin{smallmatrix}4&1\\1&1\end{smallmatrix}\right)$ from the laboratory side-clock comparison. Then $B$ reverses the off-diagonal sign, $AB\ne BA$, and $M=3$. The rational replay computes the path partial transpose, both congruences and the sign of the smaller block. It also verifies a fixed side POVM followed by Walsh-label retention for all eight labels. [Original side-clock fixture #1083](https://github.com/the-omega-institute/trureturing-experiments/pull/1083)

Let $P_{\rm lo}$ project onto $(1,-2)$ and $P_{\rm hi}=UP_{\rm lo}U$. When $M=3$ and $L\le3$, put $x=(3-L)/(2(L+1))$ and
$$
F_0=\tfrac58[(1-x)P_{\rm lo}+xP_{\rm hi}],\qquad F_1=UF_0U .
$$
Their sum is $\operatorname{diag}(1/4,1)$, so the remaining outcome is positive. Accept only when the side outcome agrees with the measured specimen spin. For $A$, the expectations on $P_{\rm lo},P_{\rm hi}$ are $4/25,12/25$. Swapping them for $B$ gives the complementary acceptance weights. The measured spin is balanced on success since the opposite spin has $L$ times the acceptance probability of the matching spin. Retaining the measured label preserves its conditional spectator distribution. The success probability on each label is $(4/5)PQ$.

| Pinching $\eta$ | Balanced probe at $M=3$ | Verified fixed-POVM success |
| --- | --- | ---: |
| $2/5$ | Entangled | Infeasible |
| $1/2$ | Entangled | $3/20$ |
| $3/5$ | Entangled | $21/125$ |
| $2/3$ | Separable at the PPT boundary | $8/45$ |
| $3/4$ | Separable | $3/16$ |

Run from the repository root with the Python standard library.

```sh
python3 experiments/quantum-geometry/whitening-entanglement/ch39-whitening-entanglement.py
```
