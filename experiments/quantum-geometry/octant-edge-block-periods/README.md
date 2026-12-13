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

## Exclusion at exponent deficit four

Write $A=a/\sqrt2$, $B=b/\sqrt2$, $\theta=1+\sqrt2$, and $t=\theta^{-2}$. Let $W$ be the product of the $m$ normalized blocks in a mixed cycle. A hit has $\rho(W)=\theta^j$, where $m-j$ is a positive even integer. Let $2q$ count the changes of letter, including the cyclic boundary. For the individual normalized blocks $M_i$, the cyclic product of $M_i^{1/2}M_{i+1}^{1/2}$ is similar to $W$. An equal-letter factor has norm $\theta$. An unlike-letter factor has squared norm $\rho(AB)=2+\sqrt3$, since $AB$ has trace $4$ and determinant $1$. Multiplying these bounds gives $\rho(W)\le\theta^{m-2q}(2+\sqrt3)^q$. Since $(2+\sqrt3)^2<\theta^3$, a hit requires $2q<4(m-j)$. [Transition bound](https://github.com/the-omega-institute/trureturing-books/issues/9603#issuecomment-7659912114)

The top eigenvectors of $A$ and $B$ are proportional to $(\theta,1)$ and $(1,\theta)$. Their normalized inner product is $2\theta/(1+\theta^2)=1/\sqrt2$. Take the orthonormal eigenbasis of $A$ and choose the sign of its second vector so that $B$ has positive off-diagonal entries. After dividing each run by its power of $\theta$, its matrix has one of two forms.
$$
D(u)=\operatorname{diag}(1,u),\qquad
Q(u)=\frac12\begin{pmatrix}1+u&1-u\\1-u&1+u\end{pmatrix},
\qquad u=t^\ell,\quad \ell\ge1.
$$
Write $P=W/\theta^m$ for their alternating product. The diagonal path through the first coordinate gives $\rho(P)>2^{-q}$. At deficit four the target is $t^2$, so $2^{-5}>t^2$ and the transition bound leave $q=6$ and $q=7$. Replacing each $Q(v)$ entrywise by the rank-one matrix with every entry $(1+v)/2$ bounds $\rho(P)$ by $2^{-q}\prod_i(1+u_i)$. If every run has length at least two, this bound is at most $2^{-q}(1+t^2)^{2q}<t^2$ for both values of $q$. Thus a hit has a run of length one. Cyclic rotation places it first, and conjugation by the orthogonal reflection that interchanges the two eigenbases exchanges $D$ and $Q$ if needed.

Both factors and their transposes preserve the cone $\{(x,y):x\ge y\ge0\}$. When every parameter lies in $(0,1)$, a product containing both kinds sends each nonzero cone vector into its interior. The left and right Perron vectors therefore belong to that interior. The derivative with respect to a parameter is obtained by inserting the orthogonal projector onto $(0,1)$ for $D$ or onto $(1,-1)$ for $Q$. The vectors at either side of this projector lie in the interior of the cone, so their pairing through the projector is positive. Hence $\rho(P)$ is strictly increasing in each parameter. Continuity gives weak monotonicity at zero. If the lower corner of a box has zero parameters and has radius exactly $t^2$, its radius is strictly smaller than at any actual word in that box. To see this, first replace each zero by half its value in the actual word and then increase it to the actual value.

The smaller eigenvalue $\lambda_2$ satisfies $0\le\lambda_2\le(2t^2)^q<t^2$ throughout the boxes, by the diagonal-path bound and $\det P=\prod_i u_i$. Thus the sign of
$$
\operatorname{tr}P-t^2-\frac{\det P}{t^2}
=(\rho(P)-t^2)(1-\lambda_2/t^2)
$$
is the sign of $\rho(P)-t^2$. The program computes that sign in $\mathbb Z[\sqrt2]$ after multiplying the equation by $2^q$ to clear the factors of $1/2$. A fixed run length is a point. A tail $\ell\ge L$ has lower corner $0$ and upper corner $t^L$. Each split covers exactly the length $L$ and the tail $\ell\ge L+1$. The arithmetic also covers the zero-boundary case from the previous paragraph.

There are 32 independent shards. For each of 12 or 14 runs, the mask $0$ through $15$ records which of the next four runs have length one. A set bit fixes length one and a clear bit starts at length two. Each command prints a single JSON receipt with the shard number and its exact traversal counts. From the repository root, use Python 3.9 or later and run one command per shard. For example, the first shard for 12 runs is

```sh
python3 experiments/quantum-geometry/octant-edge-block-periods/replay-deficit-four.py run 12 0
```

Concatenate the 32 receipts in any order into a JSON Lines file and verify its coverage and counts.

```sh
python3 experiments/quantum-geometry/octant-edge-block-periods/replay-deficit-four.py verify receipts.jsonl
```

| Runs | Boxes visited | Strict exclusions | Exclusions at a zero boundary |
| ---: | ---: | ---: | ---: |
| 12 | 570,184 | 285,065 | 35 |
| 14 | 23,410 | 11,713 | 0 |

All shards close with the subdivision limit at 16. The tails at that limit cover every larger run length. Together with the exclusion at deficit two this leaves only even deficits of at least six. The general mixed-cycle problem remains open. [Book research scope](https://github.com/the-omega-institute/trureturing-books/issues/9603)

The 35 lower-corner equalities come from four singleton runs at nonadjacent positions in the marked 12-run cycle. The other eight parameters are zero at the lower corner. When every parameter is zero, the trace is $2^{-6}$. Each isolated singleton increases its scalar pairing between rank-one neighbors by a factor $1+t$. The product then has radius $2^{-6}(1+t)^4=t^2$. There are $12\binom{7}{3}/4=105$ ways to place the four singleton runs on labeled positions, by choosing a marked singleton and distributing eight zeros among the four positive gaps. Exactly $105\cdot4/12=35$ placements contain the first position. The traversal's 35 lower-corner equalities match these placements individually. [Boundary count](https://github.com/the-omega-institute/trureturing-books/issues/9603#issuecomment-7661309204)

## Decision at any fixed deficit

For deficit $m-j=2d$ with a fixed positive integer $d$, the transition bound leaves finitely many run counts $2q$ with $q<4d$. Use the same boxes with target $r=t^d$. At an endpoint with $\det P\ge r^2$, the radius exceeds $r$. Indeed, $\rho(P)\ge\sqrt{\det P}$, and equality with the positive number $r$ would require a repeated eigenvalue. All parameters at this endpoint are positive, so the strictly positive product has a simple Perron eigenvalue. At an endpoint with $\det P<r^2$, its smaller eigenvalue is less than $r$, so the sign of $\operatorname{tr}P-r-\det P/r$ decides the comparison. These tests use exact arithmetic in $\mathbb Q(\sqrt2)$.

An upper-corner equality gives a word with finite run lengths. A lower-corner equality with a tail excludes the box by strict increase on positive parameters. A box with strict inequalities on opposite sides is subdivided at the smallest tail cutoff. If there were an infinite branch, its finitely many positions that ever become fixed would all become fixed by some finite step. Every remaining cutoff would tend to infinity, since the least cutoff is always selected. The lower corner would then stay constant and lie strictly below $r$. By continuity, the upper-corner radius would converge to that same lower radius, contradicting the subdivision criterion. The finitely branching subdivision therefore terminates for each fixed $d$. The supplied replay evaluates $d=2$ with the verified subdivision limit above. [Termination argument](https://github.com/the-omega-institute/trureturing-books/issues/9603#issuecomment-7661309204)
