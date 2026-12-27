# A register that keeps the trailing zero count modulo eight

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on an eight-state register that stores the number of trailing zero gates modulo eight (three frames for a closed register, sixteen states for four frames, the explicit permutations and labels, and the table $3,4,5,5,6,6,7$ for $s=1,\ldots,7$ with no bound at $s=8$).

## Setting

A record is a word $g_1\cdots g_t$ of gates, $g_i\in\{0,\ldots,63\}$. Its trailing count $z$ is the number of zero gates after the last nonzero gate ($z=t$ if all gates are zero). A reader has a register of dimension $d$, starts in $|0\rangle$, applies after each frame a channel that depends only on whether the gate is zero, and makes one measurement after frame $t$. It must output $z\bmod m$ with certainty for all $64^t$ words; here $m=8$. A zero gate acts by a unitary. A nonzero gate acts by an isometry $W:\mathbb C^d\to\mathbb C^d\otimes\mathbb C^s$ into a fresh $s$-dimensional environment that is then discarded. For $s=1$ every step is unitary. The lower bound below allows a different unitary and isometry at every frame.

Define vectors $h_r=(h_{r,0},\ldots,h_{r,m-1})$ by $h_0=(1,0,\ldots,0)$, $S_r=\sum_jh_{r,j}$ and
$$h_{r+1,0}=\max\{h_{r,m-1},\lceil S_r/s\rceil\},\qquad h_{r+1,j}=h_{r,j-1}\quad(1\le j<m).$$

**Theorem.** A reader of dimension $d$ is exact for all words of length $t$ if and only if $d\ge S_t$.

## Lower bound

Let $V_{r,j}$ be the sum of the supports of the register states after the histories of length $r$ with $z\equiv j\pmod m$. Feeding $t-r$ zero gates applies a fixed unitary and changes $j$ to $j+t-r$. Distinct remainders must give distinct exact outputs at time $t$, so their final supports are orthogonal; a unitary preserves orthogonality, hence $V_{r,j}\perp V_{r,j'}$ for $j\ne j'$.

A zero gate maps $V_{r,j-1}$ into $V_{r+1,j}$ (indices mod $m$), so $\dim V_{r+1,j}\ge\dim V_{r,j-1}$. A nonzero gate sends every history to remainder $0$. Let $K$ be the sum of the supports of the reduced states $\operatorname{Tr}_E W\rho W^*$ over the histories of length $r$. A bipartite state is supported in the tensor product of the supports of its marginals, so $W(\operatorname{supp}\rho)\subseteq K\otimes\mathbb C^s$ for each history and therefore $W(\bigoplus_jV_{r,j})\subseteq K\otimes\mathbb C^s$. As $W$ is injective, $\sum_j\dim V_{r,j}\le s\dim K\le s\dim V_{r+1,0}$. By induction $\dim V_{r,j}\ge h_{r,j}$, and orthogonality at $r=t$ gives $d\ge S_t$. Stinespring's dilation theorem ([Stinespring 1955](https://doi.org/10.1090/S0002-9939-1955-0069403-4)) shows that every channel has this form, so the bound holds for any channel with an $s$-dimensional environment.

## Construction

The numbers $h_{r,j}$ do not decrease in $r$ for each $j$: $h_{r,0}$ is nondecreasing by induction, and the other coordinates are shifted copies. Give class $j$ a block of $h_{t,j}$ basis vectors, the first $h_{r,j}$ of them used at layer $r$. The zero gate sends vector $i$ of class $j-1$ to vector $i$ of class $j$; this is defined on the used vectors because $h_{r+1,j}=h_{r,j-1}$ for $j\ge1$ and $h_{r+1,0}\ge h_{r,m-1}$, and it extends to a permutation. List the vectors in the order in which they are first used at layers $0,\ldots,t-1$ and send the $k$-th one to $|{\lfloor k/s\rfloor}\rangle_{\text{class }0}\otimes|k\bmod s\rangle$. A vector first used at layer $r$ has $k<S_r$, so its target index is below $\lceil S_r/s\rceil\le h_{r+1,0}$. The remaining vectors are sent to unused pairs, which exist because there are $ds\ge d$ pairs. All $63$ nonzero gates use the same isometry. By induction every history of length $r$ with remainder $j$ ends in a used vector of class $j$, so the final measurement in this basis reads $z\bmod m$ exactly.

## Numbers

For $s=1$ and $m=8$ the recursion gives $S_0,\ldots,S_4=1,2,4,8,16$: three frames fit in eight states and four frames need sixteen. For $s=1,\ldots,7$ the largest $t$ with $S_t\le8$ is $3,4,5,5,6,6,7$. For $s=8$ the vectors grow to $(1,\ldots,1)$ and stay there, so eight states suffice for every length; concretely the environment takes the old remainder and the register is reset to $0$, while zero gates shift the remainder cyclically.

The closed example of the book uses, on source states $0,\ldots,7$, the zero gate $(1,3,6,7,0,2,4,5)$, the nonzero gate $(0,2,4,5,1,3,6,7)$ and the labels $(0,1,0,2,0,0,1,3)$; it reads every word of length $0$ to $3$.

## Use of the remainder

A zero gate multiplies the address by $64$, so $q=64^zq_0$ where the last gate of $q_0$ is nonzero, and the endpoints $64^kq$ of the ray are $64^{k+z}q_0$. Knowing $z\bmod8$ therefore fixes, modulo eight, the absolute index of every endpoint of the ray, which is how the remainder narrows a table of Robin endpoints to check. This note proves only the register bounds.

## What the program checks

`tail-count-register.py` uses only the Python standard library and runs in under a second. For $s=1,\ldots,7$ it computes the longest exact length, builds the classical form of the construction, checks that the zero gate is a permutation and the nonzero gate at most $s$-to-one, and runs every word of zero and nonzero gates of that length. It checks $S_4=16$ for $s=1$, that $S_r\le8$ for $s=8$ up to $r=400$ together with the reset reader, and that the example of the book reads all words of length $0$ to $3$ and fails at length $4$.
