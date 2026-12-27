# Memory for reporting divisibility of the three labelled addresses

Supports two passages of section 39.11 of *Geometric Intuition for Quantum Computing*:

- "an exact streaming reader that reports whether at least one of the three labelled addresses is divisible by an odd $M\ge3$ needs exactly $M^3/\gcd(M,9)$ classical states, and a zero-error quantum reader exactly that many dimensions";
- "a reader that never confirms when some address is divisible by $M$ and otherwise confirms with probability at least $3/64$ can be built with $33$ qubits for the large modulus; every such reader needs at least $11$ qubits, or $21$ if each prefix leaves a pure memory state".

## 1. States in the current ordering

Three readers start from the sentinel $1$ with initial vertex offsets $0,1,2$ and receive the same blueprint digits. Write $x_j$ for the address modulo $M$ of the reader whose *current* offset is $j$. A centre digit gives $x'_j=4x_j+3$. A corner digit $b\in\{1,2,3\}$ moves every offset by $b-1$ and writes the new offset, so $x'_k=4x_{k-(b-1)}+k$, indices modulo $3$. These updates do not depend on the offsets themselves, so the triple $x$ is a complete state for the output "some $x_j=0$". The start is $(1,1,1)$.

Put $g=\gcd(M,9)$ and $\phi(x)=x_0+4x_1+7x_2$. A centre adds $\phi(3,3,3)=36$ after multiplying by $4$, and a corner adds $\phi(0,1,2)=18$ after multiplying by $4$ and rotating; a rotation multiplies $\phi$ by $4$ or $7$ modulo $9$. Since $\phi(1,1,1)=12$ and $4\cdot3\equiv7\cdot3\equiv3\pmod9$, every reachable state lies in
$$
S=\{x\in(\mathbb Z/M)^3:\phi(x)\equiv3\pmod g\},\qquad |S|=M^3/g .
$$
$S$ is a coset of $H=\{v:\phi(v)\equiv0\pmod g\}$. Each digit acts as a bijection of $S$, since $4$ is invertible modulo the odd $M$.

## 2. Translations by words without net rotation

Let $r=3\operatorname{ord}_M(4)$ quarter steps, that is $\operatorname{ord}_M(4)$ frames. A block of $r$ centres maps $x\mapsto4^rx+(4^r-1)\mathbf1\equiv x$. A block of $r-1$ centres followed by the corner $b$ maps $x\mapsto R^{b-1}x+e$ modulo $M$, where $(Rx)_k=x_{k-1}$ and $e=(-3,-2,-1)$. Call it $B_b$. Then $B_1$ adds $e$; $B_3$ followed by $B_2$ adds $e+Re$; $B_2$ followed by $B_3$ adds $e+R^2e$; none of the three has net rotation. The vectors $e=(-3,-2,-1)$, $Re=(-1,-3,-2)$, $R^2e=(-2,-1,-3)$ lie in $H$, their determinant is $-18$, and they have a $2\times2$ minor equal to $1$. Their Smith invariants are $1,1,18$, so modulo the odd $M$ they generate a subgroup of index $\gcd(18,M)=g$, which is $H$.

Write $t\in H$ as $\alpha e+\beta Re+\gamma R^2e$ with $0\le\alpha,\beta,\gamma<M$. Take $\beta$ copies of $B_3B_2$, $\gamma$ copies of $B_2B_3$ and $n_1$ copies of $B_1$ with $n_1\equiv\alpha-\beta-\gamma\pmod M$, $0\le n_1<M$, and fill up to $5(M-1)$ blocks with centre blocks. Modulo $M$ all blocks are translations, so the word maps $x\mapsto x+t$ for **every** $x$. Its length $L=5(M-1)\operatorname{ord}_M(4)$ frames does not depend on $t$, and every three consecutive quarter-step digits form one gate, so the word is a word of frames.

**Reachability.** From $(1,1,1)\in S$, a word of length $L$ reaches any $z\in S$, because $z-(1,1,1)\in H$. Prefixing any word shows that every depth $\ge L$ reaches all of $S$.

**Distinguishability.** Let $x\ne y$ in $S$, with $x_a\ne y_a$. Choose $z\in S$ with $z_a=0$ and $z_i\ne x_i-y_i$ for the two other $i$. Fixing $z_a=0$ leaves $M^2/g$ elements of $S$; each excluded value of a further coordinate removes at most $M/g$ of them, because $1,4,7$ are prime to $g$. So at least $M(M-2)/g>0$ choices remain. The word adding $t=z-x$ sends $x$ to $z$, where the output is "yes", and $y$ to $z+(y-x)$, whose coordinates are all nonzero.

## 3. Exact readers

Take $|S|$ prefixes of a common depth $\ge L$ that reach the $|S|$ states. A classical reader with fewer states merges two of them, and the distinguishing continuation then gives both the same answer; the current depth is available but equal for all of them. For a zero-error quantum reader, the continuation channel followed by the final two-outcome measurement is one measurement on the memory that accepts one state with probability $1$ and the other with probability $0$, so the two memory states have orthogonal supports. Hence the dimension is at least $|S|$. The permutation of the basis $\{|x\rangle:x\in S\}$ achieves it. For $M=9$ this is $81$ states, seven qubits. For $M$ the odd part of $\operatorname{lcm}(1,\dots,3157846)$, $g=9$ and $\lceil\log_2(M^3/9)\rceil=13\,667\,536$.

## 4. Readers with a confirmation probability

With the same large $M$, consider a reader that never confirms when some address is $0\bmod M$ and confirms with probability at least $\delta=3/64$ otherwise.

**Upper bound, 30 qubits.** For a triple $z$ with all coordinates nonzero modulo $M$, the click rate of multiplier $a$ is $X=X_a=\prod_j\sin^2(\pi az_j/M)\in[0,1]$. Draw $N=2^{27}$ independent multipliers, uniform modulo $M$. The table fails for $z$ when the sample mean of $X_a$ is at most $\delta=3/64$. The failure probabilities, summed over all such triples, are below $1$, as follows, so one fixed table of $2^{27}$ multipliers serves every triple.

Call $v\in[-4,4]^3\cap\mathbb Z^3$ a short relation of $z$ when $v\cdot z\equiv0\pmod M$, and sort the triples by the rank over $\mathbb Q$ of their short relations. Write $c_k(h)=(-1)^h\binom{2k}{k+h}/4^k$ for $|h|\le k$ and $c_k(h)=0$ otherwise, so that $\sin^{2k}(\pi x)=\sum_hc_k(h)e^{2\pi ihx}$ and
$$\mathbb E X^k=\sum_{v\cdot z\equiv0}c_k(v_0)c_k(v_1)c_k(v_2).\qquad(*)$$

*Rank zero, at most $M^3$ triples.* For $k\le4$ only $v=0$ contributes to $(*)$, so $\mathbb EX^k=(\binom{2k}k/4^k)^3$. An even Taylor polynomial bounds $e^{-x}$ from above for $x\ge0$, hence $\mathbb Ee^{-2X}\le\sum_{k\le4}(-2)^k\mathbb EX^k/k!=868649/1048576$. By Markov's inequality for $e^{-2\sum X_a}$ and $\ln u\le u-1$, the failure probability is at most $\exp(-N(1-868649/1048576-2\delta))=\exp(-81623N/1048576)<e^{-0.077N}$.

*Rank one, at most $728\cdot4M^2$ triples.* There are $9^3-1=728$ nonzero short vectors, and once two coordinates are fixed a congruence with a nonzero coefficient $|v_i|\le4$ has at most $4$ solutions. With $\mu=\mathbb EX$, $\nu=\mathbb EX^2$ and $e^{-x}\le1-x+x^2/2$, Markov's inequality at $s=(\mu-\delta)/\nu$ gives the failure bound $\exp(-N(\mu-\delta)^2/(2\nu))$. Only relations in $[-2,2]^3$ enter $\mu$ and $\nu$. If one of them is nonzero, dividing by its content, which is $1$ or $2$ and so invertible modulo the odd $M$, gives a primitive relation $v$. By rank one, all relations in $[-2,2]^3$ are the integer multiples of $v$ that lie there, and each such multiple is a relation. A primitive vector with a single nonzero coordinate would force some $z_i\equiv0$. Up to signs and order the cases are

| $v$ | none | $(0,1,1)$ | $(0,1,2)$ | $(1,1,1)$ | $(1,1,2)$ | $(1,2,2)$ |
| --- | --- | --- | --- | --- | --- | --- |
| $\mu$ | $1/8$ | $3/16$ | $1/8$ | $3/32$ | $1/8$ | $1/8$ |
| $\nu$ | $27/512$ | $105/1024$ | $21/512$ | $45/2048$ | $31/512$ | $13/256$ |

In every case $(\mu-\delta)^2/(2\nu)\ge1/20$, with equality for $(1,1,1)$. (Signs do not matter because $c_k(-h)=c_k(h)$.)

*Rank two or three, at most $728^2\cdot32^2M$ triples.* Two independent short relations have a $2\times2$ minor $D$ with $1\le|D|\le32$. Fix the coordinate outside this minor. Multiplying by the adjugate gives a congruence $Dx\equiv b$ for each of the other two, so each has at most $\gcd(D,M)\le32$ values. For the probability use the averages of the book: if no relation $z_0\pm z_1\pm z_2\equiv0$ holds, then $\mathbb EX\ge1/8$; if one holds, then $\mathbb EX\ge3/32$, and moreover $X_a\le27/64$ for every $a$. To see the last bound, write the three sines up to sign as $\sin A,\sin B,|\sin(A+B)|$ with $A,B\in[0,\pi]$, and replace $A,B$ by $\pi-A,\pi-B$ if $A+B>\pi$. They are then the sines of the angles of a triangle, possibly degenerate, and by concavity of $\log\sin$ their product is at most $(\sqrt3/2)^3$. Hoeffding's inequality (*Probability inequalities for sums of bounded random variables*, J. Amer. Statist. Assoc. 58 (1963), Theorem 1, applied to $1-X_a$, and to $1-\tfrac{64}{27}X_a$ in the second case) bounds the failure probability by $\exp(-N\,\mathrm{KL}(3/64\,\|\,1/8))$ or $\exp(-N\,\mathrm{KL}(1/9\,\|\,2/9))$. The two divergences exceed $0.0355$ and $0.0416$.

*Sum.* From $\ln M<4555847\cdot0.7<0.024N$ the failure probabilities sum to less than
$$e^{(0.072-0.077)N}+2912\,e^{(0.048-0.05)N}+728^2\,32^2\,e^{(0.024-0.035)N}<1.$$

Twenty-seven qubits hold the index in uniform superposition, it controls the three phase slots, and only the slots are measured. The click rate is then the table average. The count assumes ideal phase gates and leaves out the cost of finding the table.

**Lower bounds, 11 and 21 qubits.** By section 2, the $K=|S|$ prefixes of a common depth are pairwise separated by a continuation that gives click probability $0$ to one and at least $\delta$ to the other. So their memory states are at trace distance at least $\delta$. All $d$-dimensional density matrices lie within trace distance $1$ of $I/d$ in the real space of traceless Hermitian matrices of dimension $d^2-1$; disjoint balls of radius $\delta/2$ give $K\le(1+2/\delta)^{d^2-1}$. With $\log_2K>13\,667\,535$ and $1+2/\delta=131/3$, this forces $d\ge1584>2^{10}$. For pure memory states the trace distance is at most the Euclidean distance of suitable unit vectors in $\mathbb R^{2d}$, so $K\le(1+2/\delta)^{2d}$ and $d\ge1\,254\,257>2^{20}$. The exact minimum lies between these bounds and $30$.

## 5. What the program checks

`divisibility-memory.py` (plain Python 3, a few seconds) checks for $M=3,5,7,9,15$ that $S$ has $M^3/\gcd(M,9)$ elements, is closed under all $64$ frames, is reached at depth $6$, and that Moore refinement leaves all its states distinct. It checks the block identities for $M=5,7,9,15,25$ on every state, and the determinant, the minor and the kernel condition of $e,Re,R^2e$. It builds the large $M$ exactly and checks its $4\,555\,847$ bits and $\lceil\log_2(M^3/9)\rceil=13\,667\,536$. It checks the two packing bounds. For the table it recomputes the rank-zero constant and the six pairs $(\mu,\nu)$ in exact arithmetic, compares them with direct averages for sample triples, tests the bound $27/64$ on a grid, and checks the two divergences and the final sum. It also checks the average click formula $(1+N_2/2-N_3/4)/8$ with minimum $3/32$ on all nonzero triples for $M=7,9$. It prints `PASS 26 checks`.

First posted as discussion comments on the book repository.
