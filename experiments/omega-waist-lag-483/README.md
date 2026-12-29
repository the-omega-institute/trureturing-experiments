# The doubled replay period is excluded at lag 483

For the mismatch profile
$$
q_j=\frac{2(14\min(j,1)+2\min(j,7))}{729},
$$
no cyclic binary word of length $1458$ realizes $q_j$ at every lag from $0$ through $483$.

## Proof

Write $A_j=\sum_i x_ix_{i+j}$, using circular indices, and complement to weight $w=A_0\le729$. The mismatch identity gives $w-A_j=28+4\min(j,7)$ at positive observed lags. In particular $w=56+c$ with $c\ge0$, and $A_j=c$ for $7\le j\le483$. Reflection and $\sum_jA_j=w^2$ give the sum of the missing overlaps,
$$
U=2912-c(855-c).
$$
For $4\le c\le673$, the concave quadratic $c(855-c)$ is at least its smaller endpoint value, $3404$. Thus $U\ge0$ requires $c\le3$.

Eliminate $c=3$ by a squared-norm test on the fold. Write $P=729$, $y_i=x_i+x_{i+P}$ and $B_j=\sum_{i\bmod P}y_i y_{i+j}=A_j+A_{j+P}$. On the $P$-cycle let $d(i)$ be distance from zero, $h_i=d(i+120)-d(i-120)$, and $R_j=\sum_i h_ih_{i+j}$. Then $\sum_jR_j=0$ and $R_j\le R_0$ by Cauchy–Schwarz. With $|j|$ the circular distance modulo $P$, both overlaps in $B_j$ are known for $|j|\ge246$. For $|j|\le245$ the second term is a missing nonnegative overlap. These terms together have mass $U$. The identity for the observed part gives
$$
0\le\sum_i\left(\sum_j h_jy_{i+j}\right)^2=\sum_jR_jB_j
\le V+UR_0-cQ,
$$
where $V=56R_0+8\sum_{j=1}^6(7-j)R_j$ and $Q=\sum_{|j|\le245}R_j$. The constant plateau $2c$ has zero contribution, and the last term subtracts the reference plateau $c$ at each missing entry. Direct integer sums give $(R_0,V,Q)=(23558480,5275602752,4662115360)$. At $c=3$ we have $U=356$ and the upper bound is $-323924448$. It follows that $A_j\le2$ for $7\le j\le483$.

Let $T$ range over the backward offset sets $\{0,1,2\},\{0,1,3\},\{0,2,3\}$. A hit of type $T$ at $i$ means $x_{i-d}=1$ for every $d\in T$. Mark the hit if none of the preceding six sites has a hit of that type. Write $G$ for the total of the three mark counts and set
$$
F=2(A_1+A_2+A_3)-A_4-A_5-A_6-2A_7-A_0.
$$
On a ten-bit window read from oldest to newest, let $g$ count marks at the last bit and let
$$
f=b_9\bigl(2(b_8+b_7+b_6)-b_5-b_4-b_3-2b_2-1\bigr).
$$
The sums of $f$ and $g$ over circular windows are $F$ and $G$. The windows are the $1024$ edges from their nine-bit prefixes to their nine-bit suffixes. Give the edge cost $C=17g-3f$. Starting with the zero vector on the $512$ states, replace each $p(v)$ by the minimum of its previous value and $p(u)+C$ over incoming edges, using the previous vector throughout each pass. The twenty-sixth pass makes no change. The final edge values $C+p(u)-p(v)$ range from $0$ to $27$. Summing on the closed walk of the word cancels the potential, so $3F\le17G$. Substitution of the observed $A_j$ gives $F=40$, and hence $G\ge8$.

For one type, successive marks cannot have a forward gap from $1$ through $6$ by definition. At a gap from $7$ through $483$ the aligned triples would supply three distinct terms of the overlap, also impossible. Successive gaps are therefore at least $484$, permitting at most three marks of one type. With three marks the gaps are $484+u,484+v,484+z$ for nonnegative integers summing to six. After translating one mark to zero there are $\binom82=28$ ordered gap lists for each type. For each list take the union of the three compulsory triples and count its pairs at circular distances from $7$ through $483$. The cap of two leaves $19,27,27$ lists. If two different types each had three marks, one such list for each type would have to fit after a relative shift in $\{0,\ldots,1457\}$. Test all shifts on the union, counting an occupied site once. At each tested distance less than $729$, every unordered pair at that circular distance gives exactly one term of the positive-lag overlap. Every one of the $747954$, $747954$, and $1062882$ unions, in the three respective pairs of types, exceeds the cap at some observed lag. An actual word would include the tested union, so at most one type has three marks. Thus $G\le3+2+2=7$, a contradiction.

The first positive lag requires $16L/729$ to be an integer for any realizing period $L$. Hence $729\mid L$. A word of length $729$ could be doubled without changing any mismatch rate, so the exclusion of length $1458$ also rules out $729$. Every realizing period through lag $483$ is at least $2187$.

## Reproduction

Compile the standalone integer replay from the repository root.

    rustc --edition=2024 -O -C overflow-checks=yes experiments/omega-waist-lag-483/replay.rs -o /tmp/omega-waist-lag-483
    /tmp/omega-waist-lag-483

The program checks the folded squared-norm bound, all $1024$ local inequalities, and all relative shifts for each pair of surviving gap lists. It needs no input files.
