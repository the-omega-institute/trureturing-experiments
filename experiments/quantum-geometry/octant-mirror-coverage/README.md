# Rational directions on a subdivided octant

This is a computer-assisted argument for the family $T_\lambda$ in
[the mirror-line problem](https://github.com/the-omega-institute/trureturing-books/issues/9710).
For positive algebraic $\lambda$ of degree at most ten, every rational direction
on the **whole closed face** reaches a coordinate ray or the centre in finitely
many steps exactly when $\lambda=1$.
It leaves the general degree and the coverage of an edge alone open.

Run from the experiments repository root with Python 3.11 and SymPy 1.14.0.

~~~sh
python3 -B experiments/quantum-geometry/octant-mirror-coverage/replay.py
~~~

No network or other input is needed. Successful replay exits zero and prints the
candidate counts and the certificate class for each exceptional case. An
unresolved candidate or a failed assertion gives a nonzero exit. The proof uses
integer arithmetic and rational intervals. Floating point proposes roots and
disks. Their verification uses the scaled integers described below.

## Reduction

Use the edge reductions of [#9453](https://github.com/the-omega-institute/trureturing-books/issues/9453)
and [#9467](https://github.com/the-omega-institute/trureturing-books/issues/9467).
The maps generating interior edge addresses from 1 are
$\lambda t/(1+\lambda t)$ and $1+t/\lambda$. For $\lambda>1$ they preserve
$t\ge1-1/\lambda$. At a finite place with $|\lambda|>1$ both maps preserve
the residue class of 1. Either restriction misses rational slopes.
A second positive conjugate forces a different address for a rational point
strictly between the two conjugate first left subdivision points. Indeed the
outer letter is determined by comparison with 1, and the next by comparison
with the left subdivision point. The case $\lambda=1$ is the integer
subtraction construction in [#9383](https://github.com/the-omega-institute/trureturing-books/issues/9383).
It remains to consider algebraic integers in $(0,1)$ with no other positive root.

On a mirror direction $(t,1,1)$, permuting coordinates when needed, the reverse
steps are $\lambda(t-2)$ for $t>2$ and $2/t-1$ for $0<t<2$. A finite address
requires hitting 1 or 2. For any conjugate $\mu$ put $\tau=1/\mu$. Every
rational terminally reachable ratio therefore belongs to the orbit of 1 and 2
under $h(z)=2+\tau z$ and $g(z)=2/(1+z)$. A bounded invariant set containing
both starting points misses all sufficiently large rational ratios.

For $r=|\tau|<1$ a sufficient condition is
$\Re h^k(1)>r^k$ for every $k\ge1$. Indeed the gap has a positive infimum
since $p=2/(1-\tau)$ has real part greater than 1. Choose $q>1$ sufficiently
close to 1. The disk of center $q$ and radius $q$ contains 1 and 2, and every
positive iterate of this disk lies in the right half-plane since the gap
decreases by at most $2(q-1)$. The union of all iterates including the disk
is bounded and invariant, since $g$ maps the right half-plane inside the
disk of center 1 and radius 1. For real negative $\tau$ the criterion follows
by summing the geometric series. Hence every remaining real root lies in
$(-1,1)$.

## Uniform radius

The criterion holds whenever $r\le5/6$. For $1\le k\le4$, on the circle of
radius $R=5/6$ check positivity on $[-1,1]$ of

$$6^k\left(2\sum_{j=0}^{k-1}R^j T_j(x)+R^k(T_k(x)-1)\right),$$

where $x$ is the cosine of the argument and $T_j$ is the Chebyshev polynomial.
The harmonic minimum principle extends the bound to the disk. The replay
checks both root counts and positive coefficients after mapping $y\ge0$ to
subintervals via $(a+by)/(1+y)$. For $k\ge5$ let $u=|1-\tau|$. Then

$$
\frac{1+|1-p|}{\Re p}
\le\frac{u^2+2u}{u^2+11/36}\le12/5,\qquad (12/5)R^5=625/648.
$$

Use $h^k(1)=p+\tau^k(1-p)$. Thus all remaining roots have modulus below $6/5$.

If there are no nonreal roots the absolute norm is below one, impossible.
For a single nonreal pair and at least two real roots, the absolute product of
any two real roots is greater than $25/36$ by the norm. For the monic minimal
polynomial $f$ this gives
$0<|f(1)f(-1)|<((1-25/36)(1+36/25))^2<1$, using
$(1-a^2)(1-b^2)\le(1-|ab|)^2$. This contradicts integrality.

For the remaining cubic case $25/36<\lambda<1$, the norm gives $f(0)=-1$,
and $0<f(1)<(1-25/36)(1+6/5)^2<2$. Write
$f(x)=x^3+bx^2+(1-b)x-1$. The trace gives $b<2$ and
$f(25/36)<0$ gives $b>0$. Thus $b=1$ and $3/4<\lambda<151/200$.
Here $r^2=\lambda$, $\Re \tau=-\lambda(1+\lambda)/2$. The first step is
automatic and $\Re h^2(1)=5/2-3\lambda/2-\lambda^2>\lambda$.
For $k\ge3$ use $|1-p|^2=(1-\lambda)/(1+\lambda)<4/25$ and
$(7/5)^2(151/200)^3<1$.

## Exhaustion

For $f=x^n+a_1x^{n-1}+\cdots+a_n$, set $a_0=1$. The elementary symmetric
functions and Newton identities imply
$|a_j|<\binom nj(6/5)^j$ and
$|ja_j+\sum_{i=1}^{j-1}a_i s_{j-i}|=|s_j|<n(6/5)^j$ for power sums $s_j$.
These are strict integer bounds. There is exactly one positive root and it is
less than 1, so $a_n<0$, $f(1)>0$, $(-1)^nf(-1)>0$.

Start with $P=5^n f(6x/5)$ having roots inside the unit disk. Its leading
and constant coefficients $u,v$ obey $u>|v|$. Replace it by
$(uP-vP^*)/x$ where $P^*$ reverses the coefficients. For $|z|\ge1$ each
root $\beta$ satisfies $|z-\beta|\ge |1-\bar\beta z|$. Pairing conjugates
gives $|P(z)|\ge|P^*(z)|$, so the replacement preserves the necessary disk
condition. Remove common integer factors. Finally check irreducibility and
count real roots exactly.

| Degree | After endpoint signs | After disk test | Candidates | Half-plane | Disk returns | Grid | Edge cycle |
|---|---:|---:|---:|---:|---:|---:|---:|
| 5 | 525 | 11 | 8 | 3 | 5 | 0 | 0 |
| 6 | 1408 | 6 | 5 | 3 | 1 | 0 | 1 |
| 7 | 64855 | 136 | 93 | 81 | 12 | 0 | 0 |
| 8 | 363987 | 145 | 111 | 94 | 16 | 1 | 0 |

## The edge residue condition in any degree

Let $F(X)=X^nf(1/X)$, where $f$ is the monic minimal polynomial of
$\lambda$. Put $m=|F(2)|$. It is odd because $F(0)=1$. If $m>1$,
the edge direction $(1,m-1,0)$ has no finite address. Indeed $F$ is a
primitive irreducible polynomial vanishing at $\theta=1/\lambda$.
By Gauss's lemma every integer polynomial vanishing at $\theta$ is divisible
by $F$ in $\mathbb Z[X]$. Thus evaluation at 2 modulo $m$ defines a
homomorphism on $\mathbb Z[\theta]$. The unscaled backward edge step
subtracts the smaller coordinate from the larger and multiplies the smaller
by $\theta$. Under this homomorphism the sum stays zero and the ordered
pair doubles, since $x-y=2x$ when $x+y=0$. Two is a unit. Neither
coordinate can vanish and the third stays zero, so neither terminal event
is possible. Compare the [frozen face residue theorem](https://github.com/the-omega-institute/trureturing/blob/76b8d1c8bb86e223a78203fdeca0d671e1e2f086/D5/S3/Quantum/AURICOmega/Subdivision/FaceResidue.lean).

For each sign $\epsilon=\pm1$ require $F(2)=\epsilon$. Before choosing
$a_k$, store $c=(\sum_{i<k}2^ia_i-\epsilon)/2^k$. The initial value is
0 or 1. At each step only coefficients with $a_k+c$ even are possible,
and the new value is $(a_k+c)/2$. At the constant term require $a_n=-c$.
This uses only necessary conditions and the last equality enforces the sign.

For degrees 5 through 8 the program also generates the complete list
without this pruning, preserving the individual witnesses above.
Filtering those lists afterwards gives exactly the same polynomials.
For the higher degrees the residue condition is used from the start.

| Degree | After residue and Newton bounds | After endpoint signs | After disk test | Remaining |
|---|---:|---:|---:|---:|
| 5 | 29 | 22 | 0 | 0 |
| 6 | 71 | 32 | 0 | 0 |
| 7 | 531 | 384 | 2 | 2 |
| 8 | 2364 | 887 | 2 | 2 |
| 9 | 19976 | 13376 | 8 | 8 |
| 10 | 132736 | 53028 | 8 | 8 |

All 16 remaining degree-nine and degree-ten polynomials have a conjugate
meeting the half-plane criterion.

## Certificate checks

For a proposed reciprocal root $z$ of $P=x^n f(1/x)$ there is a root within
$n|P(z)/P'(z)|$ by the logarithmic derivative. Irreducibility makes each
reciprocal root eligible. With scale $N=2^{48}$ the checker bounds the error
by $e/N$ and $|\tau|$ by $R/N<1$. The half-plane check encloses the successive
centers $h^k(1)$ and bounds $r^k$ above by $M/N$. It stops when $2M<N-R$,
since $1+|1-p|\le 2/(1-r)$.

For a disk of center $c$ and radius $t$, $h$ has image radius at most
$(Rt+e(|\Re c|+|\Im c|))/N$ about the approximate image center.
For $g$ put $m=|1+c|^2-t^2>0$. Its image has center
$2(1+\bar c)/m$ and radius $2t/m$. Each coordinate is rounded down,
and the radius in scaled units is rounded down and increased by three to
cover both coordinate errors and radius truncation. The disk traversal starts
with a disk containing 1 and 2 and follows both images until strictly contained
in the initial disk. The finite union of internal nodes is invariant. The
second output gives an integer strictly above its real parts.

For $x^8+x^2-1$, use $\tau=-i w$ with $w^8+w^6=1$, $0<w<1$.
Enclose $w$ by bisection. Starting with the eight closed squares incident to
1 or 2, enclose each square of side $1/64$ by a disk and cover both image
disks with squares. Enumerating the columns and then their vertical spans
covers each disk, including boundary points. The 37019 squares close with
rightmost real-axis endpoint $237/64$. Thus $(4,1,1)$ has no finite address.

For $x^6+x^4-1$ the edge direction $(1,2,0)$ takes step 2 and then repeats
1222221. Subtract the smaller positive coordinate from the larger and
multiply the difference by $\lambda$. The program checks strict signs
by rational intervals and equality of projective directions by a zero
cross product modulo $f$. This witness and the grid approach build on the
[earlier certificates](https://github.com/the-omega-institute/trureturing-books/issues/9710#issuecomment-7592816475).
