# Three-layer reading characters and the aggregate-trace countermodel

Let $A$ be a finite-dimensional unital associative real $*$-algebra
with a faithful positive tracial real functional satisfying
$\tau(a^*)=\tau(a)$. Left multiplication on the real inner product
$\tau(a^*b)$ gives a faithful $*$-representation. Thus $A$ is a sum of
$M_n(F)$ for $F=\mathbb R,\mathbb C,\mathbb H$, with the usual adjoints.
The full common group $G=SU(2)$ acts continuously by $*$-automorphisms.
Connectedness preserves every central summand, and simple connectedness
lifts the projective block actions to orthogonal, unitary or compact
symplectic actions. The 64 fine readings form a real basis of all
$\operatorname{Sa}(A)$, equivariantly identified with the tensor product
of three identical four-dimensional real layer spaces. The common
group acts factorwise, nontrivially on each layer, and fixes the sum
of the four layer basis vectors. Hence each layer is $[0]\oplus[1]$,
where $[j]$ has spin $j$ and complex dimension $2j+1$.
[#9966 review](https://github.com/the-omega-institute/trureturing-books/pull/9966#issuecomment-7684625293)

## Character enumeration

The complexified self-adjoint character of a block with defining lift
$V$ is $\operatorname{Sym}^2 V$ over $\mathbb R$, $V\otimes V^*$ over
$\mathbb C$, and $\bigwedge^2 V$ over $\mathbb H$. In the quaternionic
case $V$ has complex dimension $2n$ and the symplectic form identifies
the self-adjoint complexification with alternating forms. Every $SU(2)$
character is self-dual. The self-adjoint dimensions $n(n+1)/2$, $n^2$,
and $n(2n-1)$ give the respective bounds $n\le 10,8,5$. Half-integer
spins have even multiplicity in a real lift, and integer spins have
even multiplicity in a symplectic lift.

Any highest spin $j>3/2$ produces a spin above 3 in the real and
complex cases via spin $2j$. In the quaternionic case the exterior
square of a half-integer spin $j$ contains $2j-1$. An integer spin $j$
occurs in at least two copies, whose cross term contains $2j$.
These bounds exhaust the possible defining lifts. The replay uses
Clebsch–Gordan coupling, keeping total spin $J$ in the symmetric square
of a single spin $j$ precisely when $(-1)^{2j-J}=1$, with the opposite
sign for its exterior square. Distinct copies contribute an entire
tensor product to each square.

The target $([0]\oplus[1])^{\otimes 3}$ has multiplicities $(5,9,5,1)$
at spins $0,1,2,3$. Exactly 30 block lifts fit inside it and exactly
four multisets sum to it.

| Algebra | Defining gate lifts in block order |
| --- | --- |
| $M_8(\mathbb C)$ | $[3/2]\oplus 2[1/2]$ |
| $M_6(\mathbb C)\oplus M_3(\mathbb H)\oplus M_3(\mathbb C)\oplus M_2(\mathbb C)$ | $[3/2]\oplus[1/2]$, $2[1]$, $[1]$, $[1/2]$ |
| $M_6(\mathbb C)\oplus M_3(\mathbb C)\oplus M_3(\mathbb C)\oplus M_4(\mathbb R)$ | $[3/2]\oplus[1/2]$, $[1]$, $[1]$, $2[1/2]$ |
| $M_4(\mathbb C)\oplus M_3(\mathbb C)\oplus M_3(\mathbb C)\oplus M_3(\mathbb H)\oplus M_3(\mathbb H)$ | $[3/2]$, $[1]$, $[1]$, $2[1]$, $2[1]$ |

## Exact aggregate trace

Use the first multiblock model in the table and put
$p(q)=(I_6,qI_3,I_3,I_2)$ for every unit quaternion $q$. The
quaternionic lift acts by the real spin-1 rotation $R(g)$ on
$\mathbb H^3$. It commutes with $qI_3$ because its entries are real.
The map $q\mapsto p(q)$ is an injective unitary group homomorphism, so
the points obey $p(x)p(y)^*p(z)=p(xy^{-1}z)$. The self-adjoint block
multiplicities are $(2,4,3,1),(1,3,1,0),(1,1,1,0),(1,1,0,0)$.

Take the weighted sum of $\operatorname{Re}\operatorname{Tr}/n$ on
these blocks with weights $(1/6,1/2,1/6,1/6)$. Each normalized real
trace is tracial and its value on $a^*a$ is the sum of squared entry
norms divided by $n$. The positive weights therefore give a faithful
positive normalized real trace. The blockwise pairing is $(1,t,1,1)$
with $t=\operatorname{Re}(\bar x y)$. Its weighted sum is exactly
$(1+t)/2$ for every pair of unit quaternions. At antipodes, the four
values are $(1,-1,1,1)$ with aggregate zero. In the quaternionic block
the gate lift has $R(-1)=I_3$ and the point assignment has $p(-1)_H=-I_3$.
The witness is at the scope of conjugation on readings, commuting
unitary points and the aggregate pairing.

## Two hypotheses that force a single block

Assume the points commute with all implementing gates, preserve ternary
transport, and their based group $p_0^{-1}P$ is the unit quaternion
group as in the rank-five mother point theorem. For one common old
antipodal pair, additionally require a zero normalized pairing in
every central block. Each multiblock candidate has a complex
$M_3(\mathbb C)$ spin-1 block. Its gate commutant is scalar by Schur's
lemma. Projection of the based point group to $U(1)$ is a
homomorphism. Every unit quaternion is conjugate to a square $q^2$
with $q$ in the complex unit circle, and $[q,j]=q^2$ there. Hence the
projection is trivial even without continuity. All old point pairs
have value 1 in this block under either full complex trace or its real
part. The common blockwise zero excludes all three multisums and
leaves $M_8(\mathbb C)$. Its spin-$1/2$ isotypic space is the tensor
product of the two-dimensional multiplicity space and the
two-dimensional spin space. The point $I_4\oplus(Q(q)\otimes I_2)$
uses the defining complex representation $Q$ of the unit quaternions
on the multiplicity space and gives $(1+t)/2$ by full trace divided
by eight.

The generating-layer argument has its own premises. Suppose three
unital, gate-invariant real layer $*$-subalgebras commute pairwise and
generate $A$, each with a four-dimensional self-adjoint space
carrying $[0]\oplus[1]$. By the real block dimension formulas, such a
layer is $M_2(\mathbb C)$. The other possibilities are four
one-reading blocks, or $M_2(\mathbb R)$ and one one-reading block.
The one-dimensional reading spaces are fixed, and the connected
automorphism group of $M_2(\mathbb R)$ is a circle. The homomorphism
from $SU(2)$ to that circle is trivial by perfectness. Multiplication
maps the real tensor product of the three layer algebras onto $A$.
The two relative central imaginary
signs split that tensor product into four $M_8(\mathbb C)$ summands.
Each retained summand contributes 64 self-adjoint dimensions, so
$\dim_{\mathbb R}\operatorname{Sa}(A)=64$ forces exactly one retained
summand. An equivariant tensor product of reading spaces is a module
isomorphism. It supplies no multiplication map from layer algebras.

## Replay and open question

From the experiments repository root, run

```sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-aggregate-trace.py
```

The standard-library script enumerates block multisets by
Clebsch–Gordan coupling and computes the sixteen bilinear coefficients
of the quaternionic pairing with the Hamilton multiplication table.
The R526 character replay uses torus weights. The #9966 review ledger
checks the lifts within the four listed algebra types. The R527
independent matrix replay uses rotation Casimirs and a symbolic complex
matrix embedding of the quaternions. Their original executables were
rerun and compared with the corresponding archived outputs.

The bounded open question is the classification of finite-dimensional
complex worlds with at least two factors of dimension at least two,
whole-space normalized trace and both point and transformation closure,
when factorwise common gates can have finite or disconnected compact
closure under a relaxed full mother-left-translation convention.
[#9441](https://github.com/the-omega-institute/trureturing-books/issues/9441) · [#10012 finite example](https://github.com/the-omega-institute/trureturing-books/pull/10012)

Evidence appraisal followed Kassis, Agarwal, He, Patel and Brueckner
(2026). [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065)
