# Parallel quantum queries for a hidden route

**One use or two coherent uses of the same unknown Octarcon route.** Choose equiprobable route depths one and a specified $d\ge2$. At each step sample one of the 64 bilateral gates independently and uniformly. Let $U=T_{a,b}$, $T_{a,b}(x)=axb^{-1}$, be the resulting real $4\times4$ matrix, acting on a complex four-level quantum signal. One call provides one ordinary use of this channel. Repeated calls reuse the same sampled word unless a redraw is stated. No controlled application or intermediate path history is supplied. The ideal projective-operator benchmark is $U_d=1-(1-p_d)^2/2$, with $p_d=(1+2(-1/2)^d)/3$ the probability that a given side lies in the projective Klein four subgroup $V$. Indeed the endpoint factors are independent, uniform within each quotient coset in $T/V=C_3$ for $T=A_4$, and one step lies in $S^2=(T\setminus V)^2$ surely. Conditional on that event the two depths have identical distributions. Knowing the full projective endpoint is an upper bound for any number of ordinary channel calls.

**Exact optima and the resource that attains them.** A single use gives success $1/2$, even with a reference of arbitrary dimension. Two parallel uses on a suitable entangled input attain $U_d$, including $7/8$ for $d=2$. Without an additional reference, the only pure two-register inputs attaining the bound are nine projective lines. All have Schmidt rank four across the two uses. If the sampled word survives between calls with probability $\alpha$ and is otherwise independently redrawn at the same depth, the two-call optimum is $1/2+\alpha(U_d-1/2)$. With independent unheralded replacement of each signal by $I_4/4$ with probability $\eta$, the advantage gains a further factor $(1-\eta)^2$.

1. Split the eight trigrams $S$ into the two nonzero cosets of $V$, each an orthonormal quaternion basis on unit lifts. For one coset on each side, the 16 bilateral matrices constitute a complete Hilbert–Schmidt orthogonal unitary basis: their inner product divided by four is $\langle a,c\rangle\langle b,e\rangle$ for unit lifts of $(a,b),(c,e)$, by the trace formula for left/right quaternion multiplication. Each such basis twirls a signal to $\operatorname{Tr}(X)I_4/4$, as follows from completeness of the vectorized matrices. Consequently the mean channel for every positive depth is the same completely depolarizing map. A reference cannot distinguish identical channels. This claim is about the independent uniform gate law. A finite zeta-zero histogram can have unequal cell weights.
2. Use as input the normalized vectorization $\operatorname{vec}(D)/2$ of $D=T_{i,i}$. Since $U$ is real orthogonal, the output of $U\otimes U$ is the normalized vectorization of $UDU^\top=T_{aia^{-1},\,bib^{-1}}$. Ignoring signs, the three possibilities for each conjugated axis $i,j,k$ read the corresponding $C_3$ residue exactly. The nine normalized matrices are orthogonal. One joint measurement therefore obtains both residues, enough to attain the full-operator optimum.
3. For necessity take the 16 orthonormal input vectors $e_{ij}=\operatorname{vec}(T_{i,j})/2$ with $i,j\in\{1,\mathbf i,\mathbf j,\mathbf k\}$. For fixed endpoint residues, averaging the remaining $V^2$ factors dephases in this basis: its 16 characters $(v,w)\mapsto\chi_i(v)\chi_j(w)$ are distinct, where $viv^{-1}=\chi_i(v)i$ on unit representatives. The two residues then permute the nonidentity axis indices cyclically in each slot and fix the identity index. A pure input with support $C$ thus produces support $s+C$ in this permutation action for residue-pair $s$. The full Bayes decision accepts depth one precisely on $E=(C_3\setminus\{0\})^2$; all likelihood inequalities there and on its complement are strict for $d\ge2$. To attain its value, the unions of the supports of $s+C$ over $s\in E$ and $s\notin E$ must be disjoint. If a cell of $C$ has an identity index, that index hides one of the residues and the unions intersect. With both indices nonidentity the action is regular on the nine cells. Two distinct occupied cells would impose a nonzero translation preserving $E$. Its translation stabilizer is trivial, as is seen by projecting onto either factor. Hence $C$ must be a single one of the nine axis-pair cells. Conversely each such cell works, and its defining matrix is orthogonal, so its vectorization is maximally entangled.
4. If the word is independently redrawn between uses, their joint average channel is the product of two completely depolarizing maps at either depth. The outputs common to both depth hypotheses contribute success exactly $1/2$ after equal-prior averaging. If at least one of the two signals is independently replaced, tracing it out removes its applied unitary, while the marginal mean action on the remaining signal is again depolarizing. Only reuse with both signals intact can contribute an advantage. The same two-use measurement is optimal for every $\alpha,\eta$, including endpoints where the hypotheses have identical outputs.

**Connection with the positive-zero clocks.** Using the base-2 and base-3 labels of the same zero occurrence gives this uniform independent-side law in the limiting experiment by the frozen fixed-base Landau limit and two-dimensional Weyl criterion. Reading the base-2 label twice instead gives $a=b$. One call on $\mathbf i$ now has three mutually orthogonal projective outputs directly revealing the residue; for depths one and two its optimal success is $3/4$. This change arises from the joint law of the two halves of the gate and the observer's allowed queries. No physical proper-time law is used. [Two-prime calibration](prime-phase-depth.md) · [Classical full-direction and operator benchmarks](projective-depth.md).

The finite replay below uses only integer quaternion products and rational counts. It checks normalized trace factorization before dividing by the norms, all 144 endpoint classes, all possible singleton and two-cell input supports, and the exact depth-two probabilities.

```python
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path
"""Recover one fixed bilateral trigram gate from exact projective outputs."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt

def canon(q):
    g = gcd(*q)
    sign = 1 if next(x for x in q if x) > 0 else -1
    return tuple(sign*x//g for x in q)

def mul(a, b):
    s,x,y,z=a; t,u,v,w=b
    return s*t-x*u-y*v-z*w,s*u+x*t+y*w-z*v,s*v+y*t+z*u-x*w,s*w+z*t+x*v-y*u

def bar(q):
    a,b,c,d=q
    return a,-b,-c,-d

S=[(1,*v) for v in product((-1,1),repeat=3)]
V=[tuple(int(i==j) for i in range(4)) for j in range(4)]
T=V+S
addresses=list(product(S,repeat=2))
def response(q):
    return [canon(mul(mul(a,q),bar(b))) for a,b in addresses]
def signature(table):
    return sorted(Counter(Counter(table).values()).items())
def fidelity(a,b):
    return Fraction(sum(x*y for x,y in zip(a,b))**2,sum(x*x for x in a)*sum(x*x for x in b))


axes=V[1:]
unit=(1,0,0,0)
def group_mul(a,b):return canon(mul(a,b))
def side_class(a):
    test=canon(mul(mul(a,V[1]),bar(a)))
    return V.index(test)-1  # identity class sends i to i; other two classes cycle it
def basis_operators(a,b):
    # Raw matrices with the two rotor normalization factors omitted.
    return tuple(mul(mul(a,e),bar(b)) for e in V)
def inner(a,b):return sum(x*y for x,y in zip(a,b))
def norm(a):return inner(a,a)
def dot_m(A,B):return sum(inner(u,v) for u,v in zip(A,B))
def ch(a,b,c,d):
    A=basis_operators(a,b);B=basis_operators(c,d)
    assert dot_m(A,B)==4*inner(a,c)*inner(b,d)
blocks=[[a for a in T if side_class(a)==k] for k in range(3)]
for a,b,c,d in product(T,repeat=4):ch(a,b,c,d)
basis=[basis_operators(a,b) for a,b in product(V,repeat=2)]
assert all(dot_m(A,B)==(4 if A==B else 0) for A,B in product(basis,repeat=2))
occupied=set(product(range(1,3),repeat=2))
def move(s,k):
    if s==0:return 0
    return 1+(s-1+k)%3
def support_union(cells,classes):
    return {(move(i,k),move(j,l)) for i,j in cells for k,l in classes}
res=set(product(range(3),repeat=2));classes0=res-occupied;cells=set(product(range(4),repeat=2))
singles=[c for c in cells if not (support_union([c],occupied)&support_union([c],classes0))]
assert set(singles)==set(product((1,2,3),repeat=2))
assert all(support_union([c,d],occupied)&support_union([c,d],classes0) for c,d in product(cells,repeat=2) if c!=d)
gates=list(product(S,repeat=2))
def cat(A,B):return tuple(group_mul(a,b) for a,b in zip(A,B))
def conv(h):
    out=Counter()
    for a,n in h.items():
        for b,m in h.items():out[cat(a,b)]+=n*m
    return out
h=Counter(gates);h2=conv(h);assert len(h2)==144
def matched(h):return sum(n for (a,b),n in h.items() if side_class(a) and side_class(b))
assert F(matched(h2),sum(h2.values()))==F(1,4)
# The two-use marker maps every one of the 144 endpoints to the correct
# pair of projective axes. The nine matrices have orthogonal vectorizations.
def pair_axes(a,b):
    return tuple(canon(mul(mul(g,axes[0]),bar(g))) for g in (a,b))
for a,b in product(T,repeat=2):
    assert pair_axes(a,b)==(axes[side_class(a)],axes[side_class(b)])
print("programs, endpoint maps, two-copy axis pairs",len(gates),len(h2),len(set(pair_axes(a,b) for a,b in h2)))
print("one/two-use optimum, depths one and two:",F(1,2),1-F(matched(h2),2*sum(h2.values())))
print("all successful no-reference pure probes:",sorted(singles))

```
