# Endpoint depth from projective readouts

**Which endpoint experiment distinguishes a single traversal from a double traversal?** The route depth is either one or a known $d\ge2$, with equal prior probabilities. At each step the two trigram labels are independent and uniform among the eight in §38.18. Keep the sampled word fixed across the separate input preparations of one experiment. Measure the full projective quaternion line exactly in a calibrated frame. This is a single-trial ideal arithmetic observer for a hidden word with a specified prior. It asks for its depth rather than its address.

Write $T=A_4,\ V=\{1,i,j,k\},\ S=T\setminus V$. A projective endpoint operator is $(a,b)\in T^2$, acting by $q\mapsto aqb^{-1}$. Each side after $d$ letters has probability $p=p_d=(1+2(-1/2)^d)/3$ of being in $V$: the coset walk on $C_3=T/V$ has $p_1=0,\ p_{d+1}=(1-p_d)/2$. Cosets are internally uniform, and the two sides are independent. A one-step endpoint lies in $S^2$ surely. For depth $d$ its mass there is $(1-p)^2$, uniform within $S^2$, so the optimum success from an exactly known projective operator is
$$
U_d=1-\frac{(1-p)^2}{2}.
$$
The overlapping endpoints have genuinely different decompositions. For $d=2$ each elementary address has 16 projectively equal two-step words (four one-sided two-step representations per side). Equal matrix endpoints cannot decide those words with certainty.

**One native input.** Normalize an input $u\in T$ to the identity by conjugating the right label and multiplying the output on the right by $u^{-1}$. The observation is $h=ab^{-1}$. Given the depth it is uniform within its two classes $V,S$: conjugation and the uniform factor law make the counts constant on each coset; inversion symmetry in the quotient equates the two nonzero cosets. Membership in $V$ has probabilities $1/2$ at depth one and $p^2+(1-p)^2/2$ at depth $d$. Since $0<p\le1/2$, the best decision guesses depth one on $h\in V$, attaining
$$
L_d=\frac12+\frac{p(2-3p)}4 .
$$

**A second native input that helps, and one that cannot.** On a relative input $x$, retaining $h$ strips the left factor, giving $bxb^{-1}$. For $x\in V\setminus\{1\}$, conjugation rotates the three nonidentity members of $V$ by the quotient $T/V$. The observed axis reveals $b\bmod V$ exactly and $h\bmod V$ now supplies $a\bmod V$. The observer attains $U_d$, the complete-endpoint optimum. For an order-three $x$, the possible $b$'s after both records form a coset of $C_T(x)$; it contains exactly one representative in each residue class modulo $V$. Conditional on the actual residues of both factors and $h$, these three classes therefore give exactly the same distribution for the extra observation (four possibilities equiprobable). The second input adds zero information about the depth after the first native reading, yielding $L_d$ again. These statements concern the relative input $q_2q_1^{-1}$ after normalizing the first preparation. At $d=2$ an added half turn raises success from $9/16$ to $7/8$; an added third turn, useful for identifying a gate address, leaves it at $9/16$.

**Arbitrary single preparation and sharp height.** For arbitrary projective $q$, the 144 operators split into fibers given by simultaneous right multiplication on the two labels by $(qkq^{-1},k)$ for $k\in K=T\cap q^{-1}Tq$. All points within a fiber have the same $a,b$ residues if $|K|=1$ or 2, giving $U_d$. For $|K|=3$, each fiber visits all three residues of $b$ once, with $a$'s residue determined by $r_a-\sigma r_b$ for $\sigma=\pm1$. This sign is fixed by the isomorphism of the two cyclic subgroups under conjugation, independently of the fiber. The only likelihood information left is whether $r_a=\sigma r_b$, with the same probabilities as above. For $|K|=12$, $q$ normalizes $T$, returning to the native input analysis. Thus these latter cases give $L_d$. By the integer norm enumeration in the native identification result, primitive squared norms 1–4 give only common groups of order 3 or 12. The single projective input $(2,1,0,0)$ has primitive squared norm 5 and common group of order two. A single readout of it attains $7/8$ for one versus two. Its 32 distinct outputs leave the exact 64-way address ambiguous. For an actual integer-divisibility experiment use the scaled representative $4(2,1,0,0)$. Inferring depth and identifying the gate require different preparations, even with exactly the same class of endpoint observers.

Code below uses only integer quaternion coordinates and rational probabilities. It exhausts all $12^2$ ordered native input pairs at each depth from two through eight, both exceptional one-probe types and full operator readout.

```python
"""Depth testing with a fixed hidden word, repeated on calibrated projective probes."""
from collections import Counter
from fractions import Fraction
from itertools import product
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


operators=list(product(T,repeat=2))

def outputs(q):
    return [canon(mul(mul(a,q),bar(b))) for a,b in operators]

def subgroup(q):
    return sum(canon(mul(mul(q,b),bar(q))) in T for b in T)

def dist(a,q):
    r=Counter()
    for x,y in zip(q,a):r[x]+=y
    return r

def success(first,second,obs):
    u,v=dist(first,obs),dist(second,obs)
    return sum(max(u[k],v[k]) for k in u.keys()|v.keys())/2

def prob(d):
    p=(1+2*Fraction(-1,2)**d)/3
    return p,[((p/4) if a in V else (1-p)/8)*((p/4) if b in V else (1-p)/8) for a,b in operators]
one=prob(1)[1]; baseline=outputs(V[0]); probes=[(2,1,0,0),(1,1,1,0),(2,2,1,0),*T]
for depth in range(2,9):
    p,alt=prob(depth)
    full=1-(1-p)**2/2
    compressed=Fraction(1,2)+p*(2-3*p)/4
    assert success(one,alt,operators)==full and success(one,alt,baseline)==compressed
    for q in probes:
        assert success(one,alt,outputs(q))==(full if subgroup(q)<=2 else compressed)
    for x in T:
        for y in T:
            relative=canon(mul(y,bar(x)))
            assert success(one,alt,list(zip(outputs(x),outputs(y))))==(full if relative in V[1:] else compressed)
    print(depth,p,compressed,full)

```
