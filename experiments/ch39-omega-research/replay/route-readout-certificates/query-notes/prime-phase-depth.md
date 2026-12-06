# Bilateral gates from two prime clocks

**A repeated zero ordinate can give two independent gate labels in the limit, or force both labels to be the same.** Draw one positive zeta-zero ordinate, with multiplicity, uniformly through height $H$ at each step. Steps use independent draws with replacement. For prime $r$ let $j_r(\gamma)=\lfloor 8\{\gamma\log(r)/(2\pi)\}\rfloor$ and use the corresponding trigram in lexicographic $(-,+)$ sign order. Hold the sampled route fixed across all its endpoint measurements.

The book's classical RH theorem [Chapter 3](https://github.com/the-omega-institute/trureturing-books/blob/6c2ab9cde668c27310f4993d7b18167de1ff56fb/books/omega-unification/en/ch03-riemann-zeros-fejer-and-landau.md#thm-ou-ch03-imported-rh) supplies the critical-line reading. The [frozen fixed-base Landau phase limit, Appendix C](https://github.com/the-omega-institute/trureturing-books/blob/6c2ab9cde668c27310f4993d7b18167de1ff56fb/books/omega-unification/en/appendix-c.md) gives a phase sum $O_x(H)$ at each fixed real $x>1$. The positive zero count grows like $H\log H/(2\pi)$. For each nonzero integer pair $(m,n)$, take $x=2^m3^n$ or its reciprocal, which is greater than one by unique factorization; taking the reciprocal conjugates the sum. Dividing by the zero count annihilates every nonconstant Fourier coefficient. Weyl equidistribution on the two-torus then yields equal limiting mass $1/64$ in the half-open phase rectangles. Thus reading the clocks for 2 and 3 on the **same** ordinate supplies the independent uniform gate sides used in [the depth experiment](projective-depth.md). No hypothesis that adjacent zero ordinates are statistically independent enters this calibration. For fixed $d$, the classification probabilities converge because they are finite sums of maxima of polynomials in the rectangle frequencies.

For a control experiment read the 2-clock twice on the same ordinate. Each side still has the same asymptotically uniform marginal on the eight trigrams. The endpoint always acts by conjugation, $q\mapsto aqa^{-1}$; the identity input is completely blind. An involution input gives the residue of $a\bmod V$. One stage has nonzero residue with certainty, depth $d$ has zero residue with probability $p_d=(1+2(-1/2)^d)/3$, and its nonzero part has the same conditional law as the single-stage experiment. The full-operator optimum becomes $(1+p_d)/2$. A single order-three native input gives four equally probable readings at either depth because each centralizer coset contains one element of each residue. For the independent-prime pair the corresponding full success is $1-(1-p_d)^2/2$. With $d=2$ these are $3/4$ and $7/8$.

**First 10,000 positive ordinates.** Enclose each row of [Odlyzko's catalogue](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/) by its stated radius $3\cdot10^{-9}$. Arb certified every floor uniquely at 128 bits. The independent-prime clocks occupy all 64 addresses, each 74–202 times, and the repeated 2-clock occupies eight addresses, each 964–1366 times. For equiprobable one versus two, the exact ideal guessing probabilities for this finite empirical distribution are

| Full projective endpoint observation | Same ordinate read at 2 and 3 | Same ordinate read at 2 and 2 |
|---|---:|---:|
| Identity input | 0.56225006 | 0.5 |
| Identity and order-two input $i$ | 0.87499748 | 0.749996 |
| Identity and order-three input $[1:-1:-1:-1]$ | 0.56683535 | 0.52986637 |
| Single primitive norm-five input $[2:1:0:0]$ | 0.87499748 | 0.749996 |
| Full projective operator | 0.87499748 | 0.749996 |

The decimal numbers in the table terminate exactly from integer frequencies. Conjugacy within cosets only becomes exactly uniform in the limiting model. At finite height these unequal class counts leave the order-three measurement with a small amount of additional depth information. No elapsed time or spacetime metric is an input to this discrimination experiment.

The reproducible script below takes the uncompressed `zeros1` text from the linked catalogue as its argument, checks its SHA-256 digest, certifies both bin indices at every ordinate and counts the two-step products with multiplicities. It uses Python and python-flint.

```python
from fractions import Fraction
from collections import Counter
from itertools import product
from hashlib import sha256
from pathlib import Path
from flint import arb,ctx
import sys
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


ctx.prec=128
raw=Path(sys.argv[1]).read_bytes()
assert sha256(raw).hexdigest()=="3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632"
rates=[4*arb(x).log()/arb.pi() for x in (2,3)]
def index(u):
    f=u.floor()
    assert f.is_exact(),u
    return int(f.unique_fmpz())%8
def operator_product(A,B):
    return tuple(canon(mul(x,y)) for x,y in zip(A,B))
def experiment(hist,queries):
    n=sum(hist.values())
    w=Counter()
    for a,na in hist.items():
        for b,nb in hist.items():w[operator_product(a,b)]+=na*nb
    def outcome(g):
        if not queries:return g
        a,b=g
        return tuple(canon(mul(mul(a,q),bar(b))) for q in queries)
    left=Counter();right=Counter()
    for a,na in hist.items():left[outcome(a)]+=na*n
    for a,na in w.items():right[outcome(a)]+=na
    return Fraction(sum(max(left[k],right[k]) for k in left.keys()|right.keys()),2*n*n)
hist2=Counter();hist3=Counter()
for row in raw.splitlines()[:10000]:
    g=arb(row.strip().decode(),"0.000000003");i,j=[index(g*w) for w in rates]
    hist2[(S[i],S[i])]+=1
    hist3[(S[i],S[j])]+=1
for name,h in [('2,2',hist2),('2,3',hist3)]:
    print(name,len(h),min(h.values()),max(h.values()))
    for label,qs in [('one identity',[V[0]]),('identity and half',[V[0],V[1]]),('identity and third',[V[0],S[0]]),('norm five',[(2,1,0,0)]),('full',[])]:
        v=experiment(h,qs);print(label,v,float(v))

```
