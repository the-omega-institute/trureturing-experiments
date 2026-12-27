import json, sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import lcm, prod

catalogue = json.load(sys.stdin, parse_float=F)
assert len(catalogue) >= 22 and catalogue[20] < 80 < catalogue[21]
u = catalogue[:21]
c, alpha, beta = map(F, ("1251.085994", "0.0001", "0.01"))
a, k = 2*alpha-1, 1-2*beta
g = k-a
def x(t):
    return t*t/(c+t*t)
nodes = list(map(x, u))
weights = [(1-t)**19 for t in nodes]
q = [(t-nodes[0])/(nodes[-1]-nodes[0]) for t in nodes]
mom = [sum(w*t**d for w,t in zip(weights,q))/sum(weights) for d in range(5)]
supports = ((0,1,2,3,20), (0,1,2,3,4))

def solve(ids):
    matrix = [[q[j]**d for j in ids]+[mom[d]] for d in range(5)]
    for j in range(5):
        row = next(i for i in range(j,5) if matrix[i][j])
        matrix[j], matrix[row] = matrix[row], matrix[j]
        matrix[j] = [v/matrix[j][j] for v in matrix[j]]
        for i in range(5):
            if i != j:
                matrix[i] = [v-matrix[i][j]*w for v,w in zip(matrix[i],matrix[j])]
    out = tuple((q[j],row[-1]) for j,row in zip(ids,matrix))
    assert min(w for _,w in out)>0
    assert [sum(w*t**d for t,w in out) for d in range(5)] == mom
    return out

laws = tuple(map(solve,supports))
D, D6 = [sum(w*t**d for t,w in laws[0])-sum(w*t**d for t,w in laws[1]) for d in (5,6)]
T = -a*g**5*D/2
assert D > 0 and D6 == sum(q[j] for j in (0,1,2,3,4,20))*D

def registered(t):
    return alpha+(1-alpha-beta)*t

W = lcm(*(w.denominator for law in laws for _,w in law))
P = lcm(alpha.denominator, *(registered(t).denominator for t in q))
rows = [[(int(W*w),int(P*registered(t))) for t,w in law] for law in laws]

@lru_cache(None)
def block_mass(route, signature):
    total = 0
    for w, p in rows[route]:
        probs = [p if active else int(P*alpha) for active,_ in signature]
        total += w*prod(z if bit else P-z for z,(_,bit) in zip(probs,signature))
    return total

def fold(route, blank, blocks):
    cells = []
    for suffix in product((0,1),repeat=5):
        word = (0,)+suffix
        cells.append(sum(prod(block_mass(route,tuple((i!=blank,word[i]^flip)
            for i in block)) for block in blocks) for flip in (0,1)))
    scale = W**len(blocks)*P**6
    assert sum(cells)==scale
    return cells,scale

def contrast(blank, blocks, expected):
    (left,scale),(right,_) = (fold(r,blank,blocks) for r in (0,1))
    delta = [l-r for l,r in zip(left,right)]
    target = F(expected)*scale/16
    assert target.denominator==1
    assert delta == [(-1)**sum(b)*target.numerator for b in product((0,1),repeat=5)]
    assert sum(map(abs,delta))==abs(32*target.numerator)
    return left,right,scale

full = (tuple(range(6)),)
first = ((0,), tuple(range(1,6)))
last = (tuple(range(5)), (5,))
held = (g*D6+6*a*D)*g**5/2
split = (a+g*mom[1])*g**5*D/2
count = 0
for mask in range(32):
    cuts = [0]+[i for i in range(1,6) if mask & (1<<(i-1))]+[6]
    blocks = tuple(tuple(range(i,j)) for i,j in zip(cuts,cuts[1:]))
    for blank, live in ((2,(full,)),(0,(full,first)),(5,(full,last))):
        contrast(blank,blocks,-T if blocks in live else 0)
    contrast(-1,blocks,held if blocks==full else split if blocks in (first,last) else 0)
    count += 1
l1,r1,s1 = contrast(2,((0,1,3,4,5),(2,)),-T)
l2,r2,s2 = contrast(2,full,-T)
assert all(v*s2 == w*s1 for v,w in zip(l1+r1,l2+r2))
assert 0 < split/held < 1
print(f"Exact catalogue-center word check: D={float(D):.15g}, T={float(T):.15g}, all-q collision h={float(split/held):.15g}")
print(f"Verified {4*count} setting/schedule pairs and exact noncontiguous equality on both routes.")

class I:
    def __init__(self, lo, hi=None):
        self.lo, self.hi = F(lo), F(lo if hi is None else hi)
    def __add__(self, b):
        return I(self.lo+b.lo,self.hi+b.hi)
    def __sub__(self, b):
        return I(self.lo-b.hi,self.hi-b.lo)
    def __mul__(self, b):
        terms = [s*t for s,t in product((self.lo,self.hi),(b.lo,b.hi))]
        return I(min(terms),max(terms))
    def __truediv__(self,b):
        assert b.lo*b.hi>0
        return self*I(1/b.hi,1/b.lo)
    def __pow__(self,n):
        assert self.lo>=0
        return I(self.lo**n,self.hi**n)
def add(xs):
    return sum(xs,I(0))
def bound(b):
    return max(abs(b.lo),abs(b.hi))
def x(t):
    return t*t/(c+t*t)
c = F("1251.085994")
u = catalogue[:21]
e = F(3,10**9)
X = [I(x(t-e),x(t+e)) for t in u]
assert len(X)==21 and u[-1]+e<80 and all(l.hi<r.lo for l,r in zip(X,X[1:]))
W = [(I(1)-z)**19 for z in X]
assert c-18*80**2-F(19,4)<0
tail = (80**2+F(1,4))*(1-x(F(80)))**19/6
Z = add(W)+I(0,tail)
def numerator(ids):
    cap = add(W[i]*prod((z-X[j] for j in ids),start=I(1))
              for i,z in enumerate(X) if i not in ids)
    tail_upper = tail*prod(1-X[j].lo for j in ids)
    return cap+I(0,tail_upper)
supports = ((0,1,2,3,20),(0,1,2,3,4))
for ids in supports:
    for j in ids:
        rest = tuple(i for i in ids if i!=j)
        den = prod((X[j]-X[i] for i in rest),start=I(1))
        assert (numerator(rest)/den/Z).lo>0
span = X[20]-X[0]
D = (X[20]-X[4])*numerator((0,1,2,3))/Z/span**5
a,k = F("-0.9998"),F("0.98")
g = k-a
T = I(-a*g**5/2)*D
m = numerator((0,))/Z/span
R = I(1)+add((X[j]-X[0])/span for j in range(1,5))
s = I(-a)/(I(1)-m)
assert 0<m.lo and m.hi<1 and s.hi<g and (s*m).hi<k<-a
f = I(g)*(R-I(2)*m)
for n in range(5):
    assert bound(f+I(n*a-(4-n)*k))<-a
cap = T*(s/I(g))**2
assert F("2.37129e-6")<T.lo<=T.hi<F("2.37146e-6")
assert cap.hi<F("6.1846e-7")
print(f"Exact interval assertions: 2.37129e-6 < T < 2.37146e-6; all-nonconstant TV < 6.1846e-7")
print(f"Displayed bounds: T in [{float(T.lo):.15g}, {float(T.hi):.15g}], tail mass <= {float(tail):.15g}")
