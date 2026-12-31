import itertools as it
import sympy as s
P=list(it.permutations(range(3)))
def parity(p): return sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2
E=[p for p in P if parity(p)==0]; O=[p for p in P if parity(p)==1]
C=sum(([e,o] for e,o in zip(E,O)),[])
sets={p:{3*c+p[c] for c in range(3)} for p in P}
edges={p:next(iter(sets[p]&sets[C[(i+1)%6]])) for i,p in enumerate(C)}
assert len(set(edges.values()))==6
for p,q in it.combinations(P,2):
    assert len(sets[p]&sets[q])==int(parity(p)!=parity(q))
for z in range(9): assert sum(z in sets[p] for p in P)==2
for u,v in it.combinations(range(9),2):
    assert sum({u,v}<=sets[p] for p in P)==int(u//3!=v//3 and u%3!=v%3)
b=s.Rational(1,24)
B=s.Matrix([[s.Rational(1,6),b,s.I*b],[b,s.Rational(1,6),b],[-s.I*b,b,s.Rational(1,6)]])
def embed(B,p):
    J=s.zeros(9)
    for i,j in it.product(range(3),repeat=2): J[3*i+p[i],3*j+p[j]]=B[i,j]
    return J
def minors(B):
    return [s.simplify(B.extract(T,T).det()) for n in range(1,4) for T in it.combinations(range(3),n)]
assert all(x.is_positive for x in minors(B))
J=sum((embed(B,p) for p in P),s.zeros(9))
assert J==J.H and J.rank()==9
assert s.Matrix(3,3,lambda c,d:sum(J[3*c+r,3*d+r] for r in range(3)))==s.eye(3)
assert B[0,1]*B[1,2]*B[2,0]==-s.I*b**3
x=(4-s.sqrt(13))/24
J2=s.zeros(9)
for i,p in enumerate(C):
    D=B.copy()
    j=edges[p]//3;k=edges[C[(i-1)%6]]//3
    assert j!=k
    D[j,j]=x;D[k,k]=s.Rational(1,3)-x
    m=minors(D)
    assert all(t.is_positive for t in m[:-1]) and m[-1]==0
    J2+=embed(D,p)
assert (J2-J).applyfunc(s.simplify)==s.zeros(9)
print("PASS: six cycle, all 9 coordinates, 36 coordinate pairs, rank9 CPTP Choi, six nonreal triple products, six literal rank2 PSD blocks")
print(C)
