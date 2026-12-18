from itertools import permutations,product,combinations
from fractions import Fraction as F
import sympy as s
points=[a for a in product(range(5),repeat=3) if sum(x*x for x in a)==17]
edges=[(i,j) for i,p in enumerate(points) for j,q in enumerate(points) if sum((x-y)**2 for x,y in zip(p,q))==2]
def dot(p,q):return sum(i*j for i,j in zip(p,q))
def action(g):
    return [points.index(tuple(p[i] for i in g)) for p in points]
perms=list(permutations(range(3)))
def parity(g):
    return (-1)**sum(g[i]>g[j] for i,j in combinations(range(3),2))
I=s.eye(12); acts=[]
for g in perms:
    a=action(g)
    M=s.zeros(12)
    for h,(i,j) in enumerate(edges):M[edges.index((a[i],a[j])),h]=1
    acts.append(M)
print('characters',[(g,A.trace()) for g,A in zip(perms,acts)])
assert all(A.trace()==(12 if g==(0,1,2) else 0) for g,A in zip(perms,acts))
P=sum(acts,s.zeros(12))/6
Q=sum((parity(g)*A for g,A in zip(perms,acts)),s.zeros(12))/6
S=I-P-Q
for a in [P,Q,S]:assert a*a==a and a.T==a
assert [a.rank() for a in (P,Q,S)]==[2,2,8]
J=s.zeros(12)
for h,(i,j) in enumerate(edges):J[edges.index((j,i)),h]=1
assert all(J*A==A*J for A in acts)
print('reversal ranks',[(a*(I+J)/2).rank() for a in (P,Q,S)],[(a*(I-J)/2).rank() for a in (P,Q,S)])
assert [(a*(I+J)/2).rank() for a in (P,Q,S)]==[2,0,4]
# No-error coherent extraction into the ordered-arc label register.
G=s.Matrix([[s.Rational(dot(p,q),17)**3 for q in points] for p in points])
Gi=G.inv()
M=s.Matrix([[Gi[i,h]*Gi[j,k] for h,k in edges] for i,j in edges]).inv()
# On the twelve arc records, the best common success probability is the smallest eigenvalue of M.
lo=s.Rational(1017289,10**9);hi=s.Rational(1017291,10**9)
assert (M-lo*I).is_positive_definite
assert (M-hi*I).det()<0
print('coherent success',float(lo),float(hi))
# Number of complex dimensions in the full commutant, also counted by pair orbits.
pair_orbits=set()
for i,j in product(range(12),repeat=2):
    pair_orbits.add(min((list(A[:,i]).index(1),list(A[:,j]).index(1)) for A in acts))
assert len(pair_orbits)==24
print('commutant dimension',len(pair_orbits))
# A sign twist: exchange the trivial and sign blocks, preserving the standard block.
Z=s.zeros(12)
for basepoint in [next(h for h,(i,j) in enumerate(edges) if sum(points[i])==v) for v in (5,7)]:
    for g,A in zip(perms,acts):
        ix=list(A[:,basepoint]).index(1)
        Z[ix,ix]=parity(g)
assert Z*Z==I
assert all(Z*A*Z==parity(g)*A for g,A in zip(perms,acts))
assert Z*P*Z==Q and Z*S*Z==S
# One test generator of trace-square 1/2 in each simple factor.
t2=s.diag(1,-1)/2;t4=s.diag(1,-1,0,0)/2
kron=s.kronecker_product
def index(matrix):return (matrix*matrix).trace()
print('arc indices',index(kron(s.eye(2),t4)),index(t2),index(t2))
Il=index(kron(t2,s.eye(4)))*2
Ir=Il
I4=4*index(kron(s.eye(2),t4))
assert (I4,Il,Ir)==(4,4,4)
print('transition indices',I4,Il,Ir)
for Ic,Il,Ir,angle in [(1,s.Rational(1,2),s.Rational(1,2),s.Rational(3,10)),(I4,Il,Ir,s.Rational(3,8))]:
    assert Il/(Il+Ir+s.Rational(2,3)*Ic)==angle

