from collections import Counter
from itertools import product, combinations
import sympy as s

points = [s.Matrix(p) for p in product(range(5), repeat=3) if sum(a*a for a in p) == 17]
n = len(points)
def dist(i,j):
    v = points[i]-points[j]
    return int(v.dot(v))
pairs = list(combinations(range(n),2))
edges = [(i,j) for i,j in pairs if dist(i,j)==2]
print('spectrum',sorted(Counter(dist(i,j) for i,j in pairs).items()))
directions = [points[i]-points[j] for i,j in edges]
rho=sum((v*v.T/v.dot(v) for v in directions),s.zeros(3))/len(edges)
projector=s.eye(3)-s.ones(3)/3
assert rho==projector/2
edge_ordered=edges+[(j,i) for i,j in edges]
gram=s.Matrix([[a.dot(b)/17 for b in points] for a in points])
for k in (1,2,3):
    G=gram.applyfunc(lambda v:v**k)
    bad_ranks=[]
    for j in range(n):
        bad=[i for i in range(n) if dist(i,j)!=2]
        bad_ranks.append(G.extract(bad,bad).rank())
    print('copies, ranks',k,G.rank(),sorted(set(bad_ranks)))
    assert (G.rank()==max(bad_ranks)==min(bad_ranks)) if k<3 else G.rank()==9
G=gram.applyfunc(lambda v:v**3)
inv=G.inv()
restricted=s.Matrix([[inv[i,h]*inv[j,k] for h,k in edge_ordered] for i,j in edge_ordered])
success=restricted.inv()
for orbit in (5,7):
    vals={success[idx,idx] for idx,(i,j) in enumerate(edge_ordered) if sum(points[i])==orbit}
    assert len(vals)==1
    val=vals.pop()
    print('optimal unambiguous acceptance',orbit,val, float(val))
# Uniform conclusive label measurement. Its success on each one-side state is eta.
eta=s.Rational(1,100)
while not (G-eta*s.eye(n)).is_positive_definite:
    eta/=2
print('constructive uniform label lower bound',eta,'joint',eta**2)
# For same-orbit chords KK* is the plane projector.
u=s.ones(3,1)/s.sqrt(3)
K=(s.kronecker_product(s.eye(3),u.T)-s.kronecker_product(u.T,s.eye(3)))/s.sqrt(2)
assert K*K.T==projector
for i,j in edges:
    output=K*s.kronecker_product(points[i],points[j])/17
    assert s.simplify(output.dot(output)-s.Rational(sum(points[i])**2,867))==0
    assert output.cross(points[i]-points[j])==s.zeros(3,1)

