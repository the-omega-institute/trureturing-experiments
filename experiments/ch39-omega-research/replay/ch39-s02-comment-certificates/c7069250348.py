from itertools import product,permutations,combinations
from collections import Counter
import sympy as s
pts=[p for p in product(range(5),repeat=3) if sum(x*x for x in p)==17]
edges=[(i,j) for i,p in enumerate(pts) for j,q in enumerate(pts) if sum((x-y)**2 for x,y in zip(p,q))==2]
n=len(edges)
degrees=Counter(i for i,j in edges)
def sign(g):return (-1)**sum(g[i]>g[j] for i,j in combinations(range(3),2))
def act(g):
    ix=[pts.index(tuple(p[i] for i in g)) for p in pts]
    return s.Matrix(n,n,lambda a,b:int((ix[edges[b][0]],ix[edges[b][1]])==edges[a]))
group=list(permutations(range(3)));A=[act(g) for g in group];I=s.eye(n)
P=sum(A,s.zeros(n))/6;Q=sum((sign(g)*a for g,a in zip(group,A)),s.zeros(n))/6;S=I-P-Q
B=s.Matrix(9,n,lambda i,j: (1/s.sqrt(degrees[i]) if edges[j][0]==i else 0))
assert B*B.T==s.eye(9)
K=I-B.T*B
assert all(K*a==a*K for a in A)
assert [((I-K)*a).rank() for a in (P,Q,S)]==[2,1,6]
assert [(K*a).rank() for a in (P,Q,S)]==[0,1,2]
weights=[]
local=[]
for i in range(9):
    D=s.diag(*[int(p==i) for p,q in edges])
    T=K*D*K
    assert T*T==T
    if T.rank():
        assert T.rank()==1
        weights.append(((Q*T).trace(),(S*T).trace()))
        local.append(T)
assert len(local)==3 and sum(local,s.zeros(n))==K
assert all(pair==(s.Rational(1,3),s.Rational(2,3)) for pair in weights)
print('surviving/lost ranks',(2,1,6),(0,1,2),'local loss projectors',weights)
# Scalar phases z_4 and z_R on the lost standard line in the multiplicity space
# and the lost sign line. The commuting test mixes them on every local rank-one projector.
assert all((Q*T*S).rank()==1 for T in local)
# Generator 6Y on the four, on the left source and on the right source.
four=[1,1,1,-3]
left=[0,0];right=[-3,3]
print('6Y left',[[a-b for b in left] for a in four])
print('6Y right',[[a-b for b in right] for a in four])
assert [sum(x) for x in (four,left,right)]==[0,0,0]
# For every distance shell of directed nonloop arcs, record regular S3 multiplicity.
counts=Counter(sum((x-y)**2 for x,y in zip(p,q)) for p in pts for q in pts if p!=q)
assert all(all(pts.index(tuple(pts[i][k] for k in g))!=i or pts.index(tuple(pts[j][k] for k in g))!=j for g in group[1:]) for i,j in permutations(range(9),2))
print('squared lattice distance, regular multiplicity',sorted((k,v//6) for k,v in counts.items()))

