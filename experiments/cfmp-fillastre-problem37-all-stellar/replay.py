# Exact actual single-edge and interleaved vertex/edge cuts; all weighted areas arbitrary H.
from itertools import combinations,product
import sympy as S
M=S.Matrix; t,a,b=S.symbols('t a b', real=True)
H=S.symbols('H0:6'); O=M([0,0,0]); X=M([1,0,0]);Y=M([0,1,0]);Z=M([0,0,1])
N0=[-X,-Y,-Z,X+Y+Z]; hs0=[0,0,0,t]
V0=[O,t*X,t*Y,t*Z]
sample={t:1,a:S.Rational(1,3),b:S.Rational(1,7)}
def norm(v):return S.sqrt(S.simplify(v.dot(v)))
def weighted_area(ns,hs,vs):
    act=[]
    for v in vs:
        act.append({i for i,(n,h) in enumerate(zip(ns,hs)) if S.simplify(n.dot(v)-h)==0})
    acc=0; edge_set=set()
    for i,n in enumerate(ns):
        face=[j for j in range(len(vs)) if i in act[j]]
        assert len(face)>=3
        adj={j:[k for k in face if k!=j and len(act[j]&act[k])>=2] for j in face}
        assert all(len(adj[j])==2 for j in face)
        order=[face[0],adj[face[0]][0]]
        while True:
            j,k=order[-2:]; nxt=next(l for l in adj[k] if l!=j)
            if nxt==order[0]:break
            assert nxt not in order
            order.append(nxt)
        assert set(order)==set(face)
        varea=O
        for j,k in zip(order,order[1:]+order[:1]):
            edge_set.add(tuple(sorted((j,k))))
            varea=varea+vs[j].cross(vs[k])/2
        area=S.expand(varea.dot(n)/norm(n))
        sign=S.sign(area.subs(sample))
        assert sign in [-1,1]
        acc+=H[i]*sign*area/3
    return S.expand(acc),edge_set

def edge_dec(L,s,d,rp1,rp2,rq1,rq2,H1,H2,H3,H4,Hn):
    m1=S.simplify(d.dot(rq1-rp1));m2=S.simplify(d.dot(rq2-rp2))
    assert S.simplify(rq1-rp1-m1*d)==O
    assert S.simplify(rq2-rp2-m2*d)==O
    k1=norm(d.cross(rp1)); k2=norm(d.cross(rp2)); kn=norm(d.cross(rp2-rp1))
    cp=norm(rp1.cross(rp2))/2; cq=norm(rq1.cross(rq2))/2
    A=(H1*k1+H2*k2-Hn*kn)/3
    B=(H1*k1*m1/2+H2*k2*m2/2+H3*cp+H4*cq-Hn*kn*(m1+m2)/2)/3
    return S.expand(A*L*s+B*s*s)
def vertex_dec(s,r1,r2,r3,W12,W13,W23,Wcap):
    return S.expand(s*s*(W12*norm(r1.cross(r2))/2+W13*norm(r1.cross(r3))/2+W23*norm(r2.cross(r3))/2-Wcap*norm((r2-r1).cross(r3-r1))/2)/3)
q0,_=weighted_area(N0,hs0,V0)
# Single edge AB cut y+z>=a.
NE=N0+[-Y-Z]; hsE=hs0+[-a]
VE=[M(v) for v in [(0,a,0),(t-a,a,0),(0,0,a),(t-a,0,a),(0,t,0),(0,0,t)]]
qe,edges=weighted_area(NE,hsE,VE)
D=edge_dec(t,a,X,Z,Y,-X+Z,-X+Y,H[1],H[2],H[0],H[3],H[4])
assert S.simplify(qe-q0+D)==0
ball={h:1 for h in H}
assert S.simplify(qe.subs(ball)-((3+S.sqrt(3))*t*t/2-(2-S.sqrt(2))*t*a-((S.sqrt(3)-1)/2+S.sqrt(2))*a*a)/3)==0
assert qe.subs(ball).subs({t:1,a:1}).simplify()==0
# Edge then vertex at (0,a,0), x+y+2z>=a+b.
NEV=NE+[-X-Y-2*Z]; hsEV=hsE+[-a-b]
VEV=[M(v) for v in [(0,a+b,0),(b,a,0),(0,a-b,b),(t-a,a,0),(0,0,a),(t-a,0,a),(0,t,0),(0,0,t)]]
qev,eev=weighted_area(NEV,hsEV,VEV)
DE=vertex_dec(b,Y,X,-Y+Z,H[2],H[0],H[4],H[5])
assert S.simplify(qev-qe+DE)==0
# Vertex then edge along cut-face z=0, x+y+2z>=a+b.
NV=N0+[-X-Y-Z]; hsV=hs0+[-a]
VV=[M(v) for v in [(a,0,0),(0,a,0),(0,0,a),(t,0,0),(0,t,0),(0,0,t)]]
qv,_=weighted_area(NV,hsV,VV)
DV=vertex_dec(a,X,Y,Z,H[2],H[1],H[0],H[4])
assert S.simplify(qv-q0+DV)==0
NVE=NV+[-X-Y-2*Z];hsVE=hsV+[-a-b]
VVE=[M(v) for v in [(a+b,0,0),(0,a+b,0),(a-b,0,b),(0,a-b,b),(0,0,a),(t,0,0),(0,t,0),(0,0,t)]]
qve,eve=weighted_area(NVE,hsVE,VVE)
DVE=edge_dec(S.sqrt(2)*a,b,(-X+Y)/S.sqrt(2),X,-X+Z,Y,-Y+Z,H[2],H[4],H[1],H[0],H[5])
assert S.simplify(qve-qv+DVE)==0
# For each interleaving compare triple-normal solutions with literal prescribed vertices at exact closed points.
def check_vertices(ns,hs,vs):
    forms=[]
    for I in combinations(range(len(ns)),3):
        A=M.vstack(*(ns[i].T for i in I))
        if A.det()!=0: forms.append(A.inv()*M([hs[i] for i in I]))
    count=0
    for ai,bi in product(range(0,11),repeat=2):
        if bi>ai or ai+bi>10:continue
        sub={t:1,a:S.Rational(ai,10),b:S.Rational(bi,10)}
        valid=set()
        for v in forms:
            z=v.subs(sub)
            if all(n.dot(z)<=S.sympify(h).subs(sub) for n,h in zip(ns,hs)):
                valid.add(tuple(z))
        assert valid=={tuple(v.subs(sub)) for v in vs}
        count+=1
    return count
count=check_vertices(NEV,hsEV,VEV)+check_vertices(NVE,hsVE,VVE)
print('mixed edge+vertex arbitrary H identities PASS, exact closed vertex panels',count)
print('ball single edge',S.collect(qe.subs(ball),t))
print('ball edge then vertex',S.collect(qev.subs(ball),t))
print('ball vertex then edge',S.collect(qve.subs(ball),t))
