"""Independent algebra and vertex-enumeration review of symmetry-moment.py."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import importlib.util
import itertools
import json
import random

B=Path(__file__).parent
source=B.parent/'symmetry-moment.py'
spec=importlib.util.spec_from_file_location('supplier',source)
s=importlib.util.module_from_spec(spec);spec.loader.exec_module(s)
# Tiny exact matrix diagnostics use unit scaling. This does not mutate sources.
s.tent.P=1
count=0

def check(value):
    global count
    count+=1
    assert value

def mv(M,w):
    return [sum((a*b for a,b in zip(row,w)),F()) for row in M]

def dot(a,b):return sum((x*y for x,y in zip(a,b)),F())

def exact_vertices(rows):
    constraints=[(F(1),F(0),F(0)),(F(0),F(1),F(0)),(F(-1),F(-1),F(1))]
    constraints += [(F(a-c),F(b-c),F(c)) for a,b,c in rows]
    vertices=set()
    for a,b in itertools.combinations(constraints,2):
        det=a[0]*b[1]-a[1]*b[0]
        if not det:continue
        x=(a[1]*b[2]-a[2]*b[1])/det
        y=(a[2]*b[0]-a[0]*b[2])/det
        if all(A*x+B*y+C>=0 for A,B,C in constraints):vertices.add((x,y))
    admitted=bool(vertices) and max(x for x,y in vertices)>0 and max(y for x,y in vertices)>0
    return admitted,vertices

# Independent degenerate half-plane cases: empty, singleton, equality edge,
# one zero-endpoint face, and a surviving positive endpoint pair.
cases=[[],[(1,-1,0),(-1,1,0),(0,1,-1),(0,-1,1)],
       [(1,0,-1),(-1,0,1)],[(-1,0,0)],[(0,-1,0)],
       [(-1,-1,-1)],[(0,0,0)]]
for rows in cases:
    expected,vertices=exact_vertices(rows)
    answer=s.tent.feasible(iter(rows))
    check(answer['admitted']==expected)
    if answer['admitted']:
        a,b,g=map(F,answer['weights'])
        check(a>0 and b>0 and g>=0 and a+b+g==1)
        for A,B_,C in rows:check(A*a+B_*b+C*g>=0)

# A nonsymmetric cyclic permutation passes the single scalar consistency test
# but invalidates the symmetry-derived cap. This is a guard countermodel.
M=[[0,1,0],[0,0,1],[1,0,0]];v=[1,2,3];t=[0,1,0]
b=mv(M,[1]*3);c=mv(M,v);h=[1,0,0]
check(sum(c)==dot(v,b))
u,total,moment=s.upper(v,b,c,t,h)
check(mv(M,t)[0]==1 and u[0]==0)

# Degenerate and exact rational upper-supplier cases.
check(s.upper([2,2],[0,0],[0,0],[1,2],[0,0])==([F(0),F(0)],0,0))
check(s.upper([2,2],[3,4],[6,8],[1,1],[5,7])==([F(5),F(7)],7,14))
check(s.upper([1,1,3],[F(1,2)]*3,[F(1)]*3,[0,1,0],[2,2,2])[0]
      ==[F(1,4),F(1,4),F(1,4)])

rng=random.Random(294174)
row_instances=0;gate_instances=0;sharpness_instances=0
for n in range(1,7):
    for trial in range(100):
        M=[[0]*n for _ in range(n)]
        for i in range(n):
            for j in range(i,n):M[i][j]=M[j][i]=rng.randrange(5)
        v=[rng.randrange(1,7) for _ in range(n)]
        b=mv(M,[1]*n);c=mv(M,v)
        t=[F(rng.randrange(5),rng.randrange(1,5)) for _ in range(n)]
        actual=mv(M,t)
        h=[yi+F(rng.randrange(3),rng.randrange(1,4)) for yi in actual]
        u,total,moment=s.upper(v,b,c,t,h)
        check(total==sum(actual) and moment==dot(v,actual))
        for i in range(n):
            check(0<=actual[i]<=u[i]<=h[i])
            check(u[i]<=total)
            # Construct an optimizer of mass/moment with the one target cap.
            if not total:
                check(not moment and not u[i]);continue
            mean=moment/total
            z=[F(0)]*n
            if mean==v[i]:z[i]=total
            elif mean<v[i]:
                m=min(v);j=v.index(m)
                z[i]=(moment-m*total)/(v[i]-m)
                z[j]+=total-z[i]
            else:
                q=max(v);j=v.index(q)
                z[i]=(q*total-moment)/(q-v[i])
                z[j]+=total-z[i]
            check(sum(z)==total and dot(v,z)==moment and min(z)>=0)
            check(z[i]>=u[i]>=actual[i])
            if z[i]!=actual[i]:
                theta=(u[i]-actual[i])/(z[i]-actual[i])
                witness=[theta*x+(1-theta)*y for x,y in zip(z,actual)]
            else:witness=actual
            check(witness[i]==u[i])
            check(sum(witness)==total and dot(v,witness)==moment and min(witness)>=0)
            check(witness[i]<=h[i])
            sharpness_instances+=1
        row_instances+=1
        if min(v)==max(v):continue
        # prepare() is the original integer supplier's strict nonconstant-v API.
        block=dict(weights=v,fourth_rows=list(map(int,b)),
                   weighted_row_numerators=list(map(str,map(int,c))),
                   residue_rows=[rng.randrange(5) for _ in range(n)])
        prepared=s.prepare(block)
        vv,bb,cc,tt,hh,uu,BB,CC=prepared
        actual_t=mv(M,tt)
        for yi,ui in zip(actual_t,uu):check(yi<=ui)
        for radius in range(6):
            rows=list(s.rows(block,radius,prepared))
            if any(2*radius*radius-hi<0 for hi in block['residue_rows']):
                check(rows[-1]==(-1,-1,-1))
            else:
                for i,(A,B_,C_) in enumerate(rows):
                    d=2*radius*radius-block['residue_rows'][i]
                    den=uu[i].denominator
                    check(F(A,den)==d*d*(v[i]-min(v))-2*(c[i]-min(v)*b[i]))
                    check(F(B_,den)==d*d*(max(v)-v[i])-2*(max(v)*b[i]-c[i]))
                    check(F(C_,den)==d*d*tt[i]-2*uu[i])
            expected,vertices=exact_vertices(rows)
            answer=s.tent.feasible(iter(rows))
            check(answer['admitted']==expected)
            if answer['admitted']:
                audit=s.audit(block,radius,answer,prepared)
                check(audit['rows']==n and F(audit['minimum_rational_slack'])>=0)
                a,beta,g=map(F,answer['weights'])
                w=[a*(x-min(v))+beta*(max(v)-x)+g*y for x,y in zip(v,tt)]
                real_action=mv(M,w)
                for i in range(n):
                    d=2*radius*radius-block['residue_rows'][i]
                    check(w[i]>0 and d>=0 and d*d*w[i]>=2*real_action[i])
            gate_instances+=1

result=dict(status='pass',assertions=count,row_instances=row_instances,
            gate_radius_instances=gate_instances,exact_vertex_method='all boundary-line pairs',
            single_cap_sharpness_witnesses=sharpness_instances,
            production_implementation_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
            clipping_implementation_sha256=hashlib.sha256(source.with_name('concave-tent.py').read_bytes()).hexdigest(),
            nonsymmetric_scalar_consistency_counterexample=True,
            repeated_values_constant_values_and_zero_rows_checked=True,
            singleton_and_weak_equality_checked=True,
            full_box_sharpness_claim=False,symmetric_realizability_claim=False,
            optimized_affine_gain_claim=False,native_gain_claim=False,
            Lean_verified=False,native_CM_blocks_replayed=0,
            implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(B/'implementation_review.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
