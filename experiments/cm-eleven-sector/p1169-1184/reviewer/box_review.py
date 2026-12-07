"""Independent exact box vertices and exhaustive ratio review of symmetry-box.py."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import importlib.util
import itertools
import json
import random
import time

B=Path(__file__).parent
source=B.parent/'symmetry-box.py'
spec=importlib.util.spec_from_file_location('boxcaps',source)
s=importlib.util.module_from_spec(spec);spec.loader.exec_module(s)
count=0

def check(x):
    global count
    count+=1
    assert x

def vertices(v,h,mass,moment):
    """Enumerate actual box vertices, independently of support-ratio formulas."""
    n=len(v);out=set()
    def accept(z):
        if (sum(z)==mass and sum(x*y for x,y in zip(v,z))==moment
                and all(0<=zi<=hi for zi,hi in zip(z,h))):out.add(tuple(z))
    for k in range(min(2,n)+1):
        for free in itertools.combinations(range(n),k):
            fixed=[j for j in range(n) if j not in free]
            for ends in itertools.product([0,1],repeat=len(fixed)):
                z=[F(0)]*n
                for j,side in zip(fixed,ends):z[j]=h[j]*side
                r=mass-sum(z)
                t=moment-sum(vi*zi for vi,zi in zip(v,z))
                if not free:
                    accept(z)
                elif k==1:
                    z[free[0]]=r
                    accept(z)
                else:
                    i,j=free
                    if v[i]==v[j]:continue
                    z[i]=(t-v[j]*r)/(v[i]-v[j]);z[j]=r-z[i]
                    accept(z)
    return out

def exhaustive_ratios(v,h,mass,moment):
    support=sorted(set(v));minus=[];plus=[]
    for lam in support:
        minus.append(moment-lam*mass+sum((lam-x)*cap for x,cap in zip(v,h) if x<lam))
        plus.append(lam*mass-moment+sum((x-lam)*cap for x,cap in zip(v,h) if x>lam))
    result=[]
    for vi,hi in zip(v,h):
        left=[a/(vi-lam) for lam,a in zip(support,minus) if lam<vi]
        right=[a/(lam-vi) for lam,a in zip(support,plus) if lam>vi]
        for ratios in [left,right]:
            differences=[a<=b for a,b in zip(ratios,ratios[1:])]
            # Ratio values fall, then rise; adjacent difference SIGNS have
            # at most one transition. Differences need not be monotone numbers.
            check(all(not a or b for a,b in zip(differences,differences[1:])))
        result.append(min([hi,mass,*left,*right]))
    return result,minus,plus

start=time.monotonic()
# Explicit zero, constant, duplicate, box-boundary and stronger-than-simple cases.
fixed=[
 ([F(2)],[F(0)],F(0),F(0)),
 ([F(2)],[F(3)],F(2),F(4)),
 ([F(2),F(2)],[F(3),F(4)],F(5),F(10)),
 ([F(1),F(2),F(3)],[F(1,10),F(1),F(1)],F(1),F(2)),
 ([F(1),F(1),F(3)],[F(0),F(2),F(1)],F(3),F(5)),
 ([F(1),F(4),F(9)],[F(3),F(0),F(7)],F(0),F(0)),
]
for v,h,mass,moment in fixed:
    out,info=s.upper_box(v,h,mass,moment)
    actual=vertices(v,h,mass,moment)
    check(bool(actual))
    check(out==[max(z[i] for z in actual) for i in range(len(v))])
    expected,minus,plus=exhaustive_ratios(v,h,mass,moment)
    check(out==expected)
check(s.upper_box(*fixed[3])[0][2]==F(1,10))

rng=random.Random(294202)
vertex_instances=0;vertices_checked=0;coordinate_maxima=0;ratio_stress_instances=0
for n in range(1,7):
    for trial in range(45):
        v=[F(rng.randrange(1,8),rng.randrange(1,4)) for _ in range(n)]
        h=[F(rng.randrange(6),rng.randrange(1,5)) for _ in range(n)]
        y=[hi*F(rng.randrange(6),5) for hi in h]
        mass=sum(y);moment=sum(vi*yi for vi,yi in zip(v,y))
        out,info=s.upper_box(v,h,mass,moment)
        vv=vertices(v,h,mass,moment)
        check(bool(vv))
        maxima=[max(z[i] for z in vv) for i in range(n)]
        check(out==maxima)
        expected,minus,plus=exhaustive_ratios(v,h,mass,moment)
        check(out==expected)
        check(min(minus+plus)>=0)
        for yi,ui,hi in zip(y,out,h):check(yi<=ui<=min(hi,mass))
        vertex_instances+=1;vertices_checked+=len(vv);coordinate_maxima+=n

# More support points and uneven/repeated/zero capacities stress the exact
# unimodal ratio searches independently of the expensive full vertex method.
for trial in range(120):
    n=rng.randrange(12,81)
    v=[F(rng.randrange(1,2*n+1)) for _ in range(n)]
    h=[F(rng.randrange(0,100),rng.randrange(1,10)) for _ in range(n)]
    y=[hi*F(rng.randrange(0,11),10) for hi in h]
    mass=sum(y);moment=sum(vi*yi for vi,yi in zip(v,y))
    out,info=s.upper_box(v,h,mass,moment)
    expected,minus,plus=exhaustive_ratios(v,h,mass,moment)
    check(out==expected)
    check(min(minus+plus)>=0)
    check(info['distinct_support']==len(set(v)))
    ratio_stress_instances+=1

# Rejection of inconsistent mass or moment data, checked against vertex
# enumeration so that neither the implementation nor its formula is oracle.
rejected=0;general_consistency_instances=0
for trial in range(100):
    n=rng.randrange(1,5)
    v=[F(rng.randrange(1,6)) for _ in range(n)]
    h=[F(rng.randrange(5),rng.randrange(1,4)) for _ in range(n)]
    mass=F(rng.randrange(-2,15),2)
    moment=F(rng.randrange(-2,50),2)
    vv=vertices(v,h,mass,moment)
    try:
        out,info=s.upper_box(v,h,mass,moment)
    except AssertionError:
        check(not vv);rejected+=1
    else:
        check(bool(vv))
        check(out==[max(z[i] for z in vv) for i in range(n)])
    general_consistency_instances+=1

report=dict(status='pass',assertions=count,small_exact_vertex_instances=vertex_instances,
            explicit_boundary_instances=len(fixed),box_vertices_examined=vertices_checked,
            coordinate_maxima_verified=coordinate_maxima,
            larger_exhaustive_ratio_instances=ratio_stress_instances,
            general_consistency_instances=general_consistency_instances,
            inconsistent_cases_rejected=rejected,
            exact_method='enumerate box vertices with at most two non-bound coordinates; exhaustive distinct-support ratios',
            production_implementation_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
            implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            seconds=time.monotonic()-start,
            duplicates_zero_caps_constant_values_and_equality_checked=True,
            exact_for_box_projection=True,symmetric_realizability=False,
            native_CM_blocks_replayed=0,native_radius_optimization=False,Lean_verified=False)
(B/'box_review.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
