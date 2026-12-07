"""Construct primal extremizers independently of the supplier's dual search."""
from fractions import Fraction as F
from pathlib import Path
import hashlib,importlib.util,json,random
B=Path(__file__).parent
spec=importlib.util.spec_from_file_location('box',B/'symmetry-box.py');s=importlib.util.module_from_spec(spec);spec.loader.exec_module(s)
rng=random.Random(29402);assertions=0;witnesses=0;cases=0

def check(x):
    global assertions
    assertions+=1
    assert x,assertions

def fill(v,h,mass,excluded,reverse):
    out=[F(0)]*len(v);left=mass
    for j in sorted((j for j in range(len(v)) if j!=excluded),key=lambda j:v[j],reverse=reverse):
        out[j]=min(left,h[j]);left-=out[j]
    check(left==0)
    return out

for n in range(1,18):
    for trial in range(35):
        v=[F(rng.randint(1,30)) for _ in range(n)]
        h=[F(rng.randint(0,12),rng.randint(1,6)) for _ in range(n)]
        y=[x*F(rng.randint(0,10),10) for x in h]
        mass=sum(y);moment=sum(x*z for x,z in zip(v,y))
        upper,info=s.upper_box(v,h,mass,moment);cases+=1
        for i,x in enumerate(upper):
            check(0<=y[i]<=x<=h[i]);check(x<=mass)
            lo=fill(v,h,mass-x,i,False);hi=fill(v,h,mass-x,i,True)
            a=sum(t*z for t,z in zip(v,lo));b=sum(t*z for t,z in zip(v,hi));target=moment-v[i]*x
            check(a<=target<=b)
            lam=F(0) if a==b else (target-a)/(b-a)
            check(0<=lam<=1)
            z=[(1-lam)*aa+lam*bb for aa,bb in zip(lo,hi)];z[i]=x
            check(sum(z)==mass);check(sum(t*zz for t,zz in zip(v,z))==moment)
            for zi,hi in zip(z,h):check(0<=zi<=hi)
            witnesses+=1
for v,h,mass,moment in [([1,2],[1,1],3,4),([1,2],[1,1],1,3),([1,1],[1,1],1,2),([1,2],[0,0],0,1)]:
    try:s.upper_box(v,h,mass,moment)
    except AssertionError:check(True)
    else:check(False)
report=dict(status='pass',assertions=assertions,feasible_boxes=cases,constructed_coordinate_maximizers=witnesses,
 implementation_sha256=hashlib.sha256((B/'symmetry-box.py').read_bytes()).hexdigest(),
 method='Independent greedy primal extremizers and exact convex interpolation, not the dual ratio algorithm',Lean_verified=False)
(B/'box-diagnostics.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
