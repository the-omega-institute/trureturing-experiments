"""Read the finite adaptive decision tree with outward interval enclosures."""
from pathlib import Path
from runpy import run_path
from itertools import product, permutations
from fractions import Fraction
import json
import sys

from flint import arb, ctx

ctx.prec=160
root=Path(__file__).resolve().parent
source=run_path(str(root/"native-seam-hopf-flagged-recovery.py"),run_name="__main__")
native=source["native"]
pooled=source["pooled"]
evaluate=source["evaluate"]
lo,hi=Fraction(".376"),Fraction(".377")
def cubic(x):
    return 2*x**3+x*x+2*x-1
assert cubic(lo)<0<cubic(hi)
for _ in range(120):
    mid=(lo+hi)/2
    if cubic(mid)<0:
        lo=mid
    else:
        hi=mid
u=arb(str(lo)).union(arb(str(hi)))
chi=1-2*arb(-2).exp()
radius=arb.pi()/8-u.atan()
width=arb(sys.argv[1] if len(sys.argv)>1 else ".0003")
assert 0<=width<radius
error=arb("1.95")*radius
# The bound is uniform in epsilon, since error >= 1.95 epsilon.
m=2*radius
A=(arb.pi()/4-m).cos()
B=(arb.pi()/4-m).sin()
axes=[tuple(arb(int(j==k)) for k in range(3)) for j in range(3)]
points=[]
for j in range(3):
    for s in (-1,1):
        points.append(tuple(s*x for x in axes[j]))
for i,j in permutations(range(3),2):
    for s,t in product((-1,1),repeat=2):
        points.append(tuple(s*A*x+t*B*y for x,y in zip(axes[i],axes[j])))
keys=list(pooled)
# Match each exact symbolic direction with its certified real vector.
real={key:tuple(evaluate(c,u) for c in key) for key in keys}
order=[]
for point in points:
    matches=[key for key in keys if all(abs(a-b)<arb("1e-12") for a,b in zip(real[key],point))]
    assert len(matches)==1
    order.append(matches[0])
assert len(set(order))==30
index={key:i for i,key in enumerate(order)}
# Use exact evaluated endpoint vectors after identifying their signed
# coordinate order. All rays in each endpoint fibre share that vector.
points=[real[key] for key in order]
mul,conj,dot=(native[n] for n in ("multiply","conjugate","dot"))
gate_cache={}
gate_margin=arb(1)
def gate_images(states,gate):
    global gate_margin
    cache_key=(states,gate)
    if cache_key in gate_cache:
        return gate_cache[cache_key]
    images=[]
    for state in states:
        for ray,guards in pooled[order[state]].items():
            assert gate in guards
            left,right=native["LETTERS"][gate]
            moved=mul(mul(left,ray),conj(right))
            # A unit bilateral gate preserves the derivative norm of
            # each seed orbit word. The overlap of original and moved
            # spinors is 2-Lipschitz in the seed angle.
            a=evaluate(dot(ray,ray),u)
            b=evaluate(dot(moved,moved),u)
            ov=evaluate(dot(ray,moved),u)/(a*b).sqrt()
            assert ov>2*width and ov<1-2*width
            gate_margin=min(gate_margin,(ov-2*width).lower(),(1-2*width-ov).lower())
            images.append(index[source["output"](ray,gate)])
    assert len(set(images))==len(images)
    result=tuple(sorted(images))
    gate_cache[cache_key]=result
    return result

def references(values):
    assert len(values)==3 and all(isinstance(x,int) for x in values) and any(values)
    norm=arb(sum(x*x for x in values)).sqrt()
    return tuple(arb(x)/norm for x in values)

def candidate_sets(states,reference):
    intervals={}
    invalid=set()
    for i in states:
        signed=sum(a*b for a,b in zip(reference,points[i]))
        # The fixed orbit word changes its Hopf direction by at most
        # 2*width. The same bound holds after one common gate.
        low=(signed-2*width).max(arb(-1)).lower()
        high=(signed+2*width).min(arb(1)).upper()
        if not low>-chi:
            invalid.add(i)
            continue
        lo=(-((1+high)/2).log()/2-error).lower()
        hi=(-((1+low)/2).log()/2+error).upper()
        intervals[i]=(lo,hi)
    if not intervals:
        return [tuple(sorted(invalid))]
    result=set()
    # Every collection of closed intervals sharing a point contains a
    # maximum left endpoint of one of its members. Include all plausible
    # memberships at those endpoints, plus all possibly invalid states.
    for lo,_ in intervals.values():
        common=invalid|{i for i,(a,b) in intervals.items() if not (lo<a or lo>b)}
        result.add(tuple(sorted(common)))
    return result

tree=json.loads((root/"native-seam-hopf-log-endpoint-four-tree.json").read_text())
count={"read":0,"gate":0,"leaf":0,"branches":0}
def verify(states,node,reads=0,gated=False):
    assert states and len(set(states))==len(states)
    if "identified" in node:
        assert gated and states==(node["identified"],) and reads<=4
        count["leaf"]+=1
        return
    if "gate" in node:
        assert not gated and reads<=3
        count["gate"]+=1
        verify(gate_images(states,node["gate"]),node["next"],reads,True)
        return
    assert reads<4 and "ref" in node
    count["read"]+=1
    reference=references(node["ref"])
    needed=candidate_sets(states,reference)
    branches=[(tuple(branch["states"]),branch["next"]) for branch in node["branches"]]
    for possible in needed:
        assert any(set(possible).issubset(allowed) for allowed,_ in branches), (reads,gated,states,node["ref"],possible)
    for allowed,next_node in branches:
        assert set(allowed).issubset(states)
        count["branches"]+=1
        verify(allowed,next_node,reads+1,gated)
verify(tuple(range(30)),tree)
print("Certified buffer interval [r*-w,r*], w =",width)
print("Uniform absolute error =",error,"(>=1.95 epsilon)")
print("Decision-tree counts",count)
print("Minimum strict gate overlap clearance",gate_margin)
