"""Transport a common oriented plane along actual Chair44 cell contacts."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys

ID = ((0,1,2),(1,1,1))
ORIGIN=(0,0,0)
E1=(1,0,0)
E2=(0,1,0)
E3=(0,0,1)

def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def scaled(a,k): return tuple(k*x for x in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def det(a,b,c): return dot(cross(a,b),c)
def act(g,v):
    perm,sign=g
    return tuple(sign[i]*v[perm[i]] for i in range(3))
def compose(g,h):
    perm,sign=g
    p,s=h
    return tuple(p[i] for i in perm),tuple(sign[k]*s[perm[k]] for k in range(3))
def inverse(g):
    perm,sign=g
    p=tuple(perm.index(i) for i in range(3))
    return p,tuple(sign[i] for i in p)
def pose(record):
    (perm,sign),t=record
    return ((tuple(perm),tuple(sign)),tuple(t))
def relative(previous,current):
    g,o=previous
    h,t=current
    inv=inverse(g)
    return compose(inv,h),act(inv,sub(t,o))

def contains(pose,center2,scale):
    frame,origin=pose
    local=act(inverse(frame),sub(center2,scaled(origin,2)))
    return all(0<x<4*scale for x in local) and any(x<2*scale for x in local)

def owner(address,depth,children):
    center2=tuple(2*x+1 for x in address)
    state=(ID,ORIGIN)
    assert contains(state,center2,2**depth)
    for level in range(depth-1,-1,-1):
        frame,origin=state
        scale=2**level
        candidates=[(compose(frame,h),add(origin,scaled(act(frame,t),scale))) for h,t in children]
        state,=(p for p in candidates if contains(p,center2,scale))
    return state

def main(path,last=4097):
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()=="44e9b3f6048497de02d1be72d0c80ddc94aaaf235382138c7468ffdbc5de5ff2"
    data=json.loads(raw)
    children=[pose(item) for item in data["children"]]
    legal={pose(item) for item in data["legal_contacts"]}
    realized={pose(item) for item in data["contact_states"]}
    assert len(realized)==30 and realized<=legal
    assert children[0]==(ID,ORIGIN) and len(legal)==44
    assert all(det(act(h,E1),act(h,E2),act(h,E3))==1 for h,_ in legal)
    depth=max(1,last.bit_length()-1)
    if last>=2**(depth+1):depth+=1
    frames=set()
    edges=Counter()
    raw_dets=Counter()
    owners=[]
    prior=None
    normal_hist=Counter()
    nonpreserving=0
    for n in range(last+1):
        v=(1,1,n)
        current=owner(v,depth,children)
        owners.append(current)
        g,o=current
        inv=inverse(g)
        axes=(act(inv,E1),act(inv,E2))
        normal=cross(*axes)
        normal_hist[normal]+=1
        global_origin=act(inv,scaled(o,-1))
        local=act(inv,sub(v,o))
        assert det(*axes,sub(local,global_origin))==n
        raw_dets[det(E1,E2,local)]+=1
        frames.add(g)
        if prior is not None:
            h,t=relative(prior,current)
            if current!=prior:
                assert (h,t) in realized
                edges[h,t]+=1
                if normal!=old_normal:nonpreserving+=1
            assert tuple(act(inverse(h),x) for x in old_axes)==axes
            assert act(inverse(h),sub(old_origin,t))==global_origin
            transported_previous=act(inverse(h),sub(old_local,t))
            u=sub(transported_previous,global_origin)
            w=sub(local,global_origin)
            assert det(*axes,u)==n-1
            assert dot(cross(u,w),cross(u,w))==2
            assert dot(u,u)==2+(n-1)**2 and dot(w,w)==2+n*n
        prior=current
        old_normal,old_axes,old_origin,old_local=normal,axes,global_origin,local
    print("sites",last+1,"transitions",last,"native tile crossings",sum(edges.values()))
    print("distinct absolute frames",len(frames),"distinct legal relative poses",len(edges))
    print("transported normal changes in successive local charts",nonpreserving,"normal population",normal_hist)
    print("bare local z range",min(raw_dets),max(raw_dets))
    assert len(edges)==5 and sum(edges.values())==3073 and nonpreserving==2048
    assert len(frames)==2 and set(raw_dets)=={0,1,2}
    def local_record(n):
        frame,origin=owners[n]
        local_center=act(inverse(frame),sub((3,3,2*n+1),scaled(origin,2)))
        site=tuple(i//2 for i in local_center)
        return frame,site,relative(owners[n],owners[n-1]),relative(owners[n],owners[n+1])
    assert local_record(2)==local_record(10)
    print("shared cell, incoming and outgoing relative pose at shells 2 and 10",local_record(2))
    return edges

if __name__=="__main__":
    main(Path(sys.argv[1]))
