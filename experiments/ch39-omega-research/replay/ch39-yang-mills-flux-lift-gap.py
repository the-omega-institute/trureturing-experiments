"""Exact first Yang--Mills cost above the index-three split flux frame on every mesh N>=2."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
import json


def quadratic(v):
    a,b,c,d,e,f=v
    contraction=(a+b+c,-a+d+e,-b-d+f,-c-e-f)
    return sum(x*x for x in v)+sum(x*x for x in contraction)


def certificate():
    source=run_path(str(Path(__file__).with_name("ch39-five-step-orientation-loop.py")))
    flux=source["split_frame"](source["SHORT"],source["LONG"])
    dot,pf=source["dot"],source["pfaffian"]
    inverse_metric=tuple(tuple(1+int(i==j) for i in range(4)) for j in range(4))
    dual=[source["pull_form"](f,inverse_metric) for f in flux]
    assert [dot(f,b) for f,b in zip(flux,dual)]==[3,15,18,3,3]
    vs=[]
    for v in product(range(-2,3),repeat=6):
        if sum(v)%2 or not any(v):
            continue
        cost=quadratic(v)
        assert cost==dot(v,source["pull_form"](v,inverse_metric))
        if cost<=7:
            vs.append(v)
    assert Counter(map(quadratic,vs))=={4:30,6:60}
    minima={}
    def include(slots,increments):
        a=sum(map(quadratic,increments))
        b=sum(dot(dual[i],g) for i,g in zip(slots,increments))
        minima[a]=min(minima.get(a,b),b)
    for g in vs:
        for slots in combinations(range(5),2):
            include(slots,[g,tuple(-x for x in g)])
        for h in vs:
            k=tuple(-x-y for x,y in zip(g,h))
            if not any(k) or quadratic(g)+quadratic(h)+quadratic(k)>14:
                continue
            for slots in combinations(range(5),3):
                include(slots,(g,h,k))
    assert minima=={8:-11,12:-13,14:-15}
    # When a>=16, 4a-10>2 sqrt(42a), and the squared inequality grows.
    assert (4*16-10)**2>4*42*16 and 2*4*(4*16-10)>4*42
    g=(-1,0,1,-1,0,-1)
    assert sum(g)%2==0 and pf(g)==0 and quadratic(g)==4
    assert dot(dual[1],g)-dot(dual[2],g)==-11
    examples={}
    for n in (2,3,4,8):
        m=n*n
        changed=list(flux)
        changed[1]=tuple(x+m*y for x,y in zip(flux[1],g))
        changed[2]=tuple(x-m*y for x,y in zip(flux[2],g))
        energy=sum(map(quadratic,changed))
        index=sum(map(pf,changed))
        assert (energy,index)==(42+8*m*m-22*m,3-3*m)
        examples[n]=dict(minimum_competing_energy=energy,competing_index=index)
    return dict(reference_energy=42,original_index=3,small_lift_minima=minima,
                first_competitor="42 + 8*N^4 - 22*N^2", witness_transfer=g, examples=examples)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
