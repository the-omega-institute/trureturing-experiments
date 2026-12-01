"""封存高度码间的两条直线，认证整段物质谱、规范窗与汤川阈值横截。"""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
FILES = {"ch39-prospective-joint-second-thousand-forecast.md": "b2287dc5fce46e8d52bdf1cc4b01901674ac477098e7fb3753732535a05e4b19",
         "ch39-prospective-joint-second-thousand-verification.md": "c604b036bb31e1bd6a076644502cc5b70afd1cf84e5a45dfc6480eb8c525fcc8"}
NUMBERS = (73587,74074)
CUT = ".49196"


@cache
def setup(n):
    base = import_module("ch39-catalog-smooth-gauge-comparison-count")
    for key,digest in FILES.items():
        assert sha256((ROOT/key).read_bytes()).hexdigest() == digest
    forecast,reveal = [base.manifest(k) for k in FILES]
    rows = (forecast["forecast"]["columns"]["secant"]["candidate_strengths"],reveal["result"]["matter"])
    codes = [int(next(r["code"] for r in group if r["n"]==n)) for group in rows]
    material = import_module("ch39-full-catalog-gauge-yukawa-replay")
    cells, strength, rates, *_ = material.model()
    joint = run_path(str(ROOT/"ch39-joint-gauge-yukawa-rh-density.py"))
    ctx.prec = 256
    ends = [arb(2*c,1)/2**81 for c in codes]
    offset = [((ends[0]*rate/(2*arb.pi())+arb(1)/2).floor().unique_fmpz())*2*arb.pi() for rate in rates]
    return codes, ends, rates, offset, cells, strength, joint


def phase(n, u):
    _,ends,rates,offset,*_ = setup(n)
    height = ends[0]+u*(ends[1]-ends[0])
    return [rate*height-o for rate,o in zip(rates,offset)]


def angular_box(n,lo,hi):
    a,b=phase(n,lo),phase(n,hi)
    angles=[x.union(y) for x,y in zip(a,b)]
    center=[x.mid() for x in angles]
    radius=max(abs(x-y).upper() for x,y in zip(angles,center))
    assert all((y+arb(0,radius)).contains(x) for x,y in zip(angles,center))
    return center,radius


def enclosure(x, digits=15):
    scale=10**digits
    return [int((x.lower()*scale).floor().unique_fmpz()),int((x.upper()*scale).ceil().unique_fmpz())]


def derivative(n):
    _,ends,rates,_,_,_,_=setup(n)
    a,b=phase(n,arb(0).union(1))
    ax,bx=[rate*(ends[1]-ends[0]) for rate in rates]
    k=1-arb(8741547)/12563572
    sa,ca=a.sin_cos()
    sb,cb=b.sin_cos()
    return -sa*ax-sb*bx-2*k*sa*sb*(ca*sb*ax+sa*cb*bx)


def crossing(n):
    _,_,_,_,_,strength,_=setup(n)
    cutoff=arb(CUT)
    orientation=1 if n==73587 else -1
    slope=derivative(n)
    assert orientation*slope>0
    lo,hi=arb(0),arb(1)
    def f(u):
        return orientation*(strength(phase(n,u))-cutoff)
    assert f(lo)<0<f(hi)
    for _ in range(52):
        mid=(lo+hi)/2
        value=f(mid)
        assert not value.contains(0)
        if value<0:
            lo=mid
        else:
            hi=mid
    assert f(lo)<0<f(hi)
    return {"codes":list(map(str,setup(n)[0])), "orientation":orientation, "u":enclosure(lo.union(hi)),
            "derivative":enclosure(slope), "endpoint_J":[enclosure(strength(phase(n,u))) for u in (arb(0),arb(1))]}


@cache
def gauge_reference():
    square=setup(NUMBERS[0])[-1]["square"]
    model, reference=square["geometry"](acb.zeta_zero(35).imag)
    return square,model,reference


def gauge_box(n,lo,hi):
    center,radius=angular_box(n,lo,hi)
    square,model,ref=gauge_reference()
    ph={k:acb(0,v).exp() for k,v in zip(square["keys"],center)}
    tables=square["tables_for"](model,ref,ph,radius)
    w,ell=square["root_region"](tables)
    _,inside=square["decade"]["classify"](tables,(w,ell))
    assert inside>0 and arb("-.45")<w<arb("-.4")
    scale=1000*ell.exp()/10**15
    assert 1<scale<10
    return [enclosure(w,9),enclosure(scale,9)]


def momentum_box(n,lo,hi):
    center,radius=angular_box(n,lo,hi)
    hgap,positive=setup(n)[-1]["matter_box"](center,radius)
    assert hgap>0 and positive>0
    return [enclosure(hgap,9),enclosure(positive,9)]


def rank_box(n,lo,hi):
    center,radius=angular_box(n,lo,hi)
    cells=setup(n)[4]
    src=cells["src"]
    with patch.dict(src["ground"]["regge"]["native"],dict(zip(("a","b"),center))):
        terms=src["noncommuting_terms"](arb(1))
    k=(0,0,0,0)
    kernel=cells["kernel_at"](k,terms)
    _,_,gap=cells["residual_blocks"](kernel,src)
    motion=16*radius
    assert gap>motion
    block=src["at_fiber"](k,terms)[0]
    values=sorted((z.real for z in block.eig(multiple=True)),key=lambda x:x.mid())
    # 每个左奇异值是 overlap 的同一左手域限制的奇异值；
    # 符号矩阵算子范数变化传递至奇异值，不预设本征向量连续。
    assert values[0]>0 and values[1]>values[0]
    delta=motion/(gap-motion)
    separation=values[1].sqrt()-values[0].sqrt()-2*delta
    assert separation>0
    return [enclosure(separation,12)]


def cover(task):
    n,kind,j,parts=task
    check={"gauge":gauge_box,"momentum":momentum_box,"rank":rank_box}[kind]
    accepted=[]
    def visit(a,b,depth):
        lo,hi=arb(a)/2**depth,arb(b)/2**depth
        try:
            certificate=check(n,lo,hi)
        except (AssertionError,ArithmeticError,ValueError):
            if depth>=16:
                raise
            visit(2*a,a+b,depth+1)
            visit(a+b,2*b,depth+1)
        else:
            accepted.append((a,b,depth,certificate))
    assert parts & (parts-1)==0
    visit(j,j+1,parts.bit_length()-1)
    return n,kind,accepted


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--scope",choices=("all","crossing","gauge","momentum","rank"),default="all")
    a=p.parse_args()
    assert __debug__ and a.workers>0
    for n in NUMBERS:
        print("CROSS",n,json.dumps(crossing(n)),flush=True)
    kinds={"gauge":8,"momentum":8,"rank":16}
    tasks=[(n,k,j,parts) for n in NUMBERS for k,parts in kinds.items()
           if a.scope in ("all",k) for j in range(parts)]
    groups={}
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for n,k,boxes in pool.map(cover,tasks):
            groups.setdefault((n,k),[]).extend(boxes)
    for (n,k),boxes in groups.items():
        top=max(depth for _,_,depth,_ in boxes)
        offset=0
        for a,b,depth,_ in boxes:
            assert a*2**(top-depth)==offset
            offset=b*2**(top-depth)
        assert offset==2**top
        bounds=[[min(v[i][0] for *_,v in boxes),max(v[i][1] for *_,v in boxes)]
                for i in range(len(boxes[0][-1]))]
        print("COVER",n,k,len(boxes),top,json.dumps(bounds),flush=True)


if __name__=="__main__":
    main()

