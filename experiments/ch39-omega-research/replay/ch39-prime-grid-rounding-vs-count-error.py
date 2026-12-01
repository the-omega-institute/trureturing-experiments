"""在固定旧块、同一个 1/16 高度格上检验最近格舍入和计数反演。"""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from importlib import import_module
from itertools import product
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FIRST, LAST = 39425, 72152
N = LAST-FIRST+1
SCALE, STEP, DISPLAY = 2**80, 2**76, 10**18
REPORT = "ch39-prime-grid-rounding-vs-count-error.md"
GRID = "ch39-rational-prime-grid-height-block.md"
SOURCE = "ch39-prime-two-zero-heights.u96be"
SLICE_HASH = "50542c501090c96fc537aba9941355a85be648b0a24bb787d383d29205942e03"
GRID_HASH = "af62ef130a210ecfdef2fb753e341a4244dda6e5154cfbfa761bacc10a329484"


def outward(lo,hi,den):
    assert 0 <= lo <= hi
    return [lo*DISPLAY//den, -((-hi*DISPLAY)//den)]


def inputs():
    with (ROOT/SOURCE).open("rb") as source:
        source.seek((FIRST-1)*12)
        data=source.read(12*N)
    assert len(data)==12*N and sha256(data).hexdigest()==SLICE_HASH
    true=[int.from_bytes(data[i:i+12],"big") for i in range(0,len(data),12)]
    assert all(x<y for x,y in zip(true,true[1:]))
    rounded=[(q+STEP//2)//STEP for q in true]
    assert all(x<=y for x,y in zip(rounded,rounded[1:]))
    margins=[STEP-2*abs(a*STEP-q)-1 for a,q in zip(rounded,true)]
    assert min(margins)>0
    assert sha256((ROOT/GRID).read_bytes()).hexdigest()==GRID_HASH
    base=import_module("ch39-catalog-smooth-gauge-comparison-count")
    old=import_module("ch39-rational-prime-grid-height-block")
    info=base.manifest(GRID)
    hist=old.unpack(info["grid"])
    heights=old.rows_from_histogram(32768,info["grid"]["min_count"],hist,FIRST,LAST)
    predicted=[int(16*h) for h in heights]
    assert all(h*16==p for h,p in zip(heights,predicted))
    assert all(16384*16 <= x <= 98304*16 for x in rounded+predicted)
    digest=sha256(b"".join((c*STEP).to_bytes(16,"big",signed=True) for c in predicted)).hexdigest()
    assert digest==info["result"]["height_sha256"]
    true_info=base.manifest("ch39-decoded-catalog-gauge-first-hit-counts.md")
    actual={n for n in true_info["hit_indices"] if FIRST<=n<=LAST}
    old_block=import_module("ch39-prime-sum-published-height-block")
    official=base.manifest("ch39-prime-sum-published-height-block.md")["result"]["labels"]["actual_bitmap_sha256"]
    assert old_block.bitmap(actual)==official
    hits=set(info["result"]["grid_hits"])
    assert old_block.bitmap(hits)==info["result"]["grid_bitmap_sha256"]
    return true,rounded,predicted,margins,actual,hits


def statistics(true,rounded,predicted,margins):
    stats={}
    for name,col in (("nearest",rounded),("prediction",predicted)):
        ds=[2*abs(k*STEP-q) for k,q in zip(col,true)]
        low=[max(0,d-1) for d in ds]
        high=[d+1 for d in ds]
        stats[name]={"mae":outward(sum(low),sum(high),N*2*SCALE),
                     "mse":outward(sum(k*k for k in low),sum(k*k for k in high),N*(2*SCALE)**2)}
    signed=Counter(p-a for p,a in zip(predicted,rounded))
    steps=[p-a for p,a in zip(predicted,rounded)]
    center=sum((p*STEP-q)**2-(a*STEP-q)**2 for p,a,q in zip(predicted,rounded,true))
    uncertainty=STEP*sum(abs(s) for s in steps)
    assert center>=uncertainty
    stats["excess_mse"]=outward(center-uncertainty,center+uncertainty,N*SCALE**2)
    stats["signed_steps"]={str(k):v for k,v in sorted(signed.items())}
    idx=margins.index(min(margins))
    stats["minimum_halfgrid_margin"]=[FIRST+idx,str(margins[idx]),str(2*SCALE)]
    stats["nearest_tick_sha256"]=sha256(b"".join(k.to_bytes(8,"big") for k in rounded)).hexdigest()
    stats["unique_nearest_heights"]=len(set(rounded))
    return stats


def closest_hits(rounded,predicted,hits,workers):
    known={}
    for n,k in enumerate(predicted,FIRST):
        yes=n in hits
        assert k not in known or known[k]==yes
        known[k]=yes
    new=sorted(set(rounded)-known.keys())
    codes=[x*STEP for x in new]
    solver=import_module("ch39-decoded-catalog-gauge-first-hit-census")
    base=import_module("ch39-catalog-smooth-gauge-comparison-count")
    angles=base.allowed(codes,solver)
    yes=solver.complete(angles,codes,set(angles),workers)
    known.update({v:i in yes for i,v in enumerate(new,1)})
    print("最近格点高度数、复用数、新判数",len(set(rounded)),len(set(rounded))-len(new),len(new),flush=True)
    return {n for n,k in enumerate(rounded,FIRST) if known[k]}


def transitions(actual,nearest,pred):
    sets=(actual,nearest,pred)
    table={}
    for bits in product((False,True),repeat=3):
        indices={n for n in range(FIRST,LAST+1) if tuple(n in s for s in sets)==bits}
        table["".join("1" if v else "0" for v in bits)]=[len(indices),min(indices,default=None)]
    assert sum(v[0] for v in table.values())==N
    return table


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--audit",action="store_true")
    args=p.parse_args()
    assert args.workers>0 and __debug__
    true,rounded,predicted,margins,actual,hits=inputs()
    stats=statistics(true,rounded,predicted,margins)
    if args.audit:
        base=import_module("ch39-catalog-smooth-gauge-comparison-count")
        info=base.manifest(REPORT)
        for name,digest in info["files_sha256"].items():
            assert sha256((ROOT/name).read_bytes()).hexdigest()==digest
        recorded=info["result"]
        assert stats==recorded["height"]
        nearest=set(recorded["nearest_hits"])
        assert transitions(actual,nearest,hits)==recorded["transitions"]
        old_block=import_module("ch39-prime-sum-published-height-block")
        assert old_block.bitmap(nearest)==recorded["nearest_bitmap_sha256"]
        print("高度误差、步数直方图、八格表和位图复核通过")
        return
    print("HEIGHTS",json.dumps(stats,separators=(",",":")),flush=True)
    nearest=closest_hits(rounded,predicted,hits,args.workers)
    old_block=import_module("ch39-prime-sum-published-height-block")
    print("RESULT",json.dumps({"height":stats,"nearest_hits":sorted(nearest),"nearest_bitmap_sha256":old_block.bitmap(nearest),
                             "transitions":transitions(actual,nearest,hits)},separators=(",",":")),flush=True)


if __name__=="__main__":
    main()

