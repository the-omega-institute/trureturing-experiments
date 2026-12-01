"""仅从有理端点零点计数定位第五批格胞，验证整格的规范和联合标签。"""

from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import cache
from hashlib import sha256
from importlib import import_module
from itertools import product
import json
import os
from pathlib import Path
import sys
from unittest.mock import patch

for key in ("VECLIB_MAXIMUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"

from flint import acb, arb, ctx


ROOT = Path(__file__).resolve().parent
FIRST, LAST = 76153, 77152
BASE_BITS = (4,5)
EXTRA_BITS = (8,48)
CUT = 491960000000000
PRIORITY = (76290, 76291)
TRUE, FALSE, BOTH, UNKNOWN = "+", "-", "both", "?"


def forbid(*args, **kwargs):
    raise RuntimeError("本题只以有理端点的计数取得目标信息")


def guard():
    original = acb.zeta_zero
    def reference(n):
        if n != 35:
            forbid()
        return original(n)
    acb.zeta_zero=staticmethod(reference)
    acb.zeta_zeros=staticmethod(forbid)
    def sources(event,args):
        if event=="open" and isinstance(args[0],(str,bytes)):
            path=Path(os.fsdecode(args[0])).resolve()
            if path.is_relative_to(ROOT) and path.suffix not in (".py",".pyc"):
                forbid()
    sys.addaudithook(sources)


def ball(q):
    return arb(q.numerator)/q.denominator


@cache
def at(q):
    k=ball(q).zeta_nzeros().unique_fmpz()
    assert k is not None
    return int(k)


def locate(n,bits,previous=None):
    d=2**bits
    if previous is None:
        # Gram点只给搜索起点，不作包含证书。最终两端均直接计算 N。
        g=arb.gram_point(n-2)
        lower=int((g*d).mid().floor().unique_fmpz())
        upper=lower+1
        while at(Fraction(lower,d))>=n:
            upper,lower=lower,lower-max(1,upper-lower)*2
        while at(Fraction(upper,d))<n:
            lower,upper=upper,upper+max(1,upper-lower)*2
    else:
        j,old_bits=previous
        lower,upper=j*2**(bits-old_bits),(j+1)*2**(bits-old_bits)
    while upper-lower>1:
        middle=(lower+upper)//2
        if at(Fraction(middle,d))<n:
            lower=middle
        else:
            upper=middle
    left,right=at(Fraction(lower,d)),at(Fraction(upper,d))
    assert left<n<=right and upper==lower+1
    return lower,left,right


def initialize():
    global theory, solver, model, reference, decade, path, speed, rates, domain, excluded, phase_model
    guard()
    theory=import_module("ch39-smooth-actual-gauge-homotopy")
    solver=import_module("ch39-decoded-catalog-gauge-first-hit-census")
    prior=import_module("ch39-prime-sum-third-thousand-verification")
    prior.initialize()
    decade,model,reference=solver.NATIVE
    ctx.prec=256
    edge=import_module("ch39-adjacent-gauge-window-transition-lower-edge")
    speed=edge.edge_speed(model)
    rates=tuple(model["theta"](k)-model["theta"](244) for k in (724,804))
    class PathFamily(theory.Homotopy):
        def __init__(self):
            self.model,self.reference=model,reference
            self.smooth,self.drift=arb(0),arb(1)
            self.speed=speed
            self.curvature=speed*max(r.upper() for r in rates)
            self.midpoint_levels={}
    path=PathFamily()
    domain,excluded=solver.geometry()
    phase_model=import_module("ch39-phase-density-audit512")


def outside(lo,hi):
    span=ball(lo).union(ball(hi))*256/(2*arb.pi())
    ranges=[]
    for rate in rates:
        x=span*rate
        l=int(x.lower().floor().unique_fmpz())
        r=int(x.upper().floor().unique_fmpz())
        ranges.append([k%256 for k in range(l,r+1)])
    return all(p not in domain or p in excluded for p in product(*ranges))


def full_exclusion(tables):
    try:
        no,root=phase_model.full_window(decade,tables,None,8)
        return no>0 and root==0
    except (phase_model.BudgetReached,AssertionError,ArithmeticError,ValueError):
        return False


@cache
def gauge_box(lo,hi):
    if outside(lo,hi):
        return FALSE
    left,right=ball(lo),ball(hi)
    mid=(left+right)/2
    center,_=path.levels(mid)
    # 先用逐秩Lipschitz谱带尝试全窗排除。
    broad=[]
    for q,ref in zip(theory.charged["charges"],reference):
        step=arb(0,(abs(q)*speed*(right-left)/2).upper())
        E=[v+step for v in path.point_levels(mid,q)]
        if not all(e>0 for e in E):
            break
        broad.append(ref + 12*[e.log()/2-arb(32).log() for e in E])
    if len(broad)==5 and full_exclusion(broad):
        return FALSE
    if lo==hi:
        code=lo*2**80
        assert code.denominator==1
        return TRUE if solver.precise_case((0,int(code)))[1] else FALSE
    try:
        tables,_=path.levels(left,right)
        if full_exclusion(tables):
            return FALSE
        p=theory.search_center(center,(arb("-.425"),arb("28.5")))
        for size in (".0025",".005",".01"):
            radius=arb(size)
            radii=(radius,20*radius)
            tube=theory.root_tube(tables,p,radii,central_tables=center)
            if tube is None:
                continue
            w,L=tube
            if w<arb("-.45") or w>arb("-.4") or L<arb("1e12").log() or L>arb("1e13").log():
                label=FALSE
            elif arb("-.45")<w<arb("-.4") and arb("1e12").log()<L<arb("1e13").log():
                label=TRUE
            else:
                return UNKNOWN
            box=tuple(c+theory.pad(r) for c,r in zip(p,radii))
            no,in_box=phase_model.full_window(decade,tables,box,48)
            assert no+in_box>0
            if label==TRUE:
                assert in_box>0
            return label
    except (AssertionError,ArithmeticError,ValueError,phase_model.BudgetReached):
        pass
    return UNKNOWN


def frac(q):
    return [q.numerator,q.denominator]


def gather(kind,proof,lo,hi):
    # 一致的子格覆盖母格；两种标签各留一个严格内部有理见证。
    if kind in (TRUE,FALSE):
        return {"status":kind,"witness":{kind:frac((lo+hi)/2)},"leaves":1}
    return {"status":UNKNOWN,"witness":proof,"leaves":0}


def classify_gauge(lo,hi,depth=0):
    direct=gauge_box(lo,hi)
    if direct in (TRUE,FALSE):
        return gather(direct,{},lo,hi)
    witnesses={}
    for j in (1,255,128):
        q=lo+(hi-lo)*j/256
        label=gauge_box(q,q)
        if label in (TRUE,FALSE):
            witnesses[label]=frac(q)
        if len(witnesses)==2:
            return {"status":BOTH,"witness":witnesses,"leaves":0}
    if depth>=5:
        return gather(UNKNOWN,witnesses,lo,hi)
    mid=(lo+hi)/2
    children=[classify_gauge(lo,mid,depth+1),classify_gauge(mid,hi,depth+1)]
    for c in children:
        witnesses.update(c["witness"])
    kinds={c["status"] for c in children}
    if len(witnesses)==2:
        status=BOTH
    elif len(kinds)==1 and kinds<={TRUE,FALSE}:
        status=kinds.pop()
    else:
        status=UNKNOWN
    return {"status":status,"witness":witnesses,"leaves":sum(c["leaves"] for c in children)}


@cache
def narrow_strength(lo,hi):
    mob=import_module("ch39-full-catalog-gauge-yukawa-replay")
    ctx.prec=256
    core=mob.model()
    c=(lo+hi)/2
    hcode=c*2**80
    assert hcode.denominator==1
    factor=ball(lo).union(ball(hi))/ball(c)
    scales=[v*factor for v in core[2]]
    enclosed=(*core[:2],scales,*core[3:])
    with patch.object(mob,"model",return_value=enclosed):
        row=mob.score((0,int(hcode),True))
    if row["classification"] not in ("pass","fail") or not row.get("independent_arb_scan"):
        return UNKNOWN
    a,b=row["J"]
    if a>CUT:
        return TRUE
    if b<CUT:
        return FALSE
    return UNKNOWN


@cache
def positive_strength(lo,hi):
    # 全格证据：中心核的Wilson谱隙控制移动中重叠Dirac奇异值的最大变化。
    import numpy as np
    native=import_module("ch39-full-catalog-gauge-yukawa-replay")
    cells,_,rates,trig,modes,indices,_,_=native.model()
    ctx.prec=256
    center_t=ball((lo+hi)/2)
    radius=(ball((hi-lo)/2)*max(r.upper() for r in rates)).upper()
    motion=(16*radius).upper()
    tau=2*arb.pi()
    center=[]
    for rate in rates:
        t=rate*center_t
        center.append(t-int((t/tau+arb(1)/2).floor().unique_fmpz())*tau)
    angles=[t+arb(0,radius) for t in center]
    fiber,src=cells["fiber"],cells["src"]
    info=fiber["grid"]["certify"](Fraction(1),Fraction(1),*angles,trig,list(zip(modes,map(tuple,indices))))
    if info is None:
        return False
    label,k,_,margin,_=info
    if label=="zero":
        return False
    with patch.dict(src["ground"]["regge"]["native"],dict(zip(("a","b"),center))):
        terms=src["noncommuting_terms"](arb(1))
    if k==(0,0,0,0):
        # 零动量的色投影为I，最低左余域非空即有 J>=m/2。
        lower=margin/2
    else:
        fields=list(fiber["grid"]["words"](arb(1),*center))
        try:
            lower=min(cells["local_strength"](mode,fields,margin,motion,terms,trig)[0].lower()
                      for mode in (k,native.opposite(k)))
        except (ArithmeticError,AssertionError,ValueError):
            return False
    if not lower>arb(".49196"):
        return False
    lows,ups,global_gap=native.fermion_scan(terms,indices)
    best=modes.index(k)
    candidate_gap=native.fermion_scan(terms,indices[[best]])[2]
    if candidate_gap<=motion:
        return False
    cap=arb(float(ups[best])).nonnegative_part().sqrt()+motion/(candidate_gap-motion)
    def competitors(ids,gap):
        if gap>motion:
            threshold=cap+motion/(gap-motion)
            safe_cut=np.nextafter(float((threshold**2).upper()),np.inf)
            ids=ids[lows[ids]<=safe_cut]
        if len(ids)==0:
            return True
        if len(ids)==1:
            g=native.fermion_scan(terms,indices[ids])[2]
            return g>motion and arb(float(lows[ids[0]])).nonnegative_part().sqrt()>cap+motion/(g-motion)
        for group in np.array_split(ids,min(len(ids),8)):
            if not competitors(group,native.fermion_scan(terms,indices[group])[2]):
                return False
        return True
    return competitors(np.delete(np.arange(len(lows)),best),global_gap)


def positive_cover(lo,hi):
    if hi-lo<=Fraction(1,256):
        try:
            if positive_strength(lo,hi):
                return True
        except (AssertionError,ArithmeticError,ValueError):
            pass
    if hi-lo<=Fraction(1,4096):
        return False
    mid=(lo+hi)/2
    return positive_cover(lo,mid) and positive_cover(mid,hi)


def joint(lo,hi,gauge):
    if gauge["status"]==FALSE:
        return FALSE,{}
    witnesses={}
    if FALSE in gauge["witness"]:
        witnesses[FALSE]=gauge["witness"][FALSE]
    if hi-lo<=Fraction(1,2**48) and gauge["status"]==TRUE:
        v=narrow_strength(lo,hi)
        return v,{}
    if TRUE in gauge["witness"] and FALSE in witnesses:
        p=Fraction(*gauge["witness"][TRUE])
        if narrow_strength(p,p)==TRUE:
            witnesses[TRUE]=frac(p)
            return BOTH,witnesses
    if gauge["status"]==TRUE:
        if positive_cover(lo,hi):
            return TRUE,{}
        for t in (1,255):
            p=lo+(hi-lo)*t/256
            val=narrow_strength(p,p)
            if val in (TRUE,FALSE):
                witnesses[val]=frac(p)
        if len(witnesses)==2:
            return BOTH,witnesses
    return UNKNOWN,witnesses


def work(item):
    n,j,bits,inherited=item
    lo,hi=Fraction(j,2**bits),Fraction(j+1,2**bits)
    g=gather(inherited,{},lo,hi) if inherited in (TRUE,FALSE) else classify_gauge(lo,hi)
    y,w=joint(lo,hi,g)
    return {"n":n,"bits":bits,"j":j,"g":g["status"],"y":y,"gw":g["witness"] if g["status"]==BOTH else {},
            "yw":w if y==BOTH else {},"g_leaves":g["leaves"]}


def compute(workers):
    ctx.prec=128
    located={}
    result={}
    with ProcessPoolExecutor(max_workers=workers,initializer=initialize) as pool:
        for bits in (*BASE_BITS,*EXTRA_BITS):
            jobs=[]
            for n in range(FIRST,LAST+1):
                if bits in EXTRA_BITS and result[n][-1]["g"] in (TRUE,FALSE) and result[n][-1]["y"] in (TRUE,FALSE):
                    continue
                prev=located.get(n)
                j,l,r=locate(n,bits,prev)
                located[n]=j,bits
                if prev and result[n][-1]["g"] in (TRUE,FALSE) and result[n][-1]["y"] in (TRUE,FALSE):
                    parent=result[n][-1]
                    result[n].append({"n":n,"bits":bits,"j":j,"g":parent["g"],"y":parent["y"],
                                      "gw":{},"yw":{},"g_leaves":0,"counts":[l,r],"parent":True})
                else:
                    jobs.append((n,j,bits,result[n][-1]["g"] if prev else None,l,r))
            jobs.sort(key=lambda q:(q[0] not in PRIORITY,q[0]))
            for item,ans in zip(jobs,pool.map(work,(j[:4] for j in jobs),chunksize=1),strict=True):
                n,_,_,_,l,r=item
                ans["counts"]=[l,r]
                result.setdefault(n,[]).append(ans)
            summary={k:dict(Counter(rows[-1][k] for rows in result.values())) for k in ("g","y")}
            print("LEVEL",bits,json.dumps(summary,sort_keys=True),flush=True)
    return result


def audit_records(text, show_rows):
    """逐个整数端点扫过两个基础网格；重建完整表。另复核所有二值格的见证。"""
    outputs={}
    for line in text.splitlines():
        if line.startswith("RESULT "):
            _,bits,raw=line.split(" ",2)
            outputs[int(bits)]=json.loads(raw)
    assert list(outputs)==[*BASE_BITS,*EXTRA_BITS]
    ctx.prec=128
    previous={}
    initialize()
    for bits,obj in outputs.items():
        eligible=[n for n in range(FIRST,LAST+1) if bits in BASE_BITS or
                  any(previous[n][k] not in (TRUE,FALSE) for k in ("g","y"))]
        known={r["n"]:r for r in obj["selected"]}
        assert set(known)<=set(eligible)
        all_cells={}
        if bits in BASE_BITS:
            lo=locate(FIRST,bits)[0]
            hi=locate(LAST,bits)[0]
            d=2**bits
            left=at(Fraction(lo,d))
            for j in range(lo,hi+1):
                right=at(Fraction(j+1,d))
                for n in range(max(left+1,FIRST),min(right,LAST)+1):
                    all_cells[n]=(j,left,right)
                left=right
            assert set(all_cells)==set(eligible)
        stream=sha256()
        counts={"g":Counter(),"y":Counter()}
        for n in eligible:
            if bits in BASE_BITS:
                j,left,right=all_cells[n]
            else:
                before=previous[n]
                j,left,right=locate(n,bits,(before["j"],before["bits"]))
            assert left<n<=right
            row=known.get(n,{"n":n,"bits":bits,"j":j,"counts":[left,right],"g":FALSE,"y":FALSE})
            assert (row["j"],*row["counts"])==(j,left,right)
            for key in ("g","y"):
                counts[key][row[key]]+=1
                if row[key]==BOTH:
                    for sign,v in row[key+"w"].items():
                        q=Fraction(*v)
                        assert Fraction(j,2**bits)<q<Fraction(j+1,2**bits)
                        g=gauge_box(q,q)
                        value=g if key=="g" or g==FALSE else narrow_strength(q,q)
                        assert value==sign
                    assert set(row[key+"w"])=={TRUE,FALSE}
            line=f"{n}\t{j}\t{left}\t{right}\t{row['g']}\t{row['y']}\n"
            stream.update(line.encode())
            if show_rows:
                print(bits,line,sep="\t",end="")
            previous[n]=row
        assert stream.hexdigest()==obj["ticks_and_labels_sha256"]
        assert {key:dict(counts[key]) for key in counts}==obj["direct"] and len(eligible)==obj["rows"]
    extra=[json.loads(line.split(" ",1)[1]) for line in text.splitlines() if line.startswith("TRANSITION ")]
    assert [r["bits"] for r in extra]==[6,7]
    for row in extra:
        bits=row["bits"]
        j,left,right=locate(76789,bits)
        actual=work((76789,j,bits,None))
        actual["counts"]=[left,right]
        assert actual==row
    print("全部登记行、独立端点扫描、内部双值见证及1/64、1/128两级补验通过")


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--transition",action="store_true",help="补验第76789枚的1/64和1/128占用子格")
    p.add_argument("--audit",action="store_true",help="复验完整的格胞与标签清单及二值见证")
    p.add_argument("--rows",action="store_true",help="在审计中导出各级编号、格胞、计数和标签")
    args=p.parse_args()
    assert __debug__ and args.workers>0 and (not args.rows or args.audit)
    if args.transition:
        assert not args.audit and not args.rows
        initialize()
        for bits in (6,7):
            n=76789
            j,left,right=locate(n,bits)
            row=work((n,j,bits,None))
            row["counts"]=[left,right]
            print("TRANSITION",json.dumps(row,separators=(",",":")),flush=True)
        return
    if args.audit:
        body=Path(__file__).with_suffix(".md").read_text()
        assert sha256(Path(__file__).read_bytes()).hexdigest() in body
        audit_records(body,args.rows)
        return
    guard()
    res=compute(args.workers)
    for bits in (*BASE_BITS,*EXTRA_BITS):
        rows=[r for group in res.values() for r in group if r["bits"]==bits]
        rows.sort(key=lambda r:r["n"])
        text="".join(f"{r['n']}\t{r['j']}\t{r['counts'][0]}\t{r['counts'][1]}\t{r['g']}\t{r['y']}\n" for r in rows)
        difficult=[r for r in rows if r["g"]!=FALSE or r["y"]!=FALSE or r["n"] in PRIORITY]
        summary={"rows":len(rows),"ticks_and_labels_sha256":sha256(text.encode()).hexdigest(),
                 "direct":{k:dict(Counter(r[k] for r in rows)) for k in ("g","y")},"selected":difficult}
        print("RESULT",bits,json.dumps(summary,separators=(",",":")))


if __name__=="__main__":
    main()
