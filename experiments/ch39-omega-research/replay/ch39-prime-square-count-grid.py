"""仅在原三素数整数计数格上加入原截点内的 p=2,k=2 项。"""

from argparse import ArgumentParser
from base64 import b64encode
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
from unittest.mock import patch
from zlib import compress

from flint import acb, arb, ctx, fmpz

ROOT=Path(__file__).resolve().parent
grid=import_module("ch39-rational-prime-grid-height-block")
nearest=import_module("ch39-prime-grid-rounding-vs-count-error")
reader=import_module("ch39-catalog-smooth-gauge-comparison-count")
FIRST,LAST=nearest.FIRST,nearest.LAST
REPORT="ch39-prime-square-count-grid.md"
NEAREST_REPORT="ch39-prime-grid-rounding-vs-count-error.md"
NEAREST_SHA="504247125bb171182eb7ae71b75818c13b8d5ca9ee1b425ba4f1c698d692be10"


def square_rows(job):
    T,start,stop,bits,verify=job
    assert T==32768
    _,a,delta=grid.mesh(T)
    ctx.prec=bits
    logT=arb(T).log()
    Y=(logT/logT.log()**2).exp()
    assert 6<Y<7
    powers=[]
    for p in range(2,int(Y.floor().unique_fmpz())+1):
        if not fmpz(p).is_prime():
            continue
        k,v=1,p
        while v<Y:
            powers.append((p,k))
            k,v=k+1,v*p
    assert powers==[(2,1),(2,2),(3,1),(5,1)]
    def constants():
        pi=arb.pi()
        return pi,pi.log(),[(arb(p**k).log(),1/(k*arb(p**k).sqrt()))
                             for p,k in ((2,1),(3,1),(5,1),(2,2))]
    pi,logpi,weights=constants()
    values=[]
    qhash=sha256()
    min_margin=2**50
    ties=0
    max_bits=bits
    for j in range(start,stop):
        t0=a+j*delta
        while True:
            t=arb(t0.numerator)/t0.denominator
            theta=acb(arb(1)/4,t/2).lgamma().imag-t*logpi/2
            x=1+(theta-sum((t*l).sin()*w for l,w in weights))/pi
            if x.rad()<arb(1)/2**30:
                break
            ctx.prec*=2
            max_bits=max(max_bits,ctx.prec)
            pi,logpi,weights=constants()
        z=x.mid().fmpq()
        q=(2*int(z.p)*grid.Q+int(z.q))//(2*int(z.q))
        qhash.update(str(q).encode("ascii")+b"\n")
        residual=abs(x-q/arb(grid.Q))
        assert residual<arb(1)/16
        if verify:
            assert residual<arb(1)/(2*grid.Q)
        margin=int(((arb(1)/(2*grid.Q)-residual).lower()*2**50).floor().unique_fmpz())
        min_margin=min(min_margin,margin)
        ties+=int(q%grid.Q==grid.Q//2)
        values.append((q+grid.Q//2)//grid.Q)
        if ctx.prec!=bits:
            ctx.prec=bits
            pi,logpi,weights=constants()
    return values,min_margin,ties,max_bits,qhash.digest()


def inputs():
    true,rnd,old,margins,actual,old_hits=nearest.inputs()
    assert sha256((ROOT/NEAREST_REPORT).read_bytes()).hexdigest()==NEAREST_SHA
    prior=reader.manifest(NEAREST_REPORT)["result"]
    near_hits=set(prior["nearest_hits"])
    assert nearest.transitions(actual,near_hits,old_hits)==prior["transitions"]
    return true,rnd,old,actual,near_hits,old_hits


def height_stats(true,rnd,old,new):
    codes=[k*nearest.STEP for k in new]
    metrics=grid.error_bounds(codes,true,True)
    moves={"better":0,"worse":0,"same":0}
    for a,b,q in zip(old,new,true):
        if a==b:
            moves["same"]+=1
            continue
        first=abs(a*nearest.STEP-q);second=abs(b*nearest.STEP-q)
        assert abs(first-second)>1
        moves["better" if second<first else "worse"]+=1
    matched=lambda col:{i for i,(a,b) in enumerate(zip(col,rnd)) if a==b}
    before,after=matched(old),matched(new)
    return {"metrics":metrics,"height_movement":moves,"old_nearest":len(before),"new_nearest":len(after),
            "recovered_nearest":len(after-before),"lost_nearest":len(before-after),
            "height_sha256":sha256(b"".join(c.to_bytes(16,"big",signed=True) for c in codes)).hexdigest()}


def classify(new,rnd,old,near_hits,old_hits,workers):
    known={}
    for col,hits in ((rnd,near_hits),(old,old_hits)):
        for n,h in enumerate(col,FIRST):
            yes=n in hits
            assert h not in known or known[h]==yes
            known[h]=yes
    unseen=sorted(set(new)-known.keys())
    codes=[k*nearest.STEP for k in unseen]
    solver=import_module("ch39-decoded-catalog-gauge-first-hit-census")
    angles=reader.allowed(codes,solver)
    indices=solver.complete(angles,codes,set(angles),workers)
    known.update({h:i in indices for i,h in enumerate(unseen,1)})
    print("不同新高度及需新判",len(set(new)),len(unseen),flush=True)
    return {n for n,h in enumerate(new,FIRST) if known[h]}


def packed(hits):
    bits=bytearray((LAST-FIRST+8)//8)
    for n in hits:
        assert FIRST<=n<=LAST
        i,k=divmod(n-FIRST,8);bits[i]|=1<<(7-k)
    return {"hex":bits.hex(),"sha256":sha256(bits).hexdigest()}


def scores(actual,near_hits,old,new):
    rounding_right=set(range(FIRST,LAST+1))-(actual^near_hits)
    prior_new_errors=(actual^old)&rounding_right
    assert len(prior_new_errors)==156
    repaired=prior_new_errors-(actual^new)
    remain=prior_new_errors-repaired
    def paired(before,after):
        return {"fixed_fn":len((actual-before)&after),"fixed_fp":len(before-actual-after),
                "new_fn":len((actual&before)-after),"new_fp":len(after-before-actual)}
    def confusion(pred):
        return [len(actual&pred),len(actual-pred),len(pred-actual),nearest.N-len(actual|pred)]
    return {"new_tp_fn_fp_tn":confusion(new),"old_tp_fn_fp_tn":confusion(old),"old_to_new":paired(old,new),
            "nearest_to_new":paired(near_hits,new),"within_previous_156_fixed_fn_fp":[len(repaired&actual),len(repaired-actual)],
            "within_previous_156_still_fn_fp":[len(remain&actual),len(remain-actual)]}


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--verify-grid",action="store_true")
    p.add_argument("--audit",action="store_true")
    args=p.parse_args()
    assert __debug__ and args.workers>0
    if args.audit:
        info=reader.manifest(REPORT)
        for filename,digest in info["files_sha256"].items():
            assert sha256((ROOT/filename).read_bytes()).hexdigest()==digest
        hist=grid.unpack(info["grid"])
        cert=info["grid"]
    else:
        with patch.object(grid,"row_block",square_rows):
            hist,cert=grid.get_grid(32768,224 if args.verify_grid else 128,args.workers,args.verify_grid)
        assert max(hist)<256
        data=bytes(hist)
        cert.update(histogram_u8_zlib_b64=b64encode(compress(data,9)).decode(),
                    histogram_sha256=sha256(data).hexdigest())
        print("GRID",json.dumps(cert,separators=(",",":")),flush=True)
        if args.verify_grid:
            return
    heights=grid.rows_from_histogram(32768,cert["min_count"],hist,FIRST,LAST)
    ticks=[int(h*16) for h in heights]
    assert all(k==16*h for k,h in zip(ticks,heights))
    true,rnd,old,actual,near_hits,old_hits=inputs()
    ctx.prec=192
    metrics=height_stats(true,rnd,old,ticks)
    if args.audit:
        result=info["result"]
        raw=bytes.fromhex(result["bitmap"]["hex"])
        assert len(raw)*8==nearest.N
        new={FIRST+i for i in range(nearest.N) if raw[i//8] & (1<<(7-i%8))}
        assert result=={"height":metrics,"gauge":scores(actual,near_hits,old_hits,new),"bitmap":packed(new)}
        print("旧块格点、双侧误差、全部位图和配对差异核验通过")
        return
    print("HEIGHTS",json.dumps(metrics,separators=(",",":")),flush=True)
    new=classify(ticks,rnd,old,near_hits,old_hits,args.workers)
    print("RESULT",json.dumps({"height":metrics,"gauge":scores(actual,near_hits,old_hits,new),
                               "bitmap":packed(new)},separators=(",",":")),flush=True)


if __name__=="__main__":
    main()

