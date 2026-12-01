"""回顾旧实高目录中 g_n≥32768 的固定高度块，比较三素数和与三个旧估计。"""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
import sys
from unittest.mock import patch

from flint import acb, arb, ctx

ROOT=Path(__file__).resolve().parent
FIRST,LAST=39425,72152
COUNT=LAST-FIRST+1
REPORT="ch39-prime-sum-published-height-block.md"
ACTUAL="ch39-prime-two-zero-heights.u96be"
PRIOR=("ch39-decoded-catalog-gauge-first-hit-counts.md","ch39-catalog-smooth-gauge-comparison-results.md",
       "ch39-catalog-prime-secant-gauge-results.md","ch39-gram-clipped-secant-gauge-results.md")
NAMES=("prime","smooth","secant","gram")
UNIT=10**15


def old_inputs_only(event,args):
    if event=="open" and isinstance(args[0],(str,bytes)):
        path=Path(args[0].decode() if isinstance(args[0],bytes) else args[0]).resolve()
        if path.is_relative_to(ROOT) and path.suffix not in (".py",".pyc") and path.name not in (*PRIOR,ACTUAL,REPORT):
            raise RuntimeError(f"未登记的目录数据 {path}")


def guard():
    single=acb.zeta_zero
    def old_single(n):
        if not 1<=n<=LAST:
            raise ValueError(f"编号越出旧目录 {n}")
        return single(n)
    def disabled(*args):
        raise ValueError("本次真实高度全部取自冻结二进制目录")
    acb.zeta_zero=staticmethod(old_single)
    acb.zeta_zeros=staticmethod(disabled)
    arb.zeta_nzeros=disabled
    sys.addaudithook(old_inputs_only)


def prior_labels():
    secant=import_module("ch39-catalog-prime-secant-gauge-count")
    actual,smooth=secant.frozen_inputs()
    raw=secant.base.manifest(PRIOR[2])["classification"]
    raw_hits=set(raw["corrected_hits"])
    assert secant.base.bitmap_digest(raw_hits)==raw["corrected_bitmap_sha256"]
    gram=secant.base.manifest(PRIOR[3])["classification"]
    gram_hits=raw_hits-set(gram["turn_off"])|set(gram["turn_on"])
    assert secant.base.bitmap_digest(gram_hits)==gram["clipped_bitmap_sha256"]
    block=set(range(FIRST,LAST+1))
    return {k:ids&block for k,ids in zip(("actual","smooth","secant","gram"),(actual,smooth,raw_hits,gram_hits))}


def codes_range(bounds):
    start,stop=bounds
    assert FIRST<=start<stop<=LAST+1
    secant=import_module("ch39-catalog-prime-secant-gauge-count")
    definition=import_module("ch39-prime-sum-third-thousand-forecast")
    with patch.multiple(definition,FIRST=start,LAST=stop-1):
        cols,certificate=definition.estimate(secant)
    assert certificate["primes"]==[2,3,5] and certificate["dyadic_T"]==32768
    left=secant.rounded(arb.gram_point(start-2))
    cols["gram"]=[]
    for n,t in enumerate(cols["secant"],start):
        right=secant.rounded(arb.gram_point(n-1))
        assert min(abs(t-left),abs(t-right))>1
        cols["gram"].append(min(right,max(left,t)))
        left=right
    return cols


def heights_digest(codes):
    return sha256(b"".join(c.to_bytes(16,"big",signed=True) for c in codes)).hexdigest()


def bounds(value):
    return [int((value.lower()*UNIT).floor().unique_fmpz()),int((value.upper()*UNIT).ceil().unique_fmpz())]


def error_stats(codes,truth):
    diff=[abs(x-y) for x,y in zip(codes,truth)]
    den=2**80
    # 估计与实高各有半码误差，真绝对差与整数码距离之差至多一码。
    min_sq=sum(max(0,k-1)**2 for k in diff)
    max_sq=sum((k+1)**2 for k in diff)
    mse=arb(min_sq).union(arb(max_sq))/(den**2*COUNT)
    ordered=sorted(diff)
    # 偶数样本的中位数取中间两项的平均。
    a,b=ordered[(COUNT-1)//2],ordered[COUNT//2]
    median=arb(a+b,2)/(2*den)
    worst=diff.index(max(diff))
    assert max(diff)-ordered[-2]>2
    return {"height_sha256":heights_digest(codes),"mse":bounds(mse),"rmse":bounds(mse.sqrt()),
            "median_abs":bounds(median),"max_abs":[FIRST+worst,bounds(arb(diff[worst],1)/den)]}


def bitmap(hits):
    data=bytearray((COUNT+7)//8)
    for n in hits:
        assert FIRST<=n<=LAST
        i,bit=divmod(n-FIRST,8)
        data[i]|=1<<(7-bit)
    return sha256(data).hexdigest()


def score(labels):
    actual=labels["actual"]
    result={}
    for name in NAMES:
        pred=labels[name]
        result[name]={"tp_fn_fp_tn":[len(actual&pred),len(actual-pred),len(pred-actual),COUNT-len(actual|pred)],
                      "bitmap_sha256":bitmap(pred)}
    smooth,prime=labels["smooth"],labels["prime"]
    return {"actual_bitmap_sha256":bitmap(actual),"actual_count":len(actual),"columns":result,
            "prime_fixed_fn_fp":[len((actual-smooth)&prime),len(smooth-prime-actual)],
            "prime_new_fn_fp":[len((actual&smooth)-prime),len(prime-smooth-actual)]}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--audit",action="store_true")
    args=parser.parse_args()
    assert args.workers>0 and __debug__
    secant=import_module("ch39-catalog-prime-secant-gauge-count")
    labels=prior_labels()
    if args.audit:
        doc=secant.base.manifest(REPORT)
        for key,digest in doc["files_sha256"].items():
            assert sha256((ROOT/key).read_bytes()).hexdigest()==digest
        labels["prime"]=set(doc["result"]["prime_hits"])
        assert score(labels)==doc["result"]["labels"]
        print("旧块五张位图与四张混淆矩阵核对通过")
        return
    table=import_module("ch39-tripled-clock-height-decoding")
    truth=table.read_catalog()[FIRST-1:LAST]
    assert len(truth)==COUNT
    secant.init_heights()
    assert secant.midpoint(FIRST-1)<32768<secant.midpoint(FIRST)
    assert secant.midpoint(LAST-1)<56000<secant.midpoint(LAST)<65536
    chunks=[(i,min(i+400,LAST+1)) for i in range(FIRST,LAST+1,400)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        batches=list(pool.map(codes_range,chunks))
    ctx.prec=256
    cols={name:[i for batch in batches for i in batch[name]] for name in NAMES}
    assert all(len(codes)==COUNT for codes in cols.values())
    info={name:error_stats(vals,truth) for name,vals in cols.items()}
    pairs={}
    for name in ("smooth","secant","gram"):
        better=worse=equal=0
        for x,y,a in zip(cols["prime"],cols[name],truth):
            dx,dy=abs(x-a),abs(y-a)
            if x==y:
                raise ValueError("同一码的不同公式需要独立判定")
            assert abs(dx-dy)>2
            if dx<dy:
                better+=1
            else:
                worse+=1
        pairs[name]=[better,worse,equal]
    print("HEIGHTS",json.dumps(info,separators=(",",":")),flush=True)
    solver=import_module("ch39-decoded-catalog-gauge-first-hit-census")
    codes=cols["prime"]
    angles=secant.base.allowed(codes,solver)
    labels["prime"]={FIRST+i-1 for i in solver.complete(angles,codes,set(angles),args.workers)}
    result={"actual_height_block_sha256":heights_digest(truth),"height_statistics":info,
            "prime_closer_farther_equal":pairs,"prime_hits":sorted(labels["prime"]),"labels":score(labels)}
    print("RESULT",json.dumps(result,separators=(",",":")),flush=True)


if __name__ in ("__main__","__mp_main__"):
    guard()
if __name__=="__main__":
    main()

