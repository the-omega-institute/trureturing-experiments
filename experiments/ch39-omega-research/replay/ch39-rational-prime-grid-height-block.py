"""有理格点的绝对编号预报，及封存高度块的误差与规范根回顾。"""

from argparse import ArgumentParser
from base64 import b64encode, b64decode
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
from zlib import compress, decompress

from flint import acb, arb, ctx, fmpz

ROOT=Path(__file__).resolve().parent
FIRST,LAST=39425,72152
REPORT="ch39-rational-prime-grid-height-block.md"
LOCAL_REPORT="ch39-prime-sum-published-height-block.md"
Q=2**20
UNIT=10**15


def mesh(T):
    assert T>=1
    B=T.bit_length()
    m=(5*T*B+1)//2
    return m,Fraction(T,2),Fraction(5*T,2*m)


def row_block(job):
    T,start,stop,bits,verify=job
    m,a,delta=mesh(T)
    pmax=max(5,int(fmpz(T).root(1000)))
    primes=[p for p in range(2,pmax+1) if fmpz(p).is_prime()]
    ctx.prec=bits
    def constants():
        pi=arb.pi()
        return pi,pi.log(),[(arb(p).log(),1/arb(p).sqrt()) for p in primes]
    pi,logpi,weights=constants()
    vals=[]
    qhash=sha256()
    min_margin=2**50
    ties=0
    prec_max=bits
    for j in range(start,stop):
        t0=a+j*delta
        while True:
            t=arb(t0.numerator)/t0.denominator
            theta=acb(arb(1)/4,t/2).lgamma().imag-t*logpi/2
            x=1+(theta-sum((t*l).sin()*w for l,w in weights))/pi
            if x.rad()<arb(1)/2**30:
                break
            ctx.prec*=2
            prec_max=max(prec_max,ctx.prec)
            pi,logpi,weights=constants()
        # 中点为精确二进有理数。两次取整皆用有理整数除法，半整数取较大者。
        z=x.mid().fmpq()
        q=(2*int(z.p)*Q+int(z.q))//(2*int(z.q))
        qhash.update(str(q).encode("ascii")+b"\n")
        residual=abs(x-q/arb(Q))
        assert residual<arb(1)/16
        if verify:
            assert residual<arb(1)/(2*Q), (j,residual)
        if q%Q==Q//2:
            ties+=1
        min_margin=min(min_margin,int(((arb(1)/(2*Q)-residual).lower()*2**50).floor().unique_fmpz()))
        vals.append((q+Q//2)//Q)
        if ctx.prec!=bits:
            ctx.prec=bits
            pi,logpi,weights=constants()
    return vals,min_margin,ties,prec_max,qhash.digest()


def error_bounds(codes,truth,grid_exact=False):
    # 整数量纲为半个 2^-80 码。格点列无舍入误差，其他估计与真实各有半码。
    extra=1 if grid_exact else 2
    low=[]; high=[]
    for c,z in zip(codes,truth):
        distance=2*abs(c-z)
        low.append(max(0,distance-extra)); high.append(distance+extra)
    N=len(codes);den=2**81
    def scaled(v,w):
        return [int((v.lower()*UNIT).floor().unique_fmpz()),int((w.upper()*UNIT).ceil().unique_fmpz())]
    return {"mae":scaled(arb(sum(low))/(N*den),arb(sum(high))/(N*den)),
            "rmse":scaled((arb(sum(k*k for k in low))/(N*den**2)).sqrt(),
                          (arb(sum(k*k for k in high))/(N*den**2)).sqrt())}


def digest(data):
    return sha256(data).hexdigest()


def unpack(record):
    counts=decompress(b64decode(record["histogram_u8_zlib_b64"]))
    assert len(counts)==record["max_count"]-record["min_count"]+1
    assert digest(counts)==record["histogram_sha256"]
    return counts


def rows_from_histogram(T,minimum,histogram,first,last):
    _,a,delta=mesh(T)
    cumulative=[0]
    for size in histogram:
        cumulative.append(cumulative[-1]+size)
    assert cumulative[-1]==mesh(T)[0]
    return [a+delta*cumulative[max(0,min(n-minimum,len(histogram)))] for n in range(first,last+1)]


def get_grid(T,bits,workers,verify):
    m,a,delta=mesh(T)
    jobs=[(T,j,min(m,j+8192),bits,verify) for j in range(0,m,8192)]
    vals=[]
    block_hash=sha256()
    margin=2**50;ties=0;max_bits=bits
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for block,lower,num,prec,block_digest in pool.map(row_block,jobs):
            vals.extend(block);margin=min(margin,lower);ties+=num;max_bits=max(max_bits,prec)
            block_hash.update(block_digest)
    assert len(vals)==m
    lo,hi=min(vals),max(vals)
    hist=[0]*(hi-lo+1)
    for v in vals:
        hist[v-lo]+=1
    count_hash=digest(b"".join(str(x).encode("ascii")+b"\n" for x in vals))
    cert={"min_count":lo,"max_count":hi,"integer_count_ascii_sha256":count_hash,
          "q_chunk8192_sha256":block_hash.hexdigest(),
          "descents":sum(x>y for x,y in zip(vals,vals[1:])),"rational_half_ties":ties,
          "dyadic_rounding_margin_lower_2pow50":margin,"max_bits":max_bits}
    return hist,cert


def load_previous():
    old=import_module("ch39-prime-sum-published-height-block")
    local=import_module("ch39-catalog-smooth-gauge-comparison-count").manifest(LOCAL_REPORT)
    labels=old.prior_labels()
    labels["prime"]=set(local["result"]["prime_hits"])
    assert old.score(labels)==local["result"]["labels"]
    return old,labels


def scoring(hits,labels):
    result={}
    a=labels["actual"]
    N=LAST-FIRST+1
    for key,p in (("grid",hits),("local_prime",labels["prime"]),("smooth",labels["smooth"])):
        result[key]=[len(a&p),len(a-p),len(p-a),N-len(a|p)]
    return result


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--T",type=int,default=32768)
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--verify-grid",action="store_true",help="以224位独立认证全部格点及整数码")
    p.add_argument("--indices",nargs=2,type=int,help="仅输出两端所含各绝对编号及有理预测")
    p.add_argument("--audit",action="store_true")
    args=p.parse_args()
    assert args.T>0 and args.workers>0 and __debug__
    reader=import_module("ch39-catalog-smooth-gauge-comparison-count")
    if args.audit:
        info=reader.manifest(REPORT)
        for name,expected in info["files_sha256"].items():
            assert digest((ROOT/name).read_bytes())==expected
        hist=unpack(info["grid"])
        assert info["grid"]["descents"]==0
        count_hash=sha256()
        for value,num in enumerate(hist,info["grid"]["min_count"]):
            count_hash.update((str(value).encode("ascii")+b"\n")*num)
        assert count_hash.hexdigest()==info["grid"]["integer_count_ascii_sha256"]
        heights=rows_from_histogram(32768,info["grid"]["min_count"],hist,FIRST,LAST)
        codes=[h*2**80 for h in heights]
        assert all(c.denominator==1 for c in codes)
        assert digest(b"".join(int(c).to_bytes(16,"big",signed=True) for c in codes))==info["result"]["height_sha256"]
        old,labels=load_previous()
        assert scoring(set(info["result"]["grid_hits"]),labels)==info["result"]["confusion"]
        assert old.bitmap(set(info["result"]["grid_hits"]))==info["result"]["grid_bitmap_sha256"]
        print("全局直方图、32728个有理高度、命中清单和三张混淆矩阵通过")
        return
    hist,cert=get_grid(args.T,224 if args.verify_grid else 128,args.workers,args.verify_grid)
    print("CERT",json.dumps(cert),flush=True)
    if args.indices:
        lo,hi=args.indices
        assert 1<=lo<=hi
        for n,h in enumerate(rows_from_histogram(args.T,cert["min_count"],hist,lo,hi),lo):
            print(n,h.numerator,h.denominator)
        return
    if args.T!=32768:
        # 各桶和有理网格足以恢复所有绝对编号的预测，包括端点饱和的编号。
        m,a,delta=mesh(args.T)
        print("GLOBAL",json.dumps({"T":args.T,"m":m,"a":[a.numerator,a.denominator],
              "delta":[delta.numerator,delta.denominator],"first_count":cert["min_count"],
              "multiplicities":hist},separators=(",",":")))
        return
    assert max(hist)<256
    raw=bytes(hist)
    cert.update(histogram_sha256=digest(raw),histogram_u8_zlib_b64=b64encode(compress(raw,9)).decode())
    print("GRID",json.dumps(cert,separators=(",",":")),flush=True)
    if args.verify_grid:
        return
    heights=rows_from_histogram(32768,cert["min_count"],hist,FIRST,LAST)
    assert all((h*2**80).denominator==1 for h in heights)
    codes=[int(h*2**80) for h in heights]
    code_sha=digest(b"".join(c.to_bytes(16,"big",signed=True) for c in codes))
    # 以下验证区段在预报后运行，仅读旧实高目录和已公开的旧比较。
    old,labels=load_previous()
    truth=import_module("ch39-tripled-clock-height-decoding").read_catalog()[FIRST-1:LAST]
    jobs=[(i,min(i+400,LAST+1)) for i in range(FIRST,LAST+1,400)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        batches=list(pool.map(old.codes_range,jobs))
    ctx.prec=192
    errors={"grid":error_bounds(codes,truth,True)}
    for k,label in (("smooth","smooth"),("prime","local_prime")):
        vals=[v for row in batches for v in row[k]]
        errors[label]=error_bounds(vals,truth)
    solver=import_module("ch39-decoded-catalog-gauge-first-hit-census")
    unique=sorted(set(codes))
    angles=reader.allowed(unique,solver)
    keys=solver.complete(angles,unique,set(angles),args.workers)
    positive={unique[k-1] for k in keys}
    hits={n for n,c in enumerate(codes,FIRST) if c in positive}
    result={"height_sha256":code_sha,"metrics":errors,"grid_hits":sorted(hits),"confusion":scoring(hits,labels),
            "grid_bitmap_sha256":old.bitmap(hits)}
    print("RESULT",json.dumps(result,separators=(",",":")),flush=True)


if __name__=="__main__":
    main()

