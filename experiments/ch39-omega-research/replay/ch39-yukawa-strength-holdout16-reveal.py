"""重建十六个目标零点的有限素数盒，逐行认证零动量单态 H 投影强度并按预注册评分。"""
from collections import Counter
import csv
from decimal import Decimal
from fractions import Fraction
from functools import cache
from hashlib import sha256
from io import StringIO
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import arb, acb, ctx

ROOT = Path(__file__).resolve().parent
FIRST, LAST = 12173, 12188
DIGEST = "0b05eaa8c279c36cc43f9b96af6d7040d9756f6ebbbe883f67f3edeb7781eb98"
METHODS = ("smooth", "leading_secant")
PLACES = 10


def precision_hardy(hardy):
    # 原实现允许指定截断点和阶数。扩充其最小素因子表以细分已经编号的盒。
    cutoff = 8192
    spf = list(range(cutoff+1))
    for p in range(2,int(cutoff**.5)+1):
        if spf[p]==p:
            for k in range(p*p,cutoff+1,p):
                if spf[k]==k:
                    spf[k]=p
    logs = {p:arb(p).log() for p in range(2,cutoff+1) if spf[p]==p}
    evaluate = hardy["hardy"]
    evaluate.__globals__["N"] = cutoff
    evaluate.__globals__["spf"] = spf
    return lambda t:evaluate(t,48,cutoff=cutoff,prime_logs=logs)


def isolate(coarse, real, sign, fine):
    lo,hi = coarse
    for _ in range(12):
        mid = (lo+hi)/2
        if sign(lo)==sign(mid):
            lo = mid
        else:
            hi = mid
    # 割线只给窄盒候选；两端的严格异号独立认证该候选。
    x,y = real(lo),real(hi)
    zx,zy = fine(x).mid(),fine(y).mid()
    for _ in range(12):
        if abs(y-x)<arb(2)**-154:
            break
        nxt=(y-zy*(y-x)/(zy-zx)).mid()
        x,y,zx,zy=y,nxt,zy,fine(nxt).mid()
    den=2**152
    p=int((y*den).floor().unique_fmpz())
    low,high=Fraction(p-2,den),Fraction(p+3,den)
    assert lo<low<high<hi
    assert fine(real(low))*fine(real(high))<0
    return low,high


def decimal_bounds(value):
    if value.is_zero():
        return Decimal(0),Decimal(0)
    scale = 10**PLACES
    lower = int((value.lower()*scale).floor().unique_fmpz())
    upper = int((value.upper()*scale).ceil().unique_fmpz())
    return Decimal(lower)/scale, Decimal(upper)/scale


def actual():
    grid = run_path(str(ROOT/"ch39-holdout64-finite-prime-dyadic-ground.py"))
    hardy = run_path(str(ROOT/"ch39-prime-hardy-gram-gauge.py"))
    prior = run_path(str(ROOT/"ch39-higgs-prime-phase-holdout64.py"))
    cert = run_path(str(ROOT/"ch39-yukawa-source-holdout16-reveal.py"))["certificate"]
    weight=run_path(str(ROOT/"ch39-first-nine-gw-yukawa-projection.py"))["weight"]
    old = acb.zeta_zero
    def reference(i):
        assert i==35
        return old(i)
    with patch.object(acb,"zeta_zero",reference),patch.object(acb,"zeta_zeros",side_effect=AssertionError):
        geometry=run_path(str(ROOT/"ch39-first-ten-smooth-fermion-higgs-control.py"))
    ctx.prec=320
    fine=precision_hardy(hardy)
    @cache
    def sign(q):
        return hardy["sign"](grid["real"](q))
    a,b=[geometry["scan"]["higgs"]["regge"]["native"][x] for x in ("a","b")]
    trig=[(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    modes=[(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
           if k<=tuple(-x%13 for x in k)]
    source=geometry["scan"]["source"]
    results=[]
    with patch.object(acb,"zeta_zero",side_effect=AssertionError),patch.object(acb,"zeta_zeros",side_effect=AssertionError):
        left=int(prior["mid_height"](FIRST).floor().unique_fmpz())-1
        right=int(prior["mid_height"](LAST).ceil().unique_fmpz())+1
        before,after=grid["count"](left),grid["count"](right)
        assert before<FIRST<=LAST<=after
        depth,boxes=grid["initial_boxes"](left,right,after-before,sign)
        print("整带端点、计数、网格位数",left,right,before,after,depth,flush=True)
        for n in range(FIRST,LAST+1):
            lo,hi=isolate(boxes[n-before-1],grid["real"],sign,fine)
            real=grid["real"]
            t=real(lo).union(real(hi))
            label,h,hgap,_,_=grid["certify"](lo,hi,a,b,trig,modes)
            f,fgap,wgap=cert(real((lo+hi)/2),real((hi-lo)/2),modes,
                             geometry["approximate_lowest"],source,8*(a+b))
            # 不同底动量即严格零。同对时以两个共轭动量独立计算完整迹。
            if label=="zero" or h!=f:
                strength=arb(0)
            else:
                weights=[]
                for k in (h,tuple(-i%13 for i in h)):
                    color,m,gap=weight(k,t,source)
                    assert 0<color and 0<gap
                    weights.append(color*m)
                assert weights[0].overlaps(weights[1])
                strength=(weights[0]+weights[1])/2
                assert 0<strength<2 and strength.rad()<arb("1e-10")
            jl,ju=decimal_bounds(strength)
            results.append((n,lo,hi,label,",".join(map(str,f)),jl,ju))
            print(n,lo,hi,jl,ju,"间隔下界",*[v.str(8) for v in (hgap,fgap,wgap)],flush=True)
    return results


def score(results, guesses):
    out=StringIO()
    writer=csv.writer(out,delimiter="\t",lineterminator="\n")
    writer.writerow(("index","height_lo","height_hi","actual_h_pair","actual_f_rep","J_lo","J_hi",
                     *(m+s for m in METHODS for s in ("_abs_lo","_abs_hi","_class_ok"))))
    worst={m:[] for m in METHODS}
    counts={m:Counter() for m in METHODS}
    for row,g in zip(results,guesses,strict=True):
        n,lo,hi,h,f,l,u=row
        assert n==int(g["index"]) and (l>0 or l==u==0)
        fields=list(row)
        for m in METHODS:
            p=Decimal(g[m+"_J"])
            lower=max(Decimal(0),l-p,p-u)
            upper=max(abs(p-l),abs(p-u))
            prediction=int(g[m+"_positive"])
            counts[m][prediction,int(l>0)]+=1
            worst[m].append((lower,upper,n))
            fields.extend((lower,upper,int(prediction==int(l>0))))
        writer.writerow(fields)
    data=out.getvalue().encode()
    target=ROOT/"ch39-yukawa-strength-holdout16-results.tsv"
    if target.exists():
        assert data==target.read_bytes()
    else:
        target.write_bytes(data)
    print("真值表 SHA-256",sha256(data).hexdigest())
    for m,rows in worst.items():
        print(m,"平均绝对误差",*[sum(vals)/len(rows) for vals in zip(*[r[:2] for r in rows])],
              "最坏绝对误差",max(r[0] for r in rows),max(r[1] for r in rows),
              "混淆计数（预测，真实）",counts[m])


if __name__=="__main__":
    data=(ROOT/"ch39-yukawa-strength-holdout16-predictions.tsv").read_bytes()
    assert sha256(data).hexdigest()==DIGEST
    results=actual()
    score(results,list(csv.DictReader(StringIO(data.decode()),delimiter="\t")))
