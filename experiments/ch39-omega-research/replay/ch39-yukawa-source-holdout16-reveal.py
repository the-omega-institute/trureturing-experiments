"""在注册的预测表之后，用有限 Hardy 符号及全部谱纤维验证真实一次外源集合。"""
from collections import Counter
import csv
from fractions import Fraction
from functools import cache
from hashlib import sha256
from io import StringIO
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
DIGEST = "da93fa890d480ab9bb285ef5b3496e35a82045bd5d37674ccf9994caf0a876c8"
FIRST,LAST = 12157,12172


def residual_blocks(h, source):
    # 用精确二进候选本征矢的两种残差确定各模自己的误差和真实核隙。
    identity=source["eye"](8)
    basis=np.array([[complex(z) for z in row] for row in h.tolist()])
    eig,vec=np.linalg.eigh(basis)
    d=acb_mat(8,8)
    for i,t in enumerate(eig):
        d[i,i]=float(t)
    q=acb_mat(vec.tolist())
    adj=source["adj"]
    def sup(m):
        return 8*max(abs(z).upper() for row in m.tolist() for z in row)
    defect=sup(adj(q)*q-identity)
    resid=sup(h*q-q*d)
    assert defect<arb(".001")
    diag=[abs(d[i,i].real) for i in range(8)]
    delta=((resid+2*max(diag)*defect)/(1-defect)).upper()
    gap=(min(diag)-delta).lower()
    assert gap>0
    signerror=(delta/gap+defect*(2+defect)).upper()
    approx=acb_mat([[q[i,j] if eig[j]>0 else -q[i,j] for j in range(8)] for i in range(8)])*adj(q)
    sub=source["kernel"]["submatrix"]
    return (2*(source["eye"](4)+sub(approx,0,0)),2*(source["eye"](4)-sub(approx,4,4))),2*signerror,gap


def certificate(center,radius,modes,guess,source,speed):
    f,target=guess(center,modes)
    terms=source["noncommuting_terms"](center)
    lo,hi=source["bracket"](source["at_fiber"](f,terms))
    global_wilson=arb(20)
    for k,indices in modes:
        h=terms[0]
        for row,i in zip(terms[1],indices):
            p=row[i]
            h=h+p+source["adj"](p)
        blocks,error,gap=residual_blocks(h,source)
        global_wilson=global_wilson.min(gap)
        if k!=f:
            safe=(target*target+error).sqrt()
            assert all(source["positive"](m,safe) for m in blocks)
    motion=speed*radius
    assert motion<global_wilson
    loss=motion/(global_wilson-motion)
    assert hi+loss<target-loss
    return f,(target-hi-2*loss).lower(),global_wilson.lower()


def compute(grid,prior,predict,geometry):
    ctx.prec=224
    hardy=run_path(str(ROOT/"ch39-prime-hardy-gram-gauge.py"))
    ctx.prec=224
    @cache
    def sign(q):
        return hardy["sign"](grid["real"](q))
    left=int(prior["mid_height"](FIRST).floor().unique_fmpz())-1
    right=int(prior["mid_height"](LAST).ceil().unique_fmpz())+1
    before,after=grid["count"](left),grid["count"](right)
    assert before<FIRST<=LAST<=after
    depth,boxes=grid["initial_boxes"](left,right,after-before,sign)
    a,b=[geometry["scan"]["higgs"]["regge"]["native"][x] for x in ("a","b")]
    trig=[(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    modes=[(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
           if k<=tuple(-x%13 for x in k)]
    assert len(modes)==14281
    print("端点、整带计数与初始网格位数",left,right,before,after,depth,flush=True)
    rows=[]
    for n in range(FIRST,LAST+1):
        lo,hi=boxes[n-before-1]
        while hi-lo>Fraction(1,2**36):
            mid=(lo+hi)/2
            if sign(lo)==sign(mid):
                lo=mid
            else:
                hi=mid
        assert sign(lo)*sign(hi)<0 and hi-lo==Fraction(1,2**36)
        label,h,hgap,_,_=grid["certify"](lo,hi,a,b,trig,modes)
        center=grid["real"]((lo+hi)/2)
        radius=grid["real"]((hi-lo)/2)
        f,fgap,wgap=certificate(center,radius,modes,geometry["approximate_lowest"],geometry["scan"]["source"],8*(a+b))
        pair=lambda m:{m,tuple(-x%13 for x in m)}
        hh=set() if label=="zero" else pair(h)
        ff=pair(f)
        allowed=predict["source_set"](hh,ff)
        rows.append((n,predict["encode"](hh),predict["encode"](ff),predict["encode"](allowed)))
        print(n,*rows[-1][1:],"两类动量间隔、Wilson 核隙",hgap.str(9),fgap.str(9),wgap.str(9),flush=True)
    print("有限 Hardy 符号次数",sign.cache_info().currsize)
    return rows


def verify():
    data=(ROOT/"ch39-yukawa-source-holdout16-predictions.tsv").read_bytes()
    assert sha256(data).hexdigest()==DIGEST
    raw=acb.zeta_zero
    def reference(i):
        assert i==35
        return raw(i)
    with patch.object(acb,"zeta_zero",reference),patch.object(acb,"zeta_zeros",side_effect=AssertionError):
        geometry=run_path(str(ROOT/"ch39-first-ten-smooth-fermion-higgs-control.py"))
    with patch.object(acb,"zeta_zero",side_effect=AssertionError),patch.object(acb,"zeta_zeros",side_effect=AssertionError):
        grid=run_path(str(ROOT/"ch39-holdout64-finite-prime-dyadic-ground.py"))
        prior=run_path(str(ROOT/"ch39-higgs-prime-phase-holdout64.py"))
        predict=run_path(str(ROOT/"ch39-yukawa-source-holdout16-predict.py"))
        actual=compute(grid,prior,predict,geometry)
    predictions=list(csv.DictReader(StringIO(data.decode()),delimiter="\t"))
    stats=Counter()
    for (n,h,f,q),p in zip(actual,predictions,strict=True):
        assert n==int(p["index"])
        s,t=q==p["smooth_sources"],q==p["leading_secant_sources"]
        stats[s,t]+=1
        print("逐行全等评分",n,int(s),int(t))
    buffer=StringIO()
    writer=csv.writer(buffer,delimiter="\t",lineterminator="\n")
    writer.writerow(("index","actual_h","actual_f","actual_sources","smooth_correct","leading_secant_correct"))
    for (n,h,f,q),p in zip(actual,predictions,strict=True):
        writer.writerow((n,h,f,q,int(q==p["smooth_sources"]),int(q==p["leading_secant_sources"])))
    target=ROOT/"ch39-yukawa-source-holdout16-results.tsv"
    result=buffer.getvalue().encode()
    if target.exists():
        assert target.read_bytes()==result
    else:
        target.write_bytes(result)
    print("真值表 SHA-256",sha256(result).hexdigest())
    print("皆中、仅平滑、仅主和、皆失",*[stats[k] for k in ((True,True),(True,False),(False,True),(False,False))])


if __name__=="__main__":
    verify()
