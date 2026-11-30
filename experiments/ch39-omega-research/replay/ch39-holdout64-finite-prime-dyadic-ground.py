"""从整带两端计数与有限素数 Hardy 符号，直接认证六十四个编号的物质基态。"""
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

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
FIRST, LAST, N = 12093,12156,13
DIGEST = "5277055667271ce1b26e8e6b294797fda1aba21983ff23873ec13cd31ff19c4f"


def real(q):
    return arb(q.numerator)/q.denominator


def count(t):
    result = arb(t).zeta_nzeros().unique_fmpz()
    assert result is not None
    return int(result)


def initial_boxes(left,right,total,sign):
    depth = 0
    while True:
        den = 2**depth
        nodes = [Fraction(i,den) for i in range(left*den,right*den+1)]
        changes = [(p,q) for p,q in zip(nodes,nodes[1:]) if sign(p)*sign(q)<0]
        assert len(changes)<=total
        if len(changes)==total:
            return depth,changes
        depth += 1


def words(t,a,b):
    eye = acb_mat([[1,0],[0,1]])
    x,y = acb_mat([[0,1],[1,0]]),acb_mat([[0,-1j],[1j,0]])
    axis = (arb(8741547)/12563572).sqrt()
    def adj(q):
        return q.transpose().conjugate()
    def link(rate,direction):
        sn,cs = (t*rate).sin_cos()
        return cs*eye+acb(0,sn)*direction
    u,v = link(a,x),link(b,axis*x+(1-axis*axis).sqrt()*y)
    for m in (u,v,adj(u),adj(v),adj(u*v*adj(u)*adj(v))):
        yield ((m[0,0]+m[1,1]).real/2, (m[1,0]+m[0,1]).imag/2,
               (m[0,1]-m[1,0]).real/2, (m[0,0]-m[1,1]).imag/2)


def certify(lo,hi,a,b,trig,momenta):
    center = real((lo+hi)/2)
    loss = 4*(a+b)*real((hi-lo)/2)
    table = [[(w[0]*cs,*(t*sn for t in w[1:])) for sn,cs in trig] for w in words(center,a,b)]
    records = []
    for k,indices in momenta:
        spec = zip(*(row[j] for row,j in zip(table,indices)))
        scalar,x,y,z = map(sum,spec)
        radius = (x*x+y*y+z*z).nonnegative_part().sqrt()
        records.append((k,scalar+radius,radius))
    winner,top,rad = max(records,key=lambda r:float(r[1].mid()))
    next_upper = max(s.upper() for k,s,_ in records if k!=winner)
    gap = (top-next_upper-2*loss).lower()
    color = (2*rad-2*loss).lower()
    if gap<=0 or (winner!=(0,0,0,0) and color<=0):
        return None
    if top-loss>4:
        margin = (top-loss-4).lower()
        pair = sorted({winner,tuple(-x%N for x in winner)})
        label = "|".join(",".join(map(str,k)) for k in pair)
    elif top+loss<4:
        margin = (4-top-loss).lower()
        label = "zero"
    else:
        return None
    spectral_gap = 2*(gap if winner==(0,0,0,0) else min(gap,color))
    return label,winner,gap,margin,spectral_gap


def verify():
    smooth = run_path(str(ROOT/"ch39-higgs-prime-phase-holdout64.py"))["mid_height"]
    hardy = run_path(str(ROOT/"ch39-prime-hardy-gram-gauge.py"))
    assert (hardy["N"],hardy["M"])==(4096,32)
    ctx.prec = 384
    @cache
    def sign(q):
        return hardy["sign"](real(q))
    left = int(smooth(FIRST).floor().unique_fmpz())-1
    right = int(smooth(LAST).ceil().unique_fmpz())+1
    before,after = count(left),count(right)
    assert before<FIRST<=LAST<=after
    initial,boxes = initial_boxes(left,right,after-before,sign)
    print("首末端、两端整带计数、隔离网格位数",left,right,before,after,initial,flush=True)
    reference = (1-arb(244)/1734).acos()
    a,b = [(1-arb(chord)/1734).acos()-reference for chord in (724,804)]
    trig = [(2*arb.pi()*j/N).sin_cos() for j in range(N)]
    momenta = [(k,(*k,-sum(k)%N)) for k in product(range(N),repeat=4)
               if k<=tuple(-i%N for i in k)]
    assert len(momenta)==14281
    results = []
    for n in range(FIRST,LAST+1):
        lo,hi = boxes[n-before-1]
        depth = initial
        trial = certify(lo,hi,a,b,trig,momenta)
        while trial is None:
            mid = (lo+hi)/2
            if sign(mid)==sign(lo):
                lo = mid
            else:
                hi = mid
            depth += 1
            trial = certify(lo,hi,a,b,trig,momenta)
        label,k,gap,margin,lap = trial
        assert sign(lo)*sign(hi)==-1 and hi-lo==Fraction(1,2**depth)
        results.append((n,label,depth,gap,margin,lap))
        print(n,lo,hi,depth,k,label,gap.str(9),margin.str(9),lap.str(9),flush=True)
    # 直到所有独立标签算完才打开先期冻结的预测。
    source = (ROOT/"ch39-higgs-prime-phase-holdout64.tsv").read_bytes()
    assert sha256(source).hexdigest()==DIGEST
    rows = list(csv.DictReader(StringIO(source.decode()),delimiter="\t"))
    assert [int(r["index"]) for r in rows]==list(range(FIRST,LAST+1))
    scores = Counter()
    for row,(_,label,*_) in zip(rows,results):
        scores[row["smooth"]==label,row["leading_secant"]==label] += 1
    assert (left,right,before,after,initial)==(11643,11698,12091,12157,2)
    assert all(r[1]!="zero" for r in results)
    assert max(r[2] for r in results)==15 and [r[0] for r in results if r[2]==15]==[12121]
    assert all(r[3]>arb("8.26691e-6") and r[4]>arb(".2001645") and r[5]>arb("1.65338e-5") for r in results)
    assert tuple(scores[k] for k in ((True,True),(True,False),(False,True),(False,False)))==(37,3,21,3)
    assert sign.cache_info().currsize==551
    print("分母位数分布",sorted(Counter(r[2] for r in results).items()))
    print("最小动量峰隙、凝聚阈值距离、拉普拉斯谱隙下界",
          *(min(r[i] for r in results).str(15) for i in (3,4,5)))
    print("最深编号、零场编号",[r[0] for r in results if r[2]==max(t[2] for t in results)],
          [r[0] for r in results if r[1]=="zero"])
    print("有限 Hardy 符号调用数",sign.cache_info().currsize)
    print("皆中、仅平滑中、仅有限主和中、皆失",*[scores[k] for k in ((True,True),(True,False),(False,True),(False,False))])


if __name__=="__main__":
    with patch.object(acb,"zeta_zero",side_effect=AssertionError("禁用目标纵坐标入口")), \
         patch.object(acb,"zeta_zeros",side_effect=AssertionError("禁用目标纵坐标入口")):
        verify()
