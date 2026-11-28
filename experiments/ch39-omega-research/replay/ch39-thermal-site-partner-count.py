"""两实际钟高上，局部热占据独立抽样产生伙伴概率所需最少样本数。"""
from functools import cache
from itertools import combinations_with_replacement, pairwise
from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
HEIGHTS = (2346312,2346314)
TRIPLES = [(i,j,k,1 if i==k else 3 if i==j or j==k else 6)
           for i,j,k in combinations_with_replacement(range(19),3)]


def data(n):
    clocks = geo["phases"](acb.zeta_zero(n).imag)
    mat = geo["matrix"](0,clocks)
    values, vectors = mat.eig(right=True,algorithm="rump")
    order = sorted(range(19),key=lambda j:float(values[j].real.mid()))
    levels = [values[j].real for j in order]
    assert all(v.imag.contains(0) for v in values)
    assert all(a<b for a,b in pairwise(levels))
    gaps = [arb(0)]+[v-levels[0] for v in levels[1:]]
    columns = []
    for j in order:
        squared = [abs(vectors[i,j])**2 for i in range(19)]
        norm = sum(squared)
        assert norm>0
        columns.append([v/norm for v in squared])
    projectors = arb_mat(columns).transpose()

    @cache
    def unnormalized(t):
        weights = [arb(1)]+([arb(0) for _ in gaps[1:]] if t is None else
                             [(-t*g).exp() for g in gaps[1:]])
        return list(projectors*arb_mat([[v] for v in weights])), sum(weights)

    def bounds(left,right):
        hi,zhi = unnormalized(left)
        lo,zlo = unnormalized(right)
        return ([(v/zhi).lower().max(arb(0)) for v in lo],[(v/zlo).upper() for v in hi])

    return bounds, (1+clocks[724].real)/2


def certify_three(first, second, target):
    a,b = target
    slope = arb(7)/8
    threshold = b-slope*a-arb(".001")
    def certify(left,right):
        # 每个站的未归一和与整个配分函数都随温度参数单调递减。
        p,_ = first(left,right)
        _,q = second(left,right)
        excess = sum(n*(q[i]*q[j]*q[k]-slope*p[i]*p[j]*p[k]).max(arb(0))
                     for i,j,k,n in TRIPLES)
        if excess < threshold:
            return 1
        assert right is not None and right-left>2**-40
        mid = (left+right)/2
        return certify(left,mid)+certify(mid,right)
    # 所有端点是精确二进制数，最后一段右端直接使用基态投影。
    count = certify(0,2048)+certify(2048,None)
    print("三样本正部上界连续覆盖段数、目标两率",count,a.str(14),b.str(14))


def bin_counts(bounds):
    lo,hi = bounds(1024,1024)
    success = sum(lo[i].union(hi[i]) for i in (1,2,5))
    exactly_one = 4*success*(1-success)**3
    two_or_more = sum(comb(4,k)*success**k*(1-success)**(4-k) for k in range(2,5))
    return [exactly_one,two_or_more]


def certify_four(first,second,target):
    # 只记录是否落入三个外圈站，使用一个固定的有限逆温度。
    rows = [bin_counts(bounds) for bounds in (first,second)]
    rates = arb_mat(rows).solve(arb_mat([[p] for p in target]))
    assert all(0 < f < 1 for f in rates)
    print("恰一次与至少两次命中时的传递概率",[f.str(14) for f in rates])
    errors = []
    for n in range(2346316,2346339,2):
        bounds,p = data(n)
        prediction = sum(x*y for x,y in zip(bin_counts(bounds),rates))
        errors.append(abs(prediction-p))
    assert all(e>0 for e in errors)
    print("随后十二枚的最小、最大绝对概率误差",min(errors).str(13),max(errors).str(13))
    return rates


if __name__=="__main__":
    ctx.prec=320
    (first,a),(second,b) = (data(n) for n in HEIGHTS)
    certify_three(first,second,(a,b))
    certify_four(first,second,(a,b))
