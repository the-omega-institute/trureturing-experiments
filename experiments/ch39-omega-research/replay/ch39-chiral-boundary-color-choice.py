"""同一几何边界质量块的 Grassmann 行列式与裸平方迹下的色制备。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx, fmpq

graph = run_path(str(Path(__file__).with_name("ch39-bare-color-fermion.py")))["graph"]


def charge_scores(cap):
    degree = Counter(i for u,v,_,_ in graph["geo"]["edges"] for i in (u,v))
    pole = graph["soft"]["pole"]
    gap = (arb(3267)/3268).sqrt()/817
    interior = sorted(set(range(19)) - set(graph["boundary_sites"]()))
    right_weights = [gap if i == pole else arb(18-degree[i]) for i in interior]
    identity = acb_mat([[int(i == j) for j in interior] for i in interior])
    total = [arb(0) for _ in range(cap+4)]
    ceiling = arb(0)
    for zero in acb.zeta_zeros(1,14):
        for q in range(len(total)):
            lap = graph["laplacian"](q,zero.imag)
            d = acb_mat([[w.sqrt()*lap[i,j] for j in range(19)] for i,w in zip(interior,right_weights,strict=True)])
            square = identity + d*d.conjugate().transpose()
            det = square.det()
            assert det.real > 0 and det.imag.contains(0)
            total[q] += det.real.log()/14
            if q == 0:
                ceiling += 12*sum(square[i,i].real.log() for i in range(16))/14
    return total,ceiling


def verify():
    ctx.prec = 256
    cap = 64
    values, ceiling = charge_scores(cap)
    scores = {}
    for a in range(1-cap,cap):
        for b in range(a,cap):
            c = -a-b
            if b <= c < cap:
                row = (a,b,c)
                scores[row] = sum(values[abs(q+sign*k)] for k in row
                                  for q,sign in ((1,1),(1,1),(-4,-1),(2,-1)))
    norms = {row:sum(k*k for k in row) for row in scores}
    a, b = (-1,-1,2), (-62,-1,63)
    slope = (scores[b]-scores[a])/(norms[b]-norms[a])
    other_gaps = [scores[a]+slope*(norms[r]-norms[a])-s
                  for r,s in scores.items() if r not in (a,b)]
    assert len(scores) == 2048 and all(x > arb("0.13398") for x in other_gaps)
    assert arb("-0.00049925") < slope < arb("-0.00049924")
    w = fmpq(30-norms[a],norms[b]-norms[a])
    finite = scores[a] + (30-norms[a])*slope
    assert w == fmpq(3,976)
    fourth = 4*((1-w)*sum(k**4 for k in a) + w*sum(k**4 for k in b))
    assert fourth == 375432
    old = fmpq(46,49)*scores[-2,-2,4] + fmpq(3,49)*scores[-9,4,5]
    small = (scores[a] + 12*scores[-4,0,4])/13
    assert arb("0.1895043519") < small-old < arb("0.1895043521")
    # D D* 正半定，故任意整数荷的 log det(I+D D*) 都非负。
    large_weight = fmpq(24,2*2048**2-6)
    guaranteed = (1-large_weight)*scores[a]
    assert guaranteed > finite + arb("0.0086")
    assert scores[a] < ceiling
    print("旧制备被小整数见证超过的得分、有限格最优的斜率与第四矩",
          (small-old).str(13),slope.str(13),fourth)
    print("2048 尾部见证相对于整个 63 截断最优值的保守提升", (guaranteed-finite).str(12))


if __name__ == "__main__":
    verify()
