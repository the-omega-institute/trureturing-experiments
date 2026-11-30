"""先冻结64行物质基态预测，再由独立子命令调用真实零点并评分。"""
import argparse
import csv
from collections import Counter
from hashlib import sha256
from io import StringIO
from itertools import product
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
PREDICTIONS = ROOT / "ch39-higgs-prime-phase-holdout64.tsv"
FIRST, COUNT, N = 12093, 64, 13


def mid_height(n):
    theta_target = (arb(n)-arb(3)/2)*arb.pi()
    def residual(t):
        return acb(arb(1)/4,t/2).lgamma().imag-t*arb.pi().log()/2-theta_target
    def derivative(t):
        return (acb(arb(1)/4,t/2).digamma().real-arb.pi().log())/2
    y = arb(n)-arb(11)/8
    t = 2*arb.pi()*y/(y/arb(1).exp()).lambertw()
    for _ in range(3):
        t = (t-residual(t)/derivative(t)).mid()
    eps = arb("1e-30")
    assert residual(t-eps)<0<residual(t+eps) and derivative(t+arb(0,eps))>0
    return t+arb(0,eps)


def leading(t):
    theta = acb(arb(1)/4,t/2).lgamma().imag-t*arb.pi().log()/2
    m = int((t/(2*arb.pi())).sqrt().floor().unique_fmpz())
    return 2*sum((theta-t*arb(j).log()).cos()/arb(j).sqrt() for j in range(1,m+1))


def first_correction(n, t):
    step = (arb.gram_point(n-1)-arb.gram_point(n-2))/16
    slope = (leading(t+step)-leading(t-step))/(2*step)
    assert not slope.contains(0)
    return t-leading(t)/slope


def matter_label(t):
    identity = acb_mat([[1,0],[0,1]])
    x = acb_mat([[0,1],[1,0]])
    y = acb_mat([[0,-1j],[1j,0]])
    axis = (arb(8741547)/12563572).sqrt()
    reference = (1-arb(244)/1734).acos()
    angles = [((1-arb(chord)/1734).acos()-reference)*t for chord in (724,804)]
    u,v = [a.cos()*identity+acb(0,a.sin())*d for a,d in zip(angles,(x,axis*x+(1-axis**2).sqrt()*y))]
    def adj(m):
        return m.transpose().conjugate()
    links = (u,v,adj(u),adj(v),adj(u*v*adj(u)*adj(v)))
    words = []
    for matrix in links:
        m = matrix
        scalar = (m[0,0]+m[1,1]).real/2
        vector = ((m[1,0]+m[0,1]).imag/2,(m[0,1]-m[1,0]).real/2,(m[0,0]-m[1,1]).imag/2)
        words.append([(scalar*cs,tuple(z*sn for z in vector)) for sn,cs in TRIG])
    scores = []
    for k, indices in MOMENTA:
        terms = [w[i] for w,i in zip(words,indices)]
        s = sum(v for v,_ in terms)
        vec = [sum(v[j] for _,v in terms) for j in range(3)]
        upper = s+sum(x*x for x in vec).nonnegative_part().sqrt()
        scores.append((k,upper))
    winner, score = max(scores, key=lambda pair:float(pair[1].mid()))
    if max(s.upper() for _,s in scores)<4:
        return "zero"
    assert score > 4
    others = [k for k,v in scores if k!=winner and not v < score]
    if others:
        raise ArithmeticError(f"最低动量发生未证明的额外简并：{winner}，{others}")
    group = sorted({winner, tuple(-v%N for v in winner)})
    return "|".join(",".join(map(str,k)) for k in group)


def init():
    global TRIG, MOMENTA
    ctx.prec = 192
    TRIG = [(2*arb.pi()*i/N).sin_cos() for i in range(N)]
    MOMENTA = [(k,(*k,-sum(k)%N)) for k in product(range(N),repeat=4)
               if k<=tuple(-i%N for i in k)]
    assert len(MOMENTA)==(N**4+1)//2


def predict():
    """第一阶段只用编号和固定解析输入，完全独立于仓库中自动载入零点的其他模块。"""
    buffer = StringIO()
    writer = csv.writer(buffer,delimiter="\t",lineterminator="\n")
    writer.writerow(("index","smooth","leading_secant"))
    for n in range(FIRST,FIRST+COUNT):
        t = mid_height(n)
        writer.writerow((n,matter_label(t),matter_label(first_correction(n,t))))
    payload = buffer.getvalue().encode()
    if PREDICTIONS.exists():
        assert payload==PREDICTIONS.read_bytes()
    else:
        PREDICTIONS.write_bytes(payload)
    print("预测表SHA-256",sha256(payload).hexdigest())


def reveal(expected_digest):
    """第二阶段核对公开冻结的行后读取实际零点，输出完整真值表与配对评分。"""
    payload=PREDICTIONS.read_bytes()
    assert sha256(payload).hexdigest()==expected_digest
    rows=list(csv.DictReader(StringIO(payload.decode()),delimiter="\t"))
    assert [int(r["index"]) for r in rows]==list(range(FIRST,FIRST+COUNT))
    zs=acb.zeta_zeros(FIRST,COUNT)
    assert all(z.real==arb(1)/2 for z in zs) and all(a.imag<b.imag for a,b in zip(zs,zs[1:]))
    counts=Counter()
    print("index\tactual\tsmooth_correct\tleading_secant_correct")
    for r,z in zip(rows,zs):
        actual=matter_label(z.imag)
        g,h=[int(r[key]==actual) for key in ("smooth","leading_secant")]
        counts[g,h]+=1
        print(r["index"],actual,g,h,sep="\t")
    print("两者皆中、仅平滑中、仅主和中、两者皆失",
          *(counts[k] for k in ((1,1),(1,0),(0,1),(0,0))))


if __name__=="__main__":
    options=argparse.ArgumentParser(description=__doc__)
    sub=options.add_subparsers(dest="stage",required=True)
    sub.add_parser("predict")
    score=sub.add_parser("reveal")
    score.add_argument("--sha256",required=True)
    args=options.parse_args()
    init()
    if args.stage=="predict":
        predict()
    else:
        reveal(args.sha256)
