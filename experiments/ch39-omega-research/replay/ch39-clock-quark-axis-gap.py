"""用原十二条钟边三零模的六条投影射线排除正边权质量层级与顶底混合。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

core = run_path(str(Path(__file__).with_name("ch39-clock-incidence-three-flavors.py")))
geo = core["geo"]
adjoint, identity = core["adjoint"],core["identity"]
EDGES = list(core["clock_edges"].items())


def coherence(n):
    clocks = geo["phases"](acb.zeta_zero(n).imag)
    raw = {(i,j):z for i,j,d,z in geo["edges"]}
    d = acb_mat(12,9)
    for k,(edge,length) in enumerate(EDGES):
        i,j = edge
        d[k,i],d[k,j] = -1,raw[edge]*clocks[length]
    p = identity(12)-d*(adjoint(d)*d).inv()*adjoint(d)
    rows = [i for i,(_,length) in enumerate(EDGES) if length==724]
    assert len(rows)==6 and all(p[i,i].real>0 for i in rows)
    values = [abs(p[i,j])/(p[i,i].real*p[j,j].real).sqrt() for i,j in combinations(rows,2)]
    return max(v.upper() for v in values)


def angle_error(c,heavy_share):
    # p 是迹归一后权重最大射线的份额，先由纯度证 p>1/2，再用二次不等式解尾重。
    loss = (1-heavy_share**2)/(1-c**2)
    if not loss < arb(1)/2:
        return None
    tail = (1-(1-2*loss).sqrt())/2
    cross = c*(1-c*c).sqrt() if 2*c*c < 1 else arb(1)/2
    return (cross*tail/(heavy_share-tail)).atan()


def verify():
    ctx.prec=256
    shares = [1/(1+(arb(charm)+arb(light))/arb(top)) for light,charm,top in
              ((".00000629",".00316",".8573"),(".0000137",".000271",".01392"))]
    assert shares[0]>arb(".995") and shares[1]>arb(".979")
    def box(center,radius):
        return arb(center)+arb(0,arb(radius).upper())
    observed = (box(".04275",".00042").cos()*box(".00377",".00008").cos()).acos()
    assert arb(".042")<observed<arb(".044")
    cap = arb(5)/8
    uniform = sum(angle_error(cap,v) for v in (arb(".995"),arb(".979")))
    assert uniform < arb(".02236") and cap.acos()-uniform > arb(".8733")
    strong, excluded, others = [],[],[]
    for n in (11366,11431,*range(2346268,2346315,2)):
        c = coherence(n)
        if c < cap:
            strong.append(n)
        errs = [angle_error(c,v) for v in shares]
        if all(v is not None for v in errs):
            total = sum(errs)
            if total < observed and c.acos()-total > observed:
                excluded.append(n)
                continue
        others.append(n)
    assert strong == excluded == [11366,11431,*range(2346268,2346315,2)] and not others
    print("重线角观测窗、四个指定高度的同射线与异射线界",
          observed.str(12),uniform.str(12),(cap.acos()-uniform).str(12))
    print("通过 5/8 统一证书的编号",strong)
    print("通过逐高度证书的编号",excluded)
    print("本判据未决定的编号",others)


if __name__=="__main__":
    verify()
