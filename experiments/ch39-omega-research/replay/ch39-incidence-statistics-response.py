"""直接从边关联矩阵分解原拉普拉斯，并比较两种统计所选制备的九高度响应。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

native = run_path(str(Path(__file__).with_name("ch39-native-color-determinant.py")))
graph, sharp = native["graph"], native["sharp"]


def check_incidence(q, h):
    geo, soft = graph["geo"], graph["soft"]
    delta = arb(23)/25*arb(2)**-20/(h*h+soft["point"]["study"]["offset"])
    clocks = geo["phases"](h)
    edges = geo["edges"]
    incidence = acb_mat(len(edges), 19)
    for e,(i,j,d,z) in enumerate(edges):
        spoke = soft["pole"] in (i,j)
        w = 1-delta if spoke and (i in soft["star"]["orbit"] or j in soft["star"]["orbit"]) else arb(1)
        phase = acb(1) if spoke else (z*clocks.get(d,1))**q
        incidence[e,i] = w.sqrt()
        incidence[e,j] = -w.sqrt()*phase
    diff = incidence.conjugate().transpose()*incidence-graph["laplacian"](q,h)
    assert len(edges)-19 == 116 and all(z.contains(0) and abs(z)<arb("1e-35") for z in diff.entries())


def verify():
    ctx.prec = 320
    for q in (0, 1, -4, 7):
        check_incidence(q, acb.zeta_zero(14).imag)
    rows, vertices = sharp["admissible_vertices"]()
    bosons = [(tuple(-k for k in r) if i==3 else r,w)
              for i,(r,w) in enumerate(zip(rows,vertices[3])) if w]
    fermions = [(tuple(-k for k in r),w) for r,w in bosons]
    adj = sharp["adjacent"]
    for shift in (-1,0,1):
        numbers = tuple(n+shift for n in adj["three"]["NUMBERS"])
        profiles = bosons+fermions
        raw = adj["forward"](numbers, [(r,) for r,w in profiles])
        readings = [(*g,h[0]+t[0],h[1]+t[1]) for g,h,t in raw]
        for offset, group in ((0,bosons),(len(bosons),fermions)):
            out = [sum(arb(w)*x for (_,w),x in zip(group,col))
                   for col in zip(*readings[offset:offset+len(group)])]
            if shift < 0:
                assert (out[0]<0<out[1] if not offset else out[1]<0<out[0])
                assert out[2]<0 and out[3]<0
            else:
                assert out[0]<0<out[1] and out[3]<0<out[2]
            print("位移、制备统计、两谱曲率与两谱电磁", shift, "复标量" if not offset else "边点费米子",
                  *(x.str(12) for x in out))


if __name__ == "__main__":
    verify()
