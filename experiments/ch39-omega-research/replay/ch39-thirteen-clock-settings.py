"""十三个双钟设置精确平均所有非零谐波，并留下十五态的零荷贡献。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

static = run_path(str(Path(__file__).with_name("ch39-static-face-color-preparation.py")))
mixed = static["mixed"]


def verify():
    ctx.prec = 320
    rows, vertices = mixed["sharp"]["admissible_vertices"]()
    oriented = rows+[tuple(-k for k in r) for r in rows]
    winner = vertices[3]
    for length, total, static_count in ((3,529,433), (4,5025,3780)):
        flows = [(clock[724], clock[804]) for _, _, clock in static["cycle_products"](length)]
        assert len(flows) == total and flows.count((0,0)) == static_count
        assert all((i+3*j)*m % 13 != 0 for i, j in set(flows) if i or j for m in range(1,12))
        if length == 4:
            assert {(1,0),(-2,0)} <= set(flows)
        cosines = static["static_harmonics"](length)
        zero_modes = [2*r.count(-1)+r.count(-4)+r.count(2) for r in oriented]
        scores = []
        for r, zero in zip(oriented, zero_modes):
            static_score = 2*cosines[3]+cosines[6]+sum(mixed["colored"](cosines, 1, k) for k in r)
            scores.append((static_count*static_score+(total-static_count)*zero)/total)
        chosen = [i if a>b else i+8 for i,(a,b) in enumerate(zip(scores, scores[8:]))]
        assert all(not a.overlaps(b) for a,b in zip(scores, scores[8:]))
        best = [sum(arb(p)*scores[i] for p,i in zip(v,chosen)) for v in vertices]
        assert all(best[3] > b for b in best[:3])
        assert all(i == (j+8 if j == 3 else j) for j,(p,i) in enumerate(zip(winner,chosen)) if p)
        print("环长与完全平均后的最大十五态均值", length, best[3].str(13))

    adj = mixed["sharp"]["adjacent"]
    active = [(tuple(-k for k in r) if i==3 else r,p)
              for i,(r,p) in enumerate(zip(rows,winner)) if p]
    for shift in (-1,0,1):
        ns = tuple(n+shift for n in adj["three"]["NUMBERS"])
        raw = adj["forward"](ns, [(r,) for r,p in active])
        readings = [(*g,h[0]+t[0],h[1]+t[1]) for g,h,t in raw]
        out = [sum(arb(p)*y for (_,p),y in zip(active,col)) for col in zip(*readings)]
        assert all(not x.contains(0) for x in out)
        print("编号位移、两谱曲率与两谱电磁", shift, *(x.str(12) for x in out))


if __name__ == "__main__":
    verify()
