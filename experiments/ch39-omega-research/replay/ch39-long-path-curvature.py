"""三步链在标定格上的曲率，及其固定配对在其他格尺寸的一阶反馈。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

root = Path(__file__).resolve().parent
original = run_path(str(root/"ch39-long-path-statistics-pair.py"))
jets = run_path(str(root/"ch39-five-link-gaussian-holdout.py"))


def matrices(length):
    c = [(2*j*arb.pi()/length).cos() for j in range(length)]
    s = [(2*j*arb.pi()/length).sin() for j in range(length)]
    coeff = jets["link_jets"]()
    total = [[arb(0),arb(0)] for _ in range(3)]
    for i,j,k,t in product(range(length), repeat=4):
        fifth = (-i-j-k-t)%length
        for m,(i0,j0) in enumerate(((i,j),((2*i+k)%length,j),(i,(i+j+k)%length))):
            cs = (c[i0]+c[k],c[j0]+c[t],c[fifth])
            ss = (s[i0]-s[k],s[j0]-s[t],s[fifth])
            h = [(arb("10.1") if r == 0 else 0)-2*sum(ch[r][0]*v for ch,v in zip(coeff,cs))
                 for r in range(3)]
            v = [[2*sum(ch[r][b]*z for ch,z in zip(coeff,ss)) for b in (1,2,3)]
                 for r in range(3)]
            def dot(a,b):
                return sum(x*y for x,y in zip(a,b))
            d = h[0]**2-dot(v[0],v[0])
            assert d > 0
            slope = (2*h[0]*h[1]-2*dot(v[0],v[1]))/d
            curvature = 2*(h[1]**2+2*h[0]*h[2]-dot(v[1],v[1])-2*dot(v[0],v[2]))/d-slope**2
            total[m][0] += slope
            total[m][1] += curvature
    return [[(v-u)/length**4 for u,v in zip(total[0],row)] for row in total[1:]]


def verify():
    results = [matrices(n) for n in (13,16)]
    system = arb_mat([[v[0] for v in row] for row in results])
    weights = list(system.solve(arb_mat([[0],[original["source"]["required"](16)]])))
    product = original["local"]["torque"](39)[3]
    thresholds = []
    for n, row in zip((13,16),results):
        curvature = 2*jets["background"](n)[2]+sum(w*v[1] for w,v in zip(weights,row))
        assert curvature < 0
        thresholds.append(32-curvature/(2*product))
        print(n, "固定三步链在驻点的曲率",curvature.str(14),flush=True)
    assert arb("194.22537") < max(thresholds) < arb("194.22538")
    print("两处曲率同时为正的刚度下确界", max(thresholds).str(15))
    for n, lo, hi in [(14,".08509",".08510"),(15,".14339",".14340"),
                      (17,".01730",".01731"),(20,"-.00390","-.00389")]:
        slopes = original["pair_responses"](n,arb(1)/10)
        residual = jets["background"](n)[1]+sum(w*v for w,v in zip(weights,slopes))
        assert arb(lo) < residual < arb(hi)
        print(n,"固定三步链的总斜率",residual.str(14),flush=True)


if __name__ == "__main__":
    verify()
