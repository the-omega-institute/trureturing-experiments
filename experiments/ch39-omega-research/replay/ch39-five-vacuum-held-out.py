"""在预定的第 2001 至 3000 枚双钟近返回样本上检验五点拟合势。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb_mat, ctx

here = Path(__file__).parent
quartic = run_path(str(here/"ch39-five-vacuum-quartic.py"))
decade = run_path(str(here/"ch39-charged-unification-decade.py"))
pair, q = quartic["pair"], quartic["q"]


def classify_sample(start,stop,selected,matched,center):
    assert len(selected)==10
    classify_signed_sample(start,stop,selected,{matched:center},sign=1)


def classify_signed_sample(start,stop,selected,centers,*,sign):
    model = decade["equal"]["shell"]()[0]
    ctx.prec = 80
    anchor = acb.zeta_zero(36).imag
    near,far = [],[]
    for h in range(start,stop+1):
        phases = model["phases"](acb.zeta_zero(h).imag-anchor)
        chords = [abs(v-sign) for v in phases.values()]
        distance = max(v.lower() for v in chords).union(max(v.upper() for v in chords))
        (near if h in selected else far).append(distance)
    assert len(near)==len(selected) and max(v.upper() for v in near)<min(v.lower() for v in far)
    ctx.prec = 384
    charged = decade["charged"]
    ref = charged["spectra"](model,35)
    for h in sorted(selected):
        current = charged["spectra"](model,h)
        tables = [a+12*b for a,b in zip(ref,current)]
        box = None
        if h in centers:
            box = decade["branches"]["root_box"](tables,*centers[h],117)
            w,ell = box
            assert q("-.45")<w<q("-.40") and q("1e15")<1000*ell.exp()<q("1e16")
        _,contained = decade["classify"](tables,box)
        assert bool(contained) == (h in centers)
        print(h,"整个矩形内的纯规范根数",int(h in centers),flush=True)


def verify():
    selected = {2630,2183,2858,2737,2301,2965,2406,2524,2966,2405}
    classify_sample(2001,3000,selected,2183,("-.411262446","28.39825680"))
    system,rhs,_,_,_ = quartic["fit"]()
    (w,parts), = pair["matched_rows"]((2183,),refine=True)
    z = (w+q(".423"))/q(".025")
    low,_ = pair["force_and_slope"](parts,q(".02"))
    high,_ = pair["force_and_slope"](parts,q("8"))
    row = arb_mat([[1,z,z**2,z**3,-low]])
    residual = quartic["linear_readout"](system,rhs,row)-high
    print("第2183枚的总作用一阶导数",residual,flush=True)
    assert q("-.0026") < residual < q("-.0014")


if __name__=="__main__":
    verify()
