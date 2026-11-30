"""事前固定的第9001至10000枚负向近返回。检验四次素数干涉源。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

quartic = run_path(str(Path(__file__).with_name("ch39-prime-pair-quartic-source.py")))
gw = quartic["joint"]["gw"]
old = gw["returns"]
source,nonic,poly = old["source"],old["nonic"],old["poly"]
pair,decade = source["pair"],old["sample"]["decade"]


def candidates(model):
    ctx.prec = 80
    anchor = acb.zeta_zero(36).imag
    distances = {}
    for h,z in enumerate(acb.zeta_zeros(9001,1000),9001):
        u,v = model["phases"](z.imag-anchor).values()
        distances[h] = abs(u+1).max(abs(v+1))
    ordered = sorted(distances,key=lambda h:float(distances[h].mid()))
    assert max(distances[h].upper() for h in ordered[:5])<min(distances[h].lower() for h in ordered[5:])
    assert sorted(ordered[:5])==[9009,9133,9664,9806,9931]
    return ordered[:5]


def verify():
    charged = pair["charged"]
    model = charged["equal"]["shell"]()[0]
    selected = candidates(model)
    ctx.prec = 384
    terms,coeff = quartic["fit"]()
    ref = model["phases"](acb.zeta_zero(35).imag)
    ref_logs = charged["phase_spectra"](model,ref,radius_text="1e-12")
    for h in sorted(selected):
        current = model["phases"](acb.zeta_zero(h).imag)
        logs = charged["phase_spectra"](model,current,radius_text="1e-12")
        tables = [a+12*b for a,b in zip(ref_logs,logs)]
        center = ("-.4185542352","28.487846637")
        box = pair["branches"]["root_box"](tables,*center,117) if h==9931 else None
        _,inside = decade["classify"](tables,box)
        assert bool(inside)==(h==9931)
        print(h,"高能参数窗内的规范根数",int(bool(inside)),flush=True)
        if h!=9931:
            continue
        w,parts = pair["matched_phase_row"](model,ref,current,ref_logs,logs,center,refine=True)
        forcing,_ = source["ball"]["radial_force_and_slope"](parts)
        _,system,rhs = nonic["fit_system"]()
        ctx.prec = 768
        moment = source["phase_inverse_moment"](model,current,-4,6)
        gram = poly["phase_gram_matrix"](model,current,moment,nonic["nodes"])
        row = arb_mat([[x] for x in poly["responses"](gram,nonic["coefficients"])])
        linear = system.transpose().solve(row)
        raw = 25*(linear.transpose()*rhs)[0,0]/((1+5*w)**16*forcing**2)
        gain = (arb_mat([quartic["readout"](h,terms)])*coeff)[0,0]
        speed = (gain*raw).sqrt()
        assert arb(".92415")<raw.sqrt()<arb(".92417") and arb(".9306")<gain<arb(".9308")
        assert arb(".8914")<speed<arb(".8916")<raw.sqrt()<1
        assert arb("2.355e15")<1000*box[1].exp()<arb("2.357e15")
        print(h,"能标 GeV",(1000*box[1].exp()).str(9),"未修正速度比",raw.sqrt().str(9),
              "冻结倍率",gain.str(9),"修正后速度比",speed.str(9),flush=True)


if __name__ == "__main__":
    verify()
