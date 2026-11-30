"""四步荷一闭路的完整复输运相同时，九次源在连续规范根上的检验。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

nonic = run_path(str(Path(__file__).with_name("ch39-eight-local-polynomial-order.py")))
poly,source = nonic["poly"],nonic["source"]
pair = source["pair"]


def verify():
    model, system, rhs = nonic["fit_system"]()
    charged = pair["charged"]
    reference = model["phases"](acb.zeta_zero(35).imag)
    base = model["phases"](acb.zeta_zero(36).imag)
    ref = charged["phase_spectra"](model,reference,radius_text="1e-12")
    values = []
    for k,center in ((100,("-.4139256086","28.43324167")),(-50,("-.4461345784","28.80313451"))):
        u = acb(k,1)/acb(k,-1)
        current = {724:base[724]*u,804:base[804]*u**2}
        logs = charged["phase_spectra"](model,current,radius_text="1e-12")
        w, parts = pair["matched_phase_row"](model,reference,current,ref,logs,center,refine=True)
        q = pair["q"]
        assert q("-.45") < w < q("-.40")
        _,ell = pair["branches"]["root_box"]([a+12*b for a,b in zip(ref,logs)],*center,117)
        assert q("1e15") < 1000*ell.exp() < q("1e16")
        force,_ = source["ball"]["radial_force_and_slope"](parts)
        moment = source["phase_inverse_moment"](model,current,-4,6)
        gram = poly["phase_gram_matrix"](model,current,moment,nonic["nodes"])
        row = arb_mat([[v] for v in poly["responses"](gram,nonic["coefficients"])])
        linear = system.transpose().solve(row)
        ratio = 25*(linear.transpose()*rhs)[0,0]/((1+5*w)**16*force**2)
        values.append(ratio)
        print(k,"原九次源的平方速度比",ratio.str(12),flush=True)
    low,high = sorted(values,key=lambda v:v.mid())
    assert arb(".99834") < low < arb(".99835") and arb("1.06297") < high < arb("1.06299")
    assert arb(".03135") < (high-low)/(high+low) < arb(".03137")
    print("两个连续输入的共同倍率最小误差",((high-low)/(high+low)).str(9),flush=True)


if __name__ == "__main__":
    verify()
