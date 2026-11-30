"""预先固定的第 3001–4000 枚双钟样本上，检验四次传播与原十二站源。"""
from pathlib import Path
from runpy import run_path

here = Path(__file__).parent
source = run_path(str(here/"ch39-four-resolvent-site-source.py"))
sample = run_path(str(here/"ch39-five-vacuum-held-out.py"))


def verify():
    selected = {3540,3776,3539,3197,3074,3888,3650,3196,3305,3430}
    sample["classify_sample"](3001,4000,selected,3539,("-.400407363","28.25728634"))
    model,inverse,products,weights = source["fit"]()
    (w,parts), = source["pair"]["matched_rows"]((3539,),refine=True,radius_text="1e-12")
    force,slope = source["ball"]["radial_force_and_slope"](parts)
    full = source["inverse_moment"](model,3539,-4,6)
    n = inverse.nrows()
    block = source["acb_mat"]([[full[i,j] for j in range(n)] for i in range(n)])
    product = block*inverse
    moment = sum(t*(product*P).trace().real for t,P in zip(weights.entries(),products))
    speed = (25*moment/(1+5*w)**16).sqrt()
    residual = speed-force
    print("第3539枚固定源的速度、所需谱力与残差",speed.str(9),force.str(9),residual.str(9),flush=True)
    q = source["pair"]["q"]
    assert q(".0997514")<residual<q(".0997515")


if __name__=="__main__":
    verify()
