"""在第 4001 至 5000 枚的事前登记样本上检验固定四次制备。"""
from pathlib import Path
from runpy import run_path

from flint import arb_mat

here = Path(__file__).parent
poly = run_path(str(here/"ch39-four-resolvent-local-polynomial.py"))
sample = run_path(str(here/"ch39-five-vacuum-held-out.py"))


def held_out():
    selected = {4368,4611,4970,4725,4127,4240,4255,4855,4726,4015}
    sample["classify_sample"](4001,5000,selected,4725,("-.4057631815","28.32904687"))
    source = poly["source"]
    model, system, rhs = poly["fit_system"]()
    (w, parts), = source["pair"]["matched_rows"]((4725,), refine=True, radius_text="1e-12")
    force, _ = source["ball"]["radial_force_and_slope"](parts)
    moment = source["inverse_moment"](model,4725,-4,6)
    gram = poly["gram_matrix"](model,4725,moment)
    functional = system.transpose().solve(arb_mat([[r] for r in poly["responses"](gram)]))
    speed = (25*(functional.transpose()*rhs)[0,0]/(1+5*w)**16).sqrt()
    print("第4725枚的固定速度、所需谱力与残差", speed.str(8),force.str(8),(speed-force).str(8),flush=True)
    q = source["pair"]["q"]
    assert q("-1.10258e-5") < speed-force < q("-1.10255e-5")
    return speed-force


if __name__ == "__main__":
    held_out()
