"""在接近第36枚双钟同时变号的三个实际正零点上，检验已固定的四次和九次源。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

here = Path(__file__).parent
nonic = run_path(str(here/"ch39-eight-local-polynomial-order.py"))
sample = run_path(str(here/"ch39-five-vacuum-held-out.py"))
poly, source = nonic["poly"], nonic["source"]
centers = {5457:("-.4091570381","28.36991983"), 6447:("-.4399724443","28.73382987"),
           7975:("-.4147667963","28.44110021")}
expected_ratios = {5457:(".913683",".913603"), 6447:(".948182",".948647"),
                   7975:(".918933",".918832")}


def verify():
    selected = {5457,7975,6447,7593,6328}
    sample["classify_signed_sample"](5001,8000,selected,centers,sign=-1)
    model, small, rhs4 = poly["fit_system"]()
    _, large, rhs9 = nonic["fit_system"]()
    lift = run_path(str(here/"ch39-even-charge-lifts.py"))
    edges = {(i,j):(d,u) for i,j,d,u in model["edges"]}
    for h in (*poly["coherence"]["heights"],4725,3539,*centers):
        phases = model["phases"](acb.zeta_zero(h).imag)
        sign = -1 if h in centers else 1
        assert sign*lift["triangle"](edges,phases,(0,6,7)) > arb(".98")
    table = {}
    for h, (w, parts) in zip(centers,source["pair"]["matched_rows"](tuple(centers),refine=True,radius_text="1e-12")):
        ctx.prec = 768
        force, _ = source["ball"]["radial_force_and_slope"](parts)
        moment = source["inverse_moment"](model,h,-4,6)
        gram = poly["gram_matrix"](model,h,moment,nonic["nodes"])
        ratios = []
        for system, rhs, coeffs in ((small,rhs4,poly["coefficients"]), (large,rhs9,nonic["coefficients"])):
            k = len(coeffs[0])+1
            block = arb_mat([[gram[i,j] for j in range(k)] for i in range(k)])
            row = arb_mat([[v] for v in poly["responses"](block,coeffs)])
            linear = system.transpose().solve(row)
            speed = (25*(linear.transpose()*rhs)[0,0]/(1+5*w)**16).sqrt()
            ratios.append(speed/force)
        assert all(abs(r-arb(v)) < arb(".000001") for r,v in zip(ratios,expected_ratios[h]))
        table[h] = ratios
        print(h, "所需谱力及两个已固定源的速度比", force.str(9),[r.str(9) for r in ratios],flush=True)
    for j, (lo,hi) in enumerate(((".037045",".037047"),(".037621",".037624"))):
        a,b,c = (table[h][j]**2 for h in (5457,7975,6447))
        assert a < b < c and arb(lo) < (c-a)/(c+a) < arb(hi)


if __name__ == "__main__":
    verify()
