"""第8001至9000枚预先登记的正负双钟近返回：固定的27阶RH平滑源。"""
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx

here = Path(__file__).parent
joint = run_path(str(here/"ch39-smoothed-prime-common-source.py"))
gw = joint["gw"]
returns = gw["returns"]
nonic, poly, source = returns["nonic"],returns["poly"],returns["source"]
centers = {8359:("-.4206680640","28.51197158"),8622:("-.4150806984","28.44498829")}


def verify():
    plus = {8228,8367,8876,8630,8753}
    minus = {8621,8622,8236,8885,8359}
    returns["sample"]["classify_signed_sample"](8001,9000,plus,{},sign=1)
    returns["sample"]["classify_signed_sample"](8001,9000,minus,centers,sign=-1)
    bands,vectors,training,targets = joint["fit_system"]()
    model,system,rhs = nonic["fit_system"]()
    for h,(w,parts) in zip(centers,source["pair"]["matched_rows"](tuple(centers),refine=True,radius_text="1e-12")):
        ctx.prec = 768
        force,_ = source["ball"]["radial_force_and_slope"](parts)
        moment = source["inverse_moment"](model,h,-4,6)
        gram = poly["gram_matrix"](model,h,moment,nonic["nodes"])
        row = arb_mat([[v] for v in poly["responses"](gram,nonic["coefficients"])])
        linear = system.transpose().solve(row)
        raw = 25*(linear.transpose()*rhs)[0,0]/((1+5*w)**16*force**2)
        ctx.prec = 160
        table,primes = gw["moments"](h,bands)
        factors = []
        for coeffs in (table,primes):
            G = gw["toeplitz"](coeffs,27)
            row = arb_mat([[(v.conjugate().transpose()*G*v)[0,0].real] for v in vectors])
            functional = training.transpose().solve(row)
            factors.append((functional.transpose()*targets)[0,0])
        multiplier,prime_part = factors
        speed = (raw*multiplier).sqrt()
        expected = {8359:(".96987",".96989",".02536",".02540"),
                    8622:(".93936",".93938","-.03925","-.03921")}[h]
        lo,hi,pmin,pmax = map(arb,expected)
        assert lo < speed < hi and pmin < prime_part < pmax and raw.sqrt() < speed < 1
        print(h,"未修正速度比、平滑倍率、其中素数项及最终速度比",
              raw.sqrt().str(9),multiplier.str(9),prime_part.str(9),speed.str(9),flush=True)


if __name__ == "__main__":
    verify()
