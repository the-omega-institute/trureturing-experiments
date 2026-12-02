"""Certify the two phase responses and their uniform neighborhoods in the four windows."""
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
COVER = run_path(str(HERE/"ch39-critical-prime-share.py"))


def certify():
    ctx.prec, ctx.threads = 192, 1
    clock=COVER["BASE"]
    check=clock["require"]
    rows=[]
    for index,(left,right) in enumerate(clock["WINDOWS"]):
        d=(arb(left)/clock["D"]).union(arb(right)/clock["D"])
        sign=1 if left>0 else -1
        data=COVER["parameters"](d)
        def response(phase):
            vals=COVER["linear_data"](phase,data)
            weights=[m*v.exp() for m,v in zip(COVER["MULT"],vals[:3])]
            return sum(w*v for w,v in zip(weights,vals[3:]))/sum(weights)
        gap=response(acb(0,-sign))-response(acb(1))
        # The directional derivative of a Gibbs expectation is the mean derivative
        # plus a covariance. Both random factors are bounded by their phase arms.
        lip=abs(data[1])*(1+abs(data[0]))
        residual=gap/2-lip/128
        check(gap>arb("0.06") and lip<2 and residual>arb("0.014"),
              "phase sensitivity gap insufficient")
        rows.append([index,gap.str(14),lip.str(14),residual.str(14)])
    return {"window_gap_lipschitz_residual":rows,"phase_half_arc_radians":"1/128"}


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
