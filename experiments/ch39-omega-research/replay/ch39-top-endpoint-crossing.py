"""Test whether the two physical top inputs bracket an exact crossing at every angle in a cell."""
import argparse
import json
from contextlib import redirect_stdout
from pathlib import Path
from runpy import run_path
from sys import stderr

from flint import arb, ctx

HERE = Path(__file__).resolve().parent


def certify(part, sources=HERE):
    model = run_path(str(sources/"ch39-fixed-mass-split-wilson-crossings.py"))
    ctx.prec,ctx.threads = 160,1
    require,ball = (model[k] for k in ("require","ball"))
    with redirect_stdout(stderr):
        make = model["setup"]()
    # s in nanoturns. Thirty adjacent 0.0002-wide boxes in the central part.
    left = 223250+20*(part-1)
    s = (arb(left)/100000).union(arb(left+20)/100000)
    low,high = ball("26.6240"),ball("26.6252")
    c = (low+high)/2
    enclosures = []
    signs = []
    for y in ("0.8573","0.8659"):
        flow = make(s,"top")
        flow.initial_top = 2*ball(y).log()
        with redirect_stdout(stderr):
            at_low,at_center,at_high = flow.evolve((low,c,high))
        require(at_low[3]>0>at_high[3],"certified P bracket failed")
        _,_,speed = flow.tube(low,high-low,at_low)
        forcing = arb(0,flow.tail)
        dp,dr = (speed[j]+forcing for j in (3,4))
        require(dp<0,"P derivative sign")
        residual = -at_center[4]+at_center[3]*dr/dp
        signs.append(1 if residual>0 else -1 if residual<0 else 0)
        enclosures.append([residual.lower().str(16),residual.upper().str(16)])
    return dict(part=part,angle_numerator=[left,left+20],denominator_nanoturns=100000,
                top_endpoints=["0.8573","0.8659"],d12_at_d13_zero=enclosures,
                signs=signs,opposite_faces=signs[0]*signs[1]<0)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("part",type=int,choices=range(1,31))
    p.add_argument("--sources",type=Path,default=HERE)
    args=p.parse_args()
    print(json.dumps(certify(args.part,args.sources)))
