"""Enclose the sixth all-hit difference over the complete inverse-square zero spectrum."""
from pathlib import Path
from runpy import run_path
import sys
from flint import arb, arb_series, ctx

def verify(replay):
    ctx.prec,ctx.cap=192,3
    xi=run_path(str(replay/"ch39-six-of-seven-arrival-times.py"))["xi"]
    t=arb_series([arb(1)/2,1],prec=3)
    centre=xi(t);A=(centre[0]/centre[2]).sqrt()
    def radial(k):
        shifted=xi(t+A/k)
        return 1-k*A*shifted[1]/(2*shifted[0])
    signed_mark=(2*radial(2)-3*radial(6)+radial(10))/4096
    gap=-arb(130977)/1953125*signed_mark/2
    print("signed mark",signed_mark,"true direct minus paired sixth-hit probability",gap)
    assert arb("-2.320221e-7")<gap<arb("-2.320220e-7")
    return gap

if __name__=="__main__":
    verify(Path(sys.argv[1]))
