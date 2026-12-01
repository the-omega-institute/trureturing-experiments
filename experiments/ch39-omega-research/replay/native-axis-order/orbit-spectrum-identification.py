"""Finite mismatch beyond two equal even orbit harmonics and exact xi anchors."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path
import sys


def verify(replay):
    from flint import arb, arb_series, ctx

    rates = [1, 2, 3, 4]
    masses = [Fraction(-1547, 4832), Fraction(119, 151),
              Fraction(-3285, 4832), Fraction(32, 151)]
    assert sum(m for m in masses if m > 0)==1 and sum(masses)==0
    def gap(n):
        return sum(w*Fraction(x*x, x*x+4*n*n) for x, w in zip(rates, masses, strict=True))
    assert gap(2)==gap(4)==0 and gap(6)>0
    ctx.prec, ctx.cap = 192, 3
    xi = run_path(str(replay/"ch39-six-of-seven-arrival-times.py"))["xi"]
    z = arb_series([arb(1)/2,1],prec=3)
    center = xi(z)
    rate = (center[0]/center[2]).sqrt()
    intervals = [("0.0167120888077197122", "0.0167120888077197123"),
                 ("0.0043069251429411370", "0.0043069251429411371"),
                 ("0.0019252632508089228", "0.0019252632508089229"),
                 ("0.0010851610868597582", "0.0010851610868597583")]
    for n, (lo, hi) in enumerate(intervals,1):
        shifted = xi(z+rate/(2*n))
        direct = 1-n*rate*shifted[1]/shifted[0]
        assert arb(lo)<direct<arb(hi)
        print("direct harmonic",n,direct.str(26))
    print("two rates versus two rates: even harmonic 2 and 4 gaps zero, 6 gap",gap(6))


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
