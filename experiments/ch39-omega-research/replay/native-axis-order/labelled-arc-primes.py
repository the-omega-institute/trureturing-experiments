"""Six-prime probability of a labelled integer guard separating the two orders at exact native scale."""

from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, arb_series, ctx


def verify(replay):
    primes = (2, 3, 5, 7, 11, 13)
    supports = ({5}, {13}, {5,13})
    rates = {}
    for word in product((False,True),repeat=6):
        present = {p for p, active in zip(primes,word) if active}
        common = Fraction(1,4 if 2 in present else 1) * prod(Fraction(1,p**4) for p in present if p!=2)
        rates[word] = tuple(2*common*(prod(p*p for p in present & support)-1) for support in supports)
    ctx.prec, ctx.cap = 144, 3
    xi = run_path(str(replay/'ch39-six-of-seven-arrival-times.py'))['xi']
    center = xi(arb_series([arb(1)/2,1],prec=3))
    scale = center[0]/center[2]
    logs = [arb(p).log() for p in primes]
    means, mass = [arb(0) for _ in supports], arb(0)
    for zero in acb.zeta_zeros(1,1500):
        height = zero.imag
        signs = [(height*logp).cos() for logp in logs]
        assert all(x>0 or x<0 for x in signs)
        row = rates[tuple(x>0 for x in signs)]
        weight = scale/(height*height)
        mass += weight
        for i, rate in enumerate(row):
            means[i] += weight*rate.numerator/rate.denominator
    bounds = [("0.0047820","0.0065853"),("0.0028328","0.0031091"),("0.0076236","0.0094268")]
    for i,(lo,hi) in enumerate(bounds):
        max_rate = max(row[i] for row in rates.values())
        result = means[i] + arb(0).union((1-mass)*max_rate.numerator/max_rate.denominator)
        assert arb(lo)<result<arb(hi)
        print(supports[i], result.lower().str(12), result.upper().str(12))


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
