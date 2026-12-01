"""Enclose the two weights isolated by eight noisy optimized collision scores."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction

from flint import arb, arb_series, acb, ctx


def certify(replay_directory):
    ctx.prec, ctx.cap = 192, 3
    xi = run_path(str(replay_directory / "ch39-six-of-seven-arrival-times.py"))["xi"]
    series = xi(arb_series([arb(1)/2, 1], prec=3))
    normalization = series[2] / series[0]
    weights = [1/(normalization * root.imag**2) for root in acb.zeta_zeros(1,6)]
    numerators = (16,17,18,19,24,25,26,27)
    thresholds = [arb(n)/512 for n in numerators]
    assert weights[-1] < thresholds[0]
    scores = [sum((w * (w-t) for w in weights if w > t), arb(0)) for t in thresholds]
    assert all(w>t or w<t for w in weights for t in thresholds)
    scale = 10**13
    centers = [int((v*scale+arb(1)/2).floor().unique_fmpz()) for v in scores]
    published = [503851794210, 494664056374, 485476318537, 476288580700,
                 433188467763, 425693235897, 418198004031, 410702772166]
    assert centers == published
    print("score numerators over 10^13:", centers)
    measured = [arb(k)/scale for k in centers]
    uncertainty = arb(1)/10**10
    assert all(abs(v-m) < uncertainty for v,m in zip(scores,measured,strict=True))
    possible = [m+arb(0,uncertainty) for m in measured]
    for start in (0,4):
        a,b,c,d = possible[start:start+4]
        assert a+d-b-c < thresholds[start+1]/512
    def linear_part(k):
        mass = 512*(possible[k]-possible[k+1])
        intercept = (numerators[k+1]*possible[k]-numerators[k]*possible[k+1])
        return mass, intercept
    left_mass,left_intercept = linear_part(1)
    right_mass,right_intercept = linear_part(5)
    cutoff = thresholds[6]
    heavy_count_lower = right_mass**2 / right_intercept
    four_group_bound = (right_mass - 3 * cutoff)**2 + 3 * cutoff**2
    assert heavy_count_lower > arb("2.40213")
    assert four_group_bound < arb(".061287824") < right_intercept
    print("heavy count lower bound, four-group square bound, observed square sum:",
          heavy_count_lower.lower().str(14), four_group_bound.upper().str(14),
          right_intercept.lower().str(14))
    m = left_mass-right_mass
    q = left_intercept-right_intercept
    lo,hi = thresholds[2],thresholds[5]
    minimum = m*m/q
    maximum = ((lo+hi)*m-q)/(lo*hi)
    print("count lower and upper:", minimum.str(12),maximum.str(12))
    assert minimum > arb("1.98") and maximum < arb("2.05")
    delta=(2*q-m*m).sqrt()
    heavier,lighter=(m+delta)/2,(m-delta)/2
    print("weight enclosure endpoints:",
          [(x.lower().str(14), x.upper().str(14)) for x in (heavier, lighter)])
    for ball,i,lb,ub in ((heavier,3,'.046752','.046760'),(lighter,4,'.039896','.039905')):
        assert ball>arb(lb) and ball<arb(ub) and ball.contains(weights[i])
    for group in ((20,23,23),(21,21,24)):
        assert sum(group)==66 and sum(i*i for i in group)==1458
    def exact_row(group):
        law=[Fraction(i,512) for i in (*group,446)]
        return [sum(x*max(x-Fraction(n,512),0) for x in law) for n in numerators]
    assert exact_row((20,23,23))==exact_row((21,21,24))


if __name__=="__main__":
    import sys
    certify(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent)
