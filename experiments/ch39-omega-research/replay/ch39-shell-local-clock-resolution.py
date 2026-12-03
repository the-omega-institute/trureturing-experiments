"""Finite-error resolution for the difference clock with an uncertain first clock."""
from argparse import ArgumentParser
from decimal import Decimal
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path
import json
from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
native = run_path(str(HERE / "ch39-shell-clock-transfer-map.py"))
ordinal = 2852211511
sites = (0, 6, 9, 11, 14)


def ball(q):
    return arb(q.numerator) / q.denominator


def reference(source):
    record = json.loads(source.read_bytes())["actual_zeros"][str(ordinal)]["arithmetic"]
    lo, hi = [arb(str(m)) * arb(2)**e for m, e in record["height_dyadics"]]
    h = lo.union(hi)
    angle = lambda k: (1-arb(k)/1734).acos()
    u = h*(angle(724)-angle(244))/(2*arb.pi())
    d = h*(angle(724)-angle(804))/(2*arb.pi())
    u -= u.floor().unique_fmpz()
    d -= (d+ball(Fraction(1, 2))).floor().unique_fmpz()
    return u, d


def derivatives(coefficients, first, other, difference):
    # first = exp(i tau u), other = exp(i tau (u-d)), difference = exp(i tau d).
    factor = -4*arb.pi()
    rows = {}
    for i in sites:
        c1, c2, c3 = coefficients[i]
        v = c2*other
        rows[i] = (factor*(c1*first+v).imag, factor*(c3*difference-v).imag)
    return rows


def resolution_bound(left, right, phases):
    rows = derivatives(native["coefficients"](ball(left), ball(right)), *phases)
    lower = arb(0)
    for i, j in combinations(sites, 2):
        ai, bi = rows[i]
        aj, bj = rows[j]
        norm_upper = abs(ai).upper() + abs(aj).upper()
        if norm_upper > 0:
            det = abs(ai*bj-aj*bi).lower()
            if det > 0:
                lower = lower.max((det/norm_upper).lower())
    return lower


def rounded_down(x):
    # Coarsened to six significant figures before publication.
    power = Decimal(x.mid().str(10, radius=False)).adjusted()-5
    scale = ball(Fraction(10)**power)
    digits = (x/scale).lower().floor().unique_fmpz()
    assert digits is not None
    return str(Decimal(int(digits)).scaleb(power))


def certificate(source):
    ctx.prec = 160
    u, d = reference(source)
    phase_radius = Fraction(1, 100000)
    inflate = arb(0, ball(phase_radius))
    turn = 2*arb.pi()
    def phase(x):
        return acb(0, turn*x).exp()
    phases = phase(u+inflate), phase(u-d+2*inflate), phase(d+inflate)
    margin = (d-ball(Fraction("93.405e-9"))).min(ball(Fraction("93.423e-9"))-d)
    assert margin > ball(Fraction("7.76e-12"))
    rows = []
    for group in range(4):
        bounds = [resolution_bound(Fraction(k, 1000), Fraction(k+1, 1000), phases)
                  for k in range(group*5000, (group+1)*5000)]
        worst = min(bounds)
        assert worst > 0
        rows.append(dict(known_scale_closed=[5*group, 5*(group+1)],
                         lower_moment_change_per_difference_turn=rounded_down(worst),
                         sufficient_per_site_error_strictly_below=rounded_down(margin*worst/2)))
    return dict(ordinal=ordinal, five_sites=sites, local_clock_radius_turns=str(phase_radius),
                reference_difference_nanoturns=(d*10**9).str(17), equal_known_scale=True,
                scale_cell_width="1/1000", groups=rows)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--source", type=Path, default=HERE/"ch39-outer-actual-zero-exact-gauge.json")
    print(json.dumps(certificate(parser.parse_args().source), indent=2))
