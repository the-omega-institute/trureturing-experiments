"""Independent complete-rational checks of weighted left-cusp lower bounds.

Python >=3.12, python-flint >=0.8.0. These finite evaluations support the
written cusp argument; they do not establish its all-real analytic supplier.
"""
import json
import sys
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

from flint import arb, ctx


assert sys.version_info >= (3, 12)
ctx.prec = 180
PI = arb.pi()
B0 = arb(97) / 32
C = 7 * PI**2 / 162
KAPPA = (2 * PI).log() - arb.const_euler()
assertions = 0


def check(condition):
    global assertions
    assert condition
    assertions += 1


def ball(x):
    return arb(x.numerator) / x.denominator


@lru_cache(None)
def source(x):
    """Full rational residue sums for Phi and its normalized primitive P."""
    x %= 1
    p, q = x.numerator, x.denominator
    phi_sum, primitive_sum = arb(0), arb(0)
    for j in range(1, q):
        z = ball(F((p * j) % q, q))
        angle = PI * j / q
        sin, cos = angle.sin(), angle.cos()
        csc2 = 1 / sin**2
        phi_sum += (z**2 - z + arb(1) / 6) * csc2
        primitive_sum += (z**3 - arb(3) * z**2 / 2 + z / 2) * cos / sin * csc2
    phi = PI**2 / (36 * q*q) + PI**2 * phi_sum / (2 * q*q)
    primitive = PI**3 * primitive_sum / (6 * q**3)
    return phi, primitive


def coefficient(p, q):
    cot_sum = arb(0)
    for j in range(1, q):
        angle = PI * j / q
        cot_sum += ball(F((p * j) % q, q)) * angle.cos() / angle.sin()
    return (PI * cot_sum + 2 * arb(q).log() + KAPPA - 1) / q


def run():
    examples, cases = [], 0
    for r in (F(1, 2), F(2, 5), F(3, 5), F(1, 7)):
        p, q = r.numerator, r.denominator
        aminus = coefficient((-p) % q, q)
        phir, pr = source(r)
        phineg, pneg = source(-r)
        check(phir.overlaps(phineg))
        check(pr.overlaps(-pneg))
        for k in (32, 64, 128, 256):
            h = F(1, q*k)
            hh = ball(h)
            anchor_lower = (
                (1 / hh).log() / q - aminus
                - (1 - (-B0 * hh).exp()) / q + hh / 2
                - C * q**3 * hh**2 * (1 + B0 * hh) * (1 + B0 * hh / 4)
            )
            # The sharper nonanchor remainder uses L[1]=1 before estimating:
            # 8h^3 + mu*h^3 + int Bm*(2h-t)^3
            # = 9h^3 + int Bm*((2h-t)^3-h^3)
            # <= 9h^3 + (11/4)*B0*h^4.
            nonanchor_lower = (
                ((1 / (2 * hh)).log() - 1) / q - aminus + hh
                - C * q**3 * hh**2 * (9 + arb(11) * B0 * hh / 4) * (1 + B0 * hh)
            )
            # Independently check the polynomial kernel integral exactly.
            kernel_integral = ((2*h)**4 - h**4) / 4 - h**4
            check(kernel_integral == F(11, 4) * h**4)
            for b in (F(0), F(1, 4), F(1), F(2)):
                bb = ball(b)
                # m(t)=1-b*t has genuine variable B(t)=b/(1-b*t).
                check(bb / (1 - bb*hh) < B0)
                m0 = hh - bb*hh**2 / 2
                for geometry, u, v, lower in (
                    ('r-h,r', r-h, r, anchor_lower),
                    ('r-2h,r-h', r-2*h, r-h, nonanchor_lower),
                ):
                    phiu, pu = source(u)
                    phiv, pv = source(v)
                    weighted = ((1-bb*hh)*phiv - phiu + bb*(pv-pu)) / m0
                    check(weighted > lower)
                    if geometry == 'r-h,r':
                        leading = (1 / hh).log() / q - aminus
                        check(abs(weighted-leading) < hh + 2*B0*hh/q + 3*C*q**3*hh**2)
                    cases += 1
                    if k == 256 and b in (F(0), F(2)):
                        examples.append({
                            'anchor': str(r), 'h': str(h), 'b': str(b),
                            'geometry': geometry,
                            'weighted_secant': str(weighted),
                            'certified_lower_bound': str(lower),
                        })
    result = {
        'status': 'supporting-checks-passed',
        'precision_bits': ctx.prec,
        'supporting_assertions': assertions,
        'weighted_cases': cases,
        'complete_rational_source_values': source.cache_info().currsize,
        'source_evaluation': 'full finite Phi and P rational residue formulas',
        'weights': 'm(t)=1-b*t; B(t)=b/(1-b*t); b=0,1/4,1,2',
        'bound_scope': 'all-real theorem requires the classical complete rational cusp supplier',
        'examples': examples,
    }
    output = Path(__file__).with_suffix('.json')
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: value for key, value in result.items() if key != 'examples'}))


if __name__ == '__main__':
    run()
