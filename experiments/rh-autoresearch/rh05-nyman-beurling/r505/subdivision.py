"""Exact corridor and logarithmic-scale checks for the complete cusp obstruction.

Python >=3.12, python-flint >=0.8.0. The classical all-real cusp and the
original graph suppliers remain written mathematical inputs, not Lean facts.
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

from flint import arb, ctx


assert sys.version_info >= (3, 12)
ctx.prec = 240
ROOT = Path(__file__).resolve().parent.parent
count = 0


def check(proposition):
    global count
    assert proposition
    count += 1


def ball(x):
    return arb(x.numerator) / x.denominator


def run():
    original_bytes = (ROOT / 'r504' / 'farey_strip.json').read_bytes()
    original = json.loads(original_bytes)
    lo, hi = (F(int(a), int(b)) for a, b in original['corridor'])
    p, q = (int(v) for v in original['mediant'])
    r = F(p, q)
    check(lo < r < hi)
    check(q == int(original['sharp_minimum_denominator']))
    B0, C = arb(97) / 32, 7 * arb.pi()**2 / 162
    check(0 < C < 1)
    check(arb(775) * C / 1024 < 1)

    # L[1]=1 removes the unnecessary second endpoint mass before bounding.
    # Integral_0^h ((2h-t)^3-h^3)dt = 11 h^4/4.
    for denominator in range(2, 90):
        h = F(1, denominator)
        kernel = ((2*h)**4 - h**4) / 4 - h**4
        check(kernel == F(11, 4) * h**4)
        for b in (F(0), F(1, 4), F(1), F(2)):
            mu = 1 - b*h
            m0 = h - b*h*h/2
            integral = b * ((2*h)**4 - h**4) / 4
            check(8*h**3 + mu*h**3 + integral == 9*h**3 + b*kernel)
            if b*h < 1:
                check(m0 >= h / (1 + b*h/(1-b*h)))

    # A_q bounds both rational linear coefficients without evaluating q terms.
    # |cot(pi*j/q)| <= q/(pi*min(j,q-j)); H_(q-1)<=1+log q.
    Dq = 2 * (1 + arb(q).log()) + (2*arb(q).log()+1)/q
    logA = arb(original['log10_Astar'])
    Astar = (logA * arb(10).log()).exp()
    S = arb(q) * (Astar + Dq) + arb(2).log() + 4
    geometry = (4 / ball(r-lo)).log()
    check(S > geometry)
    check(S > (4*arb(q)**2).log())
    check(S > (4*B0).log())
    # h=exp(-S) is kept symbolic: it is smaller than all geometric cutoffs.
    # Preserve the common Astar symbol: independent interval subtraction would
    # destroy this exact cancellation at the original 3951-digit scale.
    # (S-log(2)-2)/q-Dq-Astar = 2/q, identically.
    symbolic_margin = F(2, q)
    check(symbolic_margin > 0)
    obstruction_scale = S.log()/arb(10).log()
    previous_scale = arb(original['log10_negative_log_rotation_bound'])
    check(abs(obstruction_scale - previous_scale) < arb('1e-44'))

    # Finite model scales illustrate that the sufficient cutoff is effective;
    # they do not replace the all-real proof or instantiate original roots.
    examples = []
    for small_q in (1, 2, 5, 7, 19):
        D = 2 * (1+arb(small_q).log()) + (2*arb(small_q).log()+1)/small_q
        for threshold in (1, 10, 100, 1000):
            cutoff = small_q * (arb(threshold)+D) + arb(2).log()+4
            cutoff = max(cutoff, (4*arb(small_q)**2).log().upper(), (4*B0).log().upper())
            h = (-cutoff).exp()
            check(B0*h < arb(1)/4)
            check(h < arb(1)/(4*small_q**2))
            remainder = C*small_q**3*h**2*(9+arb(11)*B0*h/4)*(1+B0*h)
            check(remainder < arb(1)/small_q)
            lower = (cutoff-arb(2).log()-1)/small_q - D + h - remainder
            check(lower > threshold)
            examples.append({'q': small_q, 'threshold': threshold,
                             'negative_log_h': str(cutoff),
                             'certified_lower_margin': str(lower-threshold)})

    result = {
        'scope': 'supporting exact and directed arithmetic, not kernel verification',
        'input_r504_sha256': hashlib.sha256(original_bytes).hexdigest(),
        'source_evaluation_repeated': False,
        'original_height_changed': False,
        'corridor_mediant': [str(p), str(q)],
        'rational_coefficient_absolute_majorant': str(Dq),
        'log10_negative_log_symbolic_h': str(obstruction_scale),
        'log10_negative_log_original_rotation_bound': str(previous_scale),
        'h_representation': 'exp(-[q*(Astar+Dq)+log(2)+4]); not materialized',
        'supporting_assertions': count,
        'examples': examples,
        'actual_roots_acquired': False,
        'original_chart_I_containment_of_mediant_claimed': False,
    }
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'examples'}))


if __name__ == '__main__':
    run()
