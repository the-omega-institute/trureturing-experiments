"""Independent interval checks of incremental Bernoulli Laplace refinement.

Written-mathematics support, not Lean verification. Python >=3.12 and flint.
"""
from collections import Counter
from fractions import Fraction as Q
import hashlib
import importlib.util
import json
from math import floor, gcd
from pathlib import Path
import sys
import time

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
COUNTS = Counter()


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bern(x, degree):
    z = x-floor(x)
    return z*z-z+Q(1, 6) if degree == 2 else z**3-Q(3, 2)*z*z+z/2


def f_direct(x, a, cutoff, t):
    return t**3/2*sum((ab(n*bern(n*x, 2)-a*bern(n*x, 3)/3)*(-n*t).exp()
                           for n in range(1, cutoff+1)), arb(0))


def omission_bound(cutoff, h, seam):
    t = (seam*h).exp()
    k = cutoff+1
    ck(k*t >= 3, 'decreasing_grid_majorant_domain')
    return arb(5)/48*(-k*t).exp()/(-(-t).expm1())*(t*t+2*t/k+arb(2)/k**2)


def direct_checks():
    """Compare direct grids and independent explicit coefficient sums."""
    ctx.prec = 384
    fixtures = []
    for S in range(2, 10):
        for A in range(1, S):
            if gcd(A, S) == 1:
                fixtures.append(Q(A, S))
    for x in fixtures:
        for a in (Q(-1), Q(0), Q(1)):
            for n in range(1, 24):
                actual = abs(n*bern(n*x, 2)-a*bern(n*x, 3)/3)
                ck(actual <= Q(5*n, 24), 'exact_coefficient_majorant')
            # Include seam at the old right edge and a strictly interior seam.
            for old, new, h, M, Mp, R, Rp, seam in (
                (3, 9, Q(1, 3), 3, 5, 3, 5, 1),
                (7, 15, Q(1, 4), 4, 7, 4, 6, -2),
                (2, 8, Q(1, 2), 2, 5, 3, 7, 3),
            ):
                hb = ab(h)
                vals = {}
                for j in range(-Mp, Rp+1):
                    t = (j*hb).exp()
                    vals[j] = (f_direct(x, a, old, t), f_direct(x, a, new, t))
                qold = hb*sum((vals[j][0] for j in range(-M, R+1)), arb(0))
                qnew = hb*sum((vals[j][1] for j in range(-Mp, Rp+1)), arb(0))
                adjusted = qold+hb*(
                    sum((vals[j][1] for j in range(-Mp, -M)), arb(0))
                    +sum((vals[j][1]-vals[j][0] for j in range(-M, seam+1)), arb(0))
                    +sum((vals[j][0] for j in range(R+1, Rp+1)), arb(0)))
                residual = hb*sum((vals[j][1]-vals[j][0] for j in range(seam+1, Rp+1)), arb(0))
                ck((qnew-adjusted).overlaps(residual), 'direct_incremental_grid_identity')
                bound = omission_bound(old, hb, seam)
                ck(abs(qnew-adjusted) < bound, 'direct_omitted_overlap_bound')
                # Check the integral for each retained frequency, not just the sum.
                T = (seam*hb).exp()
                for n in range(old+1, new+1):
                    sample = hb*sum((((j*hb).exp()**3*(-n*(j*hb).exp()).exp())
                                     for j in range(seam+1, Rp+1)), arb(0))
                    integral = (-n*T).exp()*(T*T/n+2*T/n**2+arb(2)/n**3)
                    ck(sample <= integral, 'direct_positive_grid_integral_comparison')
    return len(fixtures)


def discrepancy(x, B):
    """Independent upward dyadic shifted-block bound; no imported budget code."""
    p0, p1, q0, q1 = 1, 0, 0, 1
    num, den = x.numerator, x.denominator
    rows = []
    index = 0
    while num:
        digit, rem = divmod(den, num)
        p2, q2 = digit*p1+p0, digit*q1+q0
        rows.append((index, digit, q1, q2))
        num, den = rem, num
        p0, p1, q0, q1 = p1, p2, q1, q2
        index += 1
        if q2 > B:
            break
    ck(rows[-1][3] > B, 'strict_first_denominator_crossing')
    scale = 2**160
    def up(z):
        return Q(-((-z.numerator*scale)//z.denominator), scale)
    c2, c3 = up(Q(B, 6*x.denominator*x.denominator)), Q(0)
    for i, digit, q, nextq in rows:
        cap = min(digit-(i == 0), B//q)
        c2 += cap*up(Q(1, 6*q)+Q(q*q//4, q*nextq))
        c3 += cap*up(Q(1, 8*q*q)+Q(q*q//4, 2*q*nextq))
    return c2, c3, len(rows)


def actual_checks():
    ctx.prec = 3072
    inp_path = ROOT/'r519/input.json'
    inp, old = read(inp_path), read(ROOT/'r519/source704.json')
    ck(sha(inp_path) == old['input_sha256'] ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'pinned_original_source_input')
    x = Q(int(inp['A']), int(inp['S']))
    a = Q(int(inp['a_num']), int(inp['a_den']))
    K, Kp, M, Mp, R, Rp, seam = 2**367, 2**400, 22804, 24600, 562, 580, -22300
    h = arb(1)/90
    ck((old['K_bits'], old['left'], old['right']) == (367, M, R),
       'stored_finite_grid_parameters')
    ck(abs(a) <= 1 and -Mp < -M < seam < R < Rp,
       'incremental_domains_and_coefficient_range')
    bound = omission_bound(K, h, seam)
    ck(bound < arb('1e-350'), 'actual_omitted_overlap_tiny')
    B = 2**416
    ck(Kp < B < x.denominator, 'new_source_cutoff_and_global_split')
    c2k, c3k, jk = discrepancy(x, Kp)
    c2b, c3b, jb = discrepancy(x, B)
    c2g, c3g, jg = discrepancy(x, x.denominator-1)
    mu = Q(1, 6*x.denominator*x.denominator)
    small = (-Mp*h).exp()
    left = ab(mu)*small/2+ab(c2k)*small**2/(2*arb(1).exp())+abs(ab(a))*ab(c3k)*small**3/18
    source = ab(mu)/Kp+ab(c2b)/(Kp+1)**2+ab(c2g)/(B+1)**2+abs(ab(a))/3*(ab(c3b)/(Kp+1)**3+ab(c3g)/(B+1)**3)
    T = (Rp*h).exp()
    right = arb(5)/48*(-T).exp()/(-(-T).expm1())*(T*T+2*T+2)
    disc = arb(5)/((2*arb.pi()**2/(3*h)).exp()-1)
    saved_radius = arb(old['approximation']).rad()
    analytic = left+source+right+disc+bound
    ck(analytic < arb('1e-235'), 'new_complete_analytic_budget')
    ck(saved_radius > analytic, 'stored_serialization_radius_remains_dominant')
    spec = importlib.util.spec_from_file_location('prior_flattened', ROOT/'r501/flattened_laplace.py')
    flat = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(flat)
    timings = []
    for cutoff in (K, Kp):
        ev = flat.Evaluator(cutoff+1, x.numerator, x.denominator)
        for j in (-24600, -23000, -22804, -22300, 563, 580):
            t = (j*h).exp()
            start = time.perf_counter()
            found, alternate = ev.flattened(t), ev.nested(t)
            for component, other in zip(found, alternate):
                ck(component.overlaps(other), 'actual_large_input_independent_recurrence_overlap')
            F, G = t**3/2*flat.extract(found, ab(a)), t**3/2*flat.extract(alternate, ab(a))
            ck(F.overlaps(G), 'actual_large_input_Bernoulli_extraction_overlap')
            timings.append({'K_bits':cutoff.bit_length()-1, 'j':j,
                            'f':F.str(65), 'seconds':time.perf_counter()-start})
    return {'omitted_overlap_bound':bound.str(75), 'left_radius':left.str(75),
            'source_radius':source.str(75), 'right_radius':right.str(75),
            'discretization_radius':disc.str(75), 'new_complete_analytic_radius':analytic.str(75),
            'saved_finite_approximation_radius':saved_radius.str(75),
            'discrepancy_crossings':[jk, jb, jg],
            'source_discrepancy_C2':[str(c2k),str(c2b),str(c2g)],
            'actual_node_comparisons':timings}


if __name__ == '__main__':
    start = time.perf_counter()
    fixtures = direct_checks()
    actual = actual_checks()
    result = {'scope':'independent supporting exact/direct interval checks; not Lean verification',
              'source_sha256':sha(Path(__file__)), 'prior_source_sha256':sha(ROOT/'r519/source704.json'),
              'rational_fixtures':fixtures, 'assertions':dict(COUNTS),
              'assertion_total':sum(COUNTS.values()), 'actual':actual,
              'seconds':time.perf_counter()-start, 'Lean_verification_claimed':False}
    (HERE/'independent_increment.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)
