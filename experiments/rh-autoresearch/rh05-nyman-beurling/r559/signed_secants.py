"""Finite signed Bernoulli secants with complete rational-source controls.

The experiments test the actual complete Phi source, never original physical
root membership. Universal category and limit claims require the written proof.
Requires Python >= 3.12 and python-flint.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import ceil, floor, gcd
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def ck(condition, label):
    assert condition, label
    COUNTS[label] += 1


def frac(x):
    return x-floor(x)


def b(x):
    y = frac(x)
    return y*y-y+Q(1, 6)


def ball(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def partial_phi(x, N):
    return sum((b(n*x)/n**2 for n in range(1, N+1)), Q(0))


def sawtooth_head(x, N):
    return sum(((2*frac(n*x)-1)/n for n in range(1, N+1)), Q(0))


def wall_corrections(x, t, N):
    plus = sum((sum((n*(x+t)-k for k in
                    range(floor(n*x)+1, floor(n*(x+t))+1)), Q(0))/n**2
                for n in range(1, N+1)), Q(0))*2/t
    minus = sum((sum((k-n*(x-t) for k in
                     range(floor(n*(x-t))+1, floor(n*x)+1)), Q(0))/n**2
                 for n in range(1, N+1)), Q(0))*2/t
    return plus, minus


@cache
def complete_phi(x):
    """Full infinite series via paired rational Hurwitz reflection."""
    x = frac(x)
    p, q = x.numerator, x.denominator
    value = arb(1)/(36*q*q)
    for j in range(1, (q-1)//2+1):
        value += ball(b(Q(p*j, q)))/(q*q*(arb.pi()*j/q).sin()**2)
    if q % 2 == 0:
        value += ball(b(Q(p, 2)))/(2*q*q)
    return arb.pi()**2*value


def drift(p, q):
    return arb.pi()/q*sum((ball(frac(Q(p*r, q))-Q(1, 2))
                          *(arb.pi()*r/q).cot()
                          for r in range(1, q)), arb(0))


def exact_controls():
    xs = [Q(-3, 2), Q(-1), Q(-1, 3), Q(0), Q(1, 7),
          Q(1, 2), Q(2, 3), Q(1), Q(7, 3)]
    steps = [Q(1, 8), Q(1, 3), Q(2, 5), Q(1, 2), Q(1), Q(7, 5)]
    for x in xs:
        for t in steps:
            for N in (0, 1, 2, 5, 11, 31):
                D = sawtooth_head(x, N)
                Rp, Rm = wall_corrections(x, t, N)
                qp = (partial_phi(x+t, N)-partial_phi(x, N))/t
                qm = (partial_phi(x, N)-partial_phi(x-t, N))/t
                ck(qp == D+N*t-Rp, 'exact_forward_all_walls')
                ck(qm == D-N*t+Rm, 'exact_backward_all_walls')
                ck(Rp >= 0 and Rm >= 0, 'nonnegative_wall_budgets')
    for t in [Q(j, 2*k) for k in range(1, 30) for j in range(1, k+1)]:
        N = ceil(1/(2*t))
        u = N*t
        ck(Q(1, 2) <= u <= 1, 'unchanged_original_cutoff_window')
        ck(u+1/(4*u) == 1+(u-Q(1, 2))**2/u,
           'exact_original_cutoff_cancellation')
        ck(u+1/(4*u) <= Q(5, 4), 'sharp_uniform_forward_budget')
        ck(u+1/(4*u) < 1+2*t*t, 'quadratic_step_forward_budget')
        ck(-u+1/(4*u) <= 0, 'backward_budget_nonpositive')
        for x in xs:
            Rp, Rm = wall_corrections(x, t, N)
            pp = 2*sum((max(Q(0), 1-(1-frac(n*x))/(n*t))/n
                        for n in range(1, N+1)), Q(0))
            pm = 2*sum((max(Q(0), 1-frac(n*x)/(n*t))/n
                        for n in range(1, N+1)), Q(0))
            ck(Rp == pp, 'one_wall_forward_formula')
            ck(Rm == pm, 'one_wall_backward_formula_with_base_wall')
    x, t, N = Q(0), Q(1, 8), 1
    D = sawtooth_head(x, N)
    qm = (partial_phi(x, N)-partial_phi(x-t, N))/t
    ck(qm == Q(7, 8) and D-N*t == -Q(9, 8),
       'omitted_base_wall_changes_backward_secant_by_two')


def complete_controls():
    tails = []
    for x in [Q(0), Q(1, 2), Q(2, 5), Q(-1, 3)]:
        for t in [Q(1, 8), Q(1, 17), Q(2, 31)]:
            N = ceil(1/(2*t))
            D = sawtooth_head(x, N)
            Rp, Rm = wall_corrections(x, t, N)
            Qp = (complete_phi(x+t)-complete_phi(x))/ball(t)
            Qm = (complete_phi(x)-complete_phi(x-t))/ball(t)
            e = Q(1)/(4*N*t)
            ck(abs(Qp-ball(D+N*t-Rp)) < ball(e),
               'complete_forward_tail_with_original_cutoff')
            ck(abs(Qm-ball(D-N*t+Rm)) < ball(e),
               'complete_backward_tail_with_original_cutoff')
            ck(Qp < ball(D+Q(5, 4)-Rp), 'complete_forward_upper_certificate')
            ck(Qm < ball(D+Rm), 'complete_backward_upper_certificate')
            tails.append({'x': str(x), 't': str(t), 'original_N': N,
                          'forward': str(Qp), 'backward': str(Qm),
                          'normalized_tail_radius': str(e)})
    # The full rational formula also has an independent grouped-Hurwitz form.
    for x in [Q(0), Q(1, 2), Q(2, 5), Q(3, 7)]:
        p, q = x.numerator, x.denominator
        hurwitz = sum((ball(b(Q(p*j, q)))*arb(2).zeta(arb(j)/q)
                       for j in range(1, q+1)), arb(0))/(q*q)
        ck(complete_phi(x).overlaps(hurwitz), 'complete_Hurwitz_normalization')
    C = (2*arb.pi()).log()-arb.const_euler()-1
    cusps = []
    for p, q in [(1, 2), (1, 3), (2, 5), (3, 7)]:
        ck(gcd(p, q) == 1, 'reduced_cusp_fixture')
        T = drift(p, q)
        beta = (C+2*arb(q).log())/q
        for k in (32, 128):
            h = Q(1, k*q*q)
            r = Q(p, q)
            L = (1/ball(h)).log()
            error = 150*q*q*ball(h)
            left = ((complete_phi(r)-complete_phi(r-h))/ball(h),
                    (complete_phi(r-h)-complete_phi(r-2*h))/ball(h))
            right = ((complete_phi(r+2*h)-complete_phi(r+h))/ball(h),
                     (complete_phi(r+h)-complete_phi(r))/ball(h))
            left_model = (L/q+T-beta, (L-2*arb(2).log())/q+T-beta)
            right_model = ((-L+2*arb(2).log())/q+T+beta, -L/q+T+beta)
            for actual, model in zip(left+right, left_model+right_model):
                ck(abs(actual-model) < error, 'four_complete_cusp_secant_errors')
            lower = (L-2*arb(2).log())/q+T-beta-error
            upper = (-L+2*arb(2).log())/q+T+beta+error
            ck(all(z > lower for z in left), 'simultaneous_positive_side_lower_bound')
            ck(all(z < upper for z in right), 'simultaneous_negative_side_upper_bound')
            cusps.append({'p': p, 'q': q, 'h': str(h),
                          'left_forward_backward': list(map(str, left)),
                          'right_forward_backward': list(map(str, right)),
                          'common_left_lower': str(lower),
                          'common_right_upper': str(upper)})
    return tails, cusps


def main():
    exact_controls()
    tails, cusps = complete_controls()
    result = {
        'assertions': sum(COUNTS.values()), 'by_label': dict(COUNTS),
        'precision_bits': ctx.prec,
        'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'complete_tail_fixtures': tails, 'complete_cusp_fixtures': cusps,
        'scope': 'Exact finite identities and complete rational-source diagnostics; '
                 'no original physical root acquisition, Baire machine proof or Lean acceptance.'}
    (HERE/'signed_secants.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items()
                      if k not in ('complete_tail_fixtures', 'complete_cusp_fixtures')}))


if __name__ == '__main__':
    main()
