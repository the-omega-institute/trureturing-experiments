"""Finite controls for external-parent fixed-level transport.

Python >=3.12, SymPy and python-flint. Exact step-source tests check the
correlated operator estimates, not the infinite BBLS identity or root existence.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
from math import gcd
import random
import sys

import sympy as sp
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()


def ck(value, label):
    assert value, label
    COUNT[label] += 1


def ab(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def algebra():
    d1, d2, Q, m, lt, l1, l2, e1, e2 = sp.symbols(
        'd1 d2 Q m lt l1 l2 e1 e2', nonzero=True)
    gap = d1-d2
    h1 = m+d1*(lt-l1)/Q+d1**2/2+e1
    h2 = m+d2*(lt-l2)/Q+d2**2/2+e2
    mu = d1*d2*(l1-l2)/(Q*gap)
    mm = -mu+d1*d2/2+(d2*e1-d1*e2)/gap
    ll = (d1*l1-d2*l2)/gap-Q*(d1+d2)/2-Q*(e1-e2)/gap
    for h in (h1, h2):
        ck(sp.cancel(h.subs({m: mm, lt: ll})) == 0,
           'both_root_equations_after_exact_elimination')
    u, d = sp.symbols('u d', positive=True)
    ck(sp.integrate(u*(3*u-d), (u, 0, d)) == d**3/2,
       'complete_reciprocal_operator_annihilates_constants')
    prim = u**3-d*u**2/2
    ck(sp.expand(prim.subs(u, d)-2*prim.subs(u, d/3)) == 29*d**3/54,
       'signed_kernel_absolute_integral')
    ck(F(56, 27)*F(1, 48) == F(7, 162),
       'centered_cubic_constant')
    ck(F(1, 34)+F(1, 8)+F(125, 867) < F(1, 3),
       'strict_negative_mismatch_budget')
    ck(F(1, 16)+F(3875, 144*17**2)+F(15, 4*17*5) < F(1, 4),
       'entropy_transport_budget')
    ck(F(1, 16)+F(5, 2*17*5)+F(25, 2*17**2) < F(1, 6),
       'one_point_envelope_budget')
    t = sp.symbols('t', positive=True)
    j = (sp.sqrt(t)+1/sp.sqrt(t))/2
    ck(sp.simplify(sp.diff(j, t)-(t-1)/(4*t**sp.Rational(3, 2))) == 0,
       'rational_level_kappa_coefficient_strictly_decreasing_below_one')


def cotangent_convention():
    ctx.prec = 384
    pi = arb.pi()
    for Q in range(2, 20):
        H = sum((F(1, j) for j in range(1, (Q-1)//2+1)), F(0))
        for P in range(1, Q):
            if gcd(P, Q) != 1:
                continue
            inv = pow(P, -1, Q)
            V = sum(((arb(P*j % Q)/Q-arb(1)/2)*(pi*j/Q).cot()
                     for j in range(1, Q)), arb(0))
            swapped = sum((arb(j)/Q*(pi*((inv*j) % Q)/Q).cot()
                           for j in range(1, Q)), arb(0))
            ck(V.overlaps(swapped), 'paper_V_uses_inverse_in_alternative_cot_sum')
            # A vanishing denominator-two sum is enclosed by rounding balls.
            ck(abs(pi*V) < ab(Q*H)+arb('1e-80'), 'finite_paper_cotangent_majorant')


def step_value(x, cuts, vals):
    for a, b, v in zip(cuts, cuts[1:], vals):
        if a <= x < b:
            return v
    return vals[-1]


def moments(x, cuts, vals):
    out = []
    for n in (1, 2):
        out.append(sum((v*(min(x, b)**(n+1)-a**(n+1))/(n+1)
                        for a, b, v in zip(cuts, cuts[1:], vals) if a < x), F(0)))
    return out


def operator(d, Q, cuts, vals):
    i1, i2 = moments(d, cuts, vals)
    return Q**3*(d**3*step_value(d, cuts, vals)-6*i2+2*d*i1)


def correlated_tests():
    rng = random.Random(618)
    for _ in range(1200):
        Q = rng.randrange(1, 30)
        d1 = F(rng.randrange(10, 100), 100*Q*Q)
        # Includes comparable distances and almost-coincident pairs.
        ratio = rng.choice([F(2), F(5, 2), F(3), F(1001, 1000), F(10**9+1, 10**9)])
        d2 = d1/ratio
        gap = d1-d2
        cuts = [F(0), d1/5, 2*d1/5, 3*d1/5, 4*d1/5, 2*d1]
        vals = [F(rng.randrange(-100, 101), 100) for _ in range(5)]
        r1 = operator(d1, Q, cuts, vals)
        r2 = operator(d2, Q, cuts, vals)
        dg = abs(step_value(d1, cuts, vals)-step_value(d2, cuts, vals))
        bsec = F(8, 3)*Q**3*gap*(d1*d1+d1*d2+d2*d2)+Q**3*d2**3*dg
        blevel = 4*Q**3*gap*(d1+d2)+Q**3*d2*d2*dg
        ck(abs(r1-r2) <= bsec, 'correlated_complete_remainder_secant')
        ck(abs(r1/d1-r2/d2) <= blevel,
           'correlated_divided_remainder_for_level_elimination')
        for d, r in ((d1, r1), (d2, r2)):
            ck(abs(r) <= F(56, 27)*Q**3*d**3,
               'complete_cubic_operator_bound')
        shifted = [v+7 for v in vals]
        ck(operator(d1, Q, cuts, shifted) == r1,
           'source_centering_exact_invariance')
        eps = F(1, 16*Q)
        # A Lipschitz smooth error with opposite slopes before/after d2.
        u2 = -eps*d2
        u1 = u2+eps*gap
        ck(abs((d2*u1-d1*u2)/gap) == 2*eps*d2,
           'sharp_correlated_smooth_level_bound')


def chart_tests():
    ctx.prec = 256
    ck(arb.pi()**2/48 < ab(F(5, 24)), 'centered_source_bound')
    ck(7*arb.pi()**2/162 < ab(F(1, 2)), 'centered_cubic_below_half')
    ck(arb(2).log() > ab(F(1, 2)) and arb(2).log() < ab(F(3, 4)),
       'entropy_endpoint_constants')
    records = []
    for q in range(1, 21):
        for qp in range(1, q+1):
            for k in (4, 7, 12, 25, 100, 1000):
                s = 4*k+1
                theta = F(k, s)
                a = theta-F(1, 16*s*s)
                b = theta+F(1, 8*s)
                eta = F(1, 4)
                da, db, de = q+qp*a, q+qp*b, q+qp*eta
                Q = 4*q+qp
                d1 = (eta-a)/(de*da)
                d2 = (eta-b)/(de*db)
                gap = (b-a)/(da*db)
                U = 4*Q*s*s-qp*(4*s+1)
                V = 2*Q*s-qp
                ck(d1 == F(4*(4*s+1), Q*U) and d2 == F(4, Q*V),
                   'closed_original_parent_distances')
                ck(gap == F(8*s*(2*s+1), U*V),
                   'closed_literal_N_denominator')
                ck(d1-d2 == gap, 'original_physical_distance_difference')
                ck(2 < d1/d2 < F(5, 2), 'comparable_original_parent_distances')
                ck(Q*Q*d1 < F(5, s), 'cubic_remainder_in_original_denominator')
                # Worst allowed Q*epsilon, with no independent endpoint errors.
                qe = F(1, 16)
                M = F(5, 24)
                rel = Q*d1/2+2*qe+8*M*(Q*Q*d1)**2
                ck(rel < F(1, 3), 'negative_level_budget_each_chart')
                ent = qe+F(31, 6)*M*(Q*Q*d1)**2+Q*(d1+d2)/2
                ck(ent < F(1, 4), 'entropy_budget_each_chart')
                eta_bound = qe+Q*d1/2+F(1, 2)*(Q*Q*d1)**2
                ck(eta_bound < F(1, 6), 'envelope_budget_each_chart')
                rr = ab(d1/d2)
                aa = rr.log()/(rr-1)
                ck(ab(F(1, 2)) < aa < ab(F(3, 4)),
                   'actual_entropy_factor')
                if qp == 1 and k in (4, 1000):
                    records.append({'q': q, 'q0': qp, 'k': k,
                                    'distance_ratio': str(d1/d2),
                                    'Q_squared_d1': str(Q*Q*d1),
                                    'level_relative_budget': str(rel)})
    return records


def physical():
    bandfile = ROOT/'r611/native_child.json'
    band = json.loads(bandfile.read_text())
    c = band['centers'][-1]
    q, qp = int(c['q']), int(c['qprev'])
    r = F(*map(int, c['r']))
    eta = F(1, 4)
    xi = r+eta/(q*(q+qp*eta))
    Q = 4*q+qp
    lo, hi = [F(*map(int, x)) for x in band['original_root_band']]
    ck(xi.denominator == Q, 'external_parent_primitive_original_denominator')
    ck(lo < xi < hi, 'external_parent_in_unchanged_root_containing_band')
    spec = spec_from_file_location('literal_parent', ROOT/'r612/green_bridge.py')
    prior = module_from_spec(spec)
    spec.loader.exec_module(prior)
    ctx.prec = 60000
    B = 1000
    D, _, Ar, _, _, _, lam = prior.parent(B)
    Y = lam.exp()
    alpha = arb(1)/B+arb(3)/(2*D)-Ar/(4*B)
    center = Y-alpha
    for x in (lo, xi, hi):
        ck(abs(Y*(ab(x)-center)) < 1, 'full_transfer_interval_inside_Wphys')
    ck(Y > 80*Q, 'actual_Q_epsilon_at_most_one_sixteenth')
    ck(Y > 4 and 0 < (2*arb.pi()).log()-arb.const_euler(),
       'elementary_negative_log_tau_domain')
    n, den = xi.numerator, xi.denominator
    ck((q*n) % Q == 1, 'chart_q_is_original_parent_modular_inverse')
    u, v = B*n+den, D*n+2*den
    ck(F(u, v).denominator == v, 'original_autocorrelation_rational_is_reduced')
    ck(F(B, D) < F(u, v) < 1, 'noncancelling_kappa_coefficient_domain')
    inp = ROOT/'r519/input.json'
    sha = hashlib.sha256(inp.read_bytes()).hexdigest()
    ck(sha == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'fixed_T0_input_unchanged')
    source = json.loads((ROOT/'r611/refined_source.json').read_text())
    ck(len(source['error_components']) == 14, 'all_fourteen_source_allowances_retained')
    return {'stage': c['stage'], 'band_sha256': hashlib.sha256(bandfile.read_bytes()).hexdigest(),
            'input_sha256': sha, 'Q_digits': len(str(Q)),
            'xi_numerator_digits': len(str(n)), 'w_denominator_digits': len(str(v)),
            'log10_Y': (Y.log()/arb(10).log()).str(60, more=True),
            'Q_times_Y': (Q*Y).str(50, more=True),
            'log10_Q_times_Y': ((Q*Y).log()/arb(10).log()).str(60, more=True),
            'xi_inside_Wphys': True, 'Y_above_80Q': True,
            'source_allowances': list(source['error_components']),
            'original_root_pair_acquired': False,
            'rational_level_mismatch_evaluated': False}


if __name__ == '__main__':
    algebra()
    cotangent_convention()
    correlated_tests()
    records = chart_tests()
    actual = physical()
    out = {'scope': 'finite algebra and directed arithmetic, not Lean acceptance',
           'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
           'counts': dict(COUNT), 'total_assertions': sum(COUNT.values()),
           'sample_charts': records, 'actual': actual,
           'new_source_nodes': 0, 'original_pair_exclusion_claimed': False,
           'Lean_acceptance_claimed': False, 'verified_metric_delta': 0}
    (HERE/'parent_level_transport.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'assertions': out['total_assertions'], 'actual': actual}))
