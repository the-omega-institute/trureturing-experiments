"""Directed controls for a complete-source center-slope certificate.

Python >=3.12; dependencies: python-flint and sympy (install with pip).
These are identity and constant controls, not acquired original roots or Lean.
"""
from __future__ import annotations

import hashlib
import json
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

import sympy as sp
from flint import arb, ctx

assert sys.version_info >= (3, 12)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def check(ok, label):
    assert ok, label
    COUNTS[label] += 1


def ball(x):
    x = Fraction(x)
    return arb(x.numerator) / x.denominator


def main():
    ctx.prec = 512
    inp = ROOT / 'r519/input.json'
    digest = hashlib.sha256(inp.read_bytes()).hexdigest()
    check(digest == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
          'unchanged_original_source')
    data = json.loads(inp.read_text())
    check((data['b'], data['d'], data['sigma']) == (1000, 2001, 1),
          'unchanged_original_fixed_height')

    s, t, ps, pt, p, e = sp.symbols('s t Phi_s Phi_t p e', positive=True)
    d = t - s
    v = d / (s*t)
    z = s*s + s*t + t*t
    dp = (ps - pt) / v
    check(sp.cancel((t**3*pt-s**3*ps)/d-z*pt+s*s/t*dp) == 0,
          'complete_cubic_chord_identity')
    L = (t*sp.log(t)-s*sp.log(s))/d
    Jdiff = d*(p+e)
    root_difference = -d*L+Jdiff-(t**3*pt-s**3*ps)
    slope_equation = p-L-z*pt+s*s/t*dp+e
    check(sp.cancel(root_difference/d-slope_equation) == 0,
          'two_root_slope_elimination')

    u, a, M, C, q, sig, Kp, Ap, Tr = sp.symbols(
        'u alpha M C q sigma Kprime Aprime T_r', real=True)
    # G(xi)=O(u^3) contributes no linear term. Extract the linear
    # coefficient from the complete B(xi) expression, after u log u.
    ell = sp.symbols('log_u')
    prefix = (M*(1-a*u)**3 + u*(1-a*u)**2*(ell-sp.log(1-a*u)+C)
              -u*u*(1-a*u)/2-M-u*ell)
    linear = sp.expand(sp.series(prefix, u, 0, 2).removeO()).coeff(u)
    check(sp.simplify(linear-(C-3*a*M)) == 0,
          'complete_cylinder_regular_coefficient')
    # Matching the independently supplied rational cusp gives sigma*q*Ap
    # - 3*alpha*M = sigma*q*Tr, with sigma^2=1.
    p_cylinder = sig*q*(Kp-Ap)-(C-3*a*M)
    p_matched = p_cylinder.subs(Ap, Tr+sig*3*a*M/q)
    check(sp.expand(p_matched-(sig*q*(Kp-Tr)-C)).subs(sig**2, 1) == 0,
          'representation_independent_center_slope')
    envelope = u*u*(sp.Rational(1621, 4)+sp.Rational(521, 2)*sp.log(1/u))
    check(sp.simplify(sp.diff(envelope, u)-u*(550+521*sp.log(1/u))) == 0,
          'integrated_complete_derivative_modulus')
    check(sp.simplify(sp.diff(u*(550+521*sp.log(1/u)), u)
                      -(29+521*sp.log(1/u))) == 0,
          'modulus_monotonicity_derivative')

    pi = arb.pi()
    source_M = pi*pi/36
    kappa = (2*pi).log()-arb.const_euler()
    const_C = kappa-1
    check(0 < const_C < ball(Fraction(1, 3)), 'actual_C_bounds')
    check(0 < source_M < ball(Fraction(7, 25)), 'actual_complete_source_bound')
    T = Fraction(1, 2**16)
    Tb = ball(T)
    delta_max = Tb*(550+521*(1/Tb).log())+3*source_M*Tb*Tb
    check(delta_max < ball(Fraction(1, 10)), 'all_small_scale_errors_below_one_tenth')
    check(Tb*(550+521*(1/Tb).log()) < ball(Fraction(99, 1000)),
          'inherited_complete_J_budget')

    # Stable entropy acquisition remains accurate even for d/s=2^-400.
    fixtures = 0
    for tpower in (16, 18, 24, 64, 160):
        tf = Fraction(1, 2**tpower)
        for ratio in (Fraction(1, 64), Fraction(1, 2), Fraction(9, 10),
                      1-Fraction(1, 2**20), 1-Fraction(1, 2**200),
                      1-Fraction(1, 2**400)):
            sf = tf*ratio
            df = tf-sf
            sb, tb, db = map(ball, (sf, tf, df))
            logratio = (db/sb).log1p()
            Lb = tb.log()+sb/db*logratio
            check(tb.log() < Lb < tb.log()+1, 'strict_entropy_chord_bracket')
            if ratio <= Fraction(9, 10):
                direct = (tb*tb.log()-sb*sb.log())/db
                check(Lb.overlaps(direct), 'stable_and_direct_entropy_agree')
            omega = tb*(550+521*(1/tb).log())
            Z = sb*sb+sb*tb+tb*tb
            budget = omega+source_M*Z
            check(budget < ball(Fraction(1, 10)), 'joint_budget_for_actual_ratio')
            check(tb/(sb*sb) > 2**16, 'small_scale_exponent_absorbs_constants')
            # An endpoint strip cannot infer center sign at the turning
            # scale merely from small derivative oscillation.
            rad = tb*tb*(ball(Fraction(1621, 4))+ball(Fraction(521, 2))*(1/tb).log())+source_M*tb**3
            check(rad/tb < budget, 'direct_residual_strip_is_gap_free')
            for qi in (1, 2, 17, 10**6):
                A = arb(32*qi)
                pplus = A-const_C
                check(pplus-Lb-budget > A, 'positive_orientation_slope_mismatch')
                log_lower_plus = (pplus-Lb-budget)*tb/(sb*sb)-arb(3)/2
                check(log_lower_plus > 31*qi/sb, 'positive_orientation_exponent_31')
                # Negative branch uses only log(t)>=-A/2, not a fitted t.
                log_lower_minus = (A/2+const_C-budget)*tb/(sb*sb)-arb(3)/2
                check(log_lower_minus > 15*qi/sb, 'negative_orientation_exponent_15')
                check(tb*(A/2+const_C)-rad > 0,
                      'negative_orientation_far_branch_derives_positive_center_sign')
            fixtures += 1

    # Exact complete-source split including the v>1 branch. Values here
    # test the charge direction, not an assignment of original endpoint phases.
    for vf in (Fraction(1, 2**200), Fraction(1, 100), Fraction(1),
               Fraction(1001, 1000), Fraction(2), Fraction(10**9)):
        vb = ball(vf)
        psi = (1/vb).log()+arb(3)/2 if vf <= 1 else 2*source_M/vb
        if vf <= 1:
            check(psi.overlaps(-vb.log()+arb(3)/2), 'complete_width_log_branch')
        else:
            check(psi < arb(3)/2, 'complete_width_large_branch')

    result = {
        'scope': 'symbolic identities and directed constant controls; not Lean or original root acquisition',
        'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'input_sha256': digest,
        'fixtures': fixtures,
        'C': str(const_C),
        'small_scale_total_budget': str(delta_max),
        'exact_slope': 'Jprime(0)=sigma*q*(Kprime(r)-T_r)-C',
        'positive_orientation_necessary_condition': 'd<s*t*exp(-31*q/s)',
        'negative_orientation_necessary_condition': 't<exp(-A/2) or d<s*t*exp(-15*q/s)',
        'conditions': ['same original physical source and fixed T0', 'same actual complete cylinder',
                       '0<s<t<=2^-16', 'log(q)<=Y-48', 'A=q*(Y-log(q)-16)',
                       'both original zero equations', 'inherited analytic reconstruction and modulus'],
        'literal_cutoff': 'ceil(1/(2*Delta)) remains unchanged and unused in complete-source argument',
        'responsible_center_acquired': False,
        'original_root_exclusion': False,
        'Lean_verification_claimed': False,
        'verified_metric_delta': 0,
        'assertions': dict(COUNTS),
        'total_assertions': sum(COUNTS.values()),
    }
    (HERE/'center_slope_certificate.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
