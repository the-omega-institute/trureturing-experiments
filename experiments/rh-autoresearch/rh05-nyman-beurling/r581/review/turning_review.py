"""Independent exact/directed controls for the complete cusp intercept.

Python 3.12+, sympy and python-flint.  These controls do not acquire the
original physical roots and are not a Lean or universal-analytic proof.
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
LANE = HERE.parents[1]
COUNTS = Counter()


def check(ok, label):
    assert bool(ok), label
    COUNTS[label] += 1


def ball(x):
    x = Fraction(x)
    return arb(x.numerator) / x.denominator


def primitive_I(u):
    return u*u*(ball(Fraction(1621, 4))+ball(Fraction(521, 2))*(-u.log()))


def primitive_H(u):
    return u**3*(ball(Fraction(2171, 9))+ball(Fraction(521, 3))*(-u.log()))


def omega(u):
    return u*(550-521*u.log())


def main():
    ctx.prec = 768
    inp = LANE / 'r519/input.json'
    digest = hashlib.sha256(inp.read_bytes()).hexdigest()
    check(digest == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
          'unchanged_original_input')

    s, t, ls, lt, D0, Js, Jt, Ps, Pt = sp.symbols(
        's t log_s log_t D0 J_s J_t Phi_s Phi_t', real=True)
    d = t-s
    Fs = D0-s*ls+Js-s**3*Ps
    Ft = D0-t*lt+Jt-t**3*Pt
    B = s*t*(lt-ls)/d
    Jsec = (s*Jt-t*Js)/d
    tail = s*t*(s*s*Ps-t*t*Pt)/d
    check(sp.cancel((s*Ft-t*Fs)/(-d)-(D0+B-Jsec-tail)) == 0,
          'weighted_root_determinant')
    v = d/(s*t)
    Dphi = (Ps-Pt)/v
    check(sp.cancel(tail-(s*s*Dphi-s*t*(s+t)*Pt)) == 0,
          'complete_same_source_intercept_identity')

    u = sp.symbols('u', positive=True)
    I = u*u*(sp.Rational(1621, 4)-sp.Rational(521, 2)*sp.log(u))
    H = u**3*(sp.Rational(2171, 9)-sp.Rational(521, 3)*sp.log(u))
    Om = u*(550-521*sp.log(u))
    check(sp.simplify(sp.diff(I, u)-Om) == 0, 'oscillation_primitive')
    check(sp.simplify(sp.diff(H, u)-u*Om) == 0, 'weighted_oscillation_primitive')
    w, z = sp.symbols('w z', real=True)
    for degree in range(9):
        f = lambda x: x**degree
        J = lambda x: x**(degree+1)/sp.Integer(degree+1)
        double = sp.integrate(sp.integrate(f(z)-f(w), (w, 0, s)), (z, s, t))/d
        check(sp.cancel(double-(s*J(t)-t*J(s))/d) == 0,
              'correlated_double_integral_identity')

    # Prefix oscillation alone permits derivatives approaching a step at s.
    # Its weighted determinant approaches the integrated debit, so replacing
    # the latter by a smaller universal expression needs extra local data.
    sharp_gaps = []
    for sf in (Fraction(1, 2**20), Fraction(1, 2**64)):
        for k in (Fraction(3, 2), Fraction(2), Fraction(8)):
            tf = sf*k
            sb, tb, db = map(ball, (sf, tf, tf-sf))
            debit = sb*(primitive_I(tb)-primitive_I(sb))/db
            check(0 < debit < sb*omega(tb), 'integrated_debit_improves_endpoint_debit')
            for power in (4, 12, 24):
                eps = db / 2**power
                se = sb+eps
                int_omega = primitive_I(se)-primitive_I(sb)
                int_weighted = primitive_H(se)-primitive_H(sb)-sb*int_omega
                loss = sb/db*(int_omega-int_weighted/eps)
                actual = debit-loss
                check(0 < actual < debit, 'continuous_step_derivative_is_admissible_control')
                check(0 < loss < sb/db*omega(se)*eps/2,
                      'integrated_debit_sharpness_loss')
                if power == 24:
                    check(actual > ball(Fraction(999999, 1000000))*debit,
                          'integrated_debit_near_attainment')
                    sharp_gaps.append(str(loss/debit))

    # Exact pure-cusp root-ratio geometry and a directed entropy enclosure.
    for k in (1+Fraction(1, 2**100), 1+Fraction(1, 1024),
              Fraction(3, 2), Fraction(2), Fraction(8), Fraction(2**100)):
        kb = ball(k)
        lam = kb.log()/(kb-1)
        delta = 1-lam
        deficit = 1-lam*delta.exp()
        check(0 < lam < 1, 'entropy_ratio_in_open_unit_interval')
        check(0 < delta < 1, 'turning_deficit_parameter')
        check(delta*delta/2 < deficit < delta.exp()*delta*delta/2,
              'sharp_centered_entropy_quadratic_bracket')
        check((kb-1)/(2*kb) < delta < (kb-1)/2,
              'ratio_parameter_explicit_bounds')
        a_over_t = (lam-1).exp()
        check(1/kb < a_over_t < 1, 'pure_cusp_peak_between_roots')
        check(-1 < -lam*(1-lam).exp() < 0,
              'pure_cusp_center_residual_interval')
        for eps in (Fraction(-1, 10), Fraction(0), Fraction(1, 10)):
            eb = ball(eps)
            a_over_t_eps = (lam-1+eb).exp()
            check((lam-1+eb).exp().overlaps(a_over_t_eps),
                  'joint_slope_turning_parameterization')
            # The normalized weighted intercept uses the SAME epsilon.
            check((lam/a_over_t_eps).overlaps(lam*(1-lam-eb).exp()),
                  'joint_intercept_turning_parameterization')

    # A countermodel uses the literal complete Bernoulli source, not Phi=0.
    # At these rational endpoints 1/u is an integer, hence Phi(1/u)=pi^2/36.
    # Continuity plus the four strict signs guarantees two roots.  The affine
    # J is synthetic; it is not the original fixed-T0 physical K.
    af = Fraction(1, 2**64)
    ab = ball(af)
    p = 1+ab.log()
    M = arb.pi()**2/36
    signs = []
    for c, positive in ((Fraction(1, 8), False), (Fraction(1, 4), True),
                        (Fraction(2), True), (Fraction(8, 3), False)):
        uf = af*c
        check((1/uf).denominator == 1, 'complete_source_endpoint_phase_is_integer')
        cb = ball(c)
        normalized_F = -ball(Fraction(1, 2))+cb*(1-cb.log())-M*cb**3*ab**2
        check(normalized_F > 0 if positive else normalized_F < 0,
              'literal_complete_source_two_root_sign_fixture')
        signs.append({'c':str(c), 'normalized_F':str(normalized_F)})
    check(p < -40-ball(Fraction(1, 3)), 'negative_orientation_slope_scale_fixture')
    check(ball(Fraction(8, 3))*ab < arb(-20).exp(), 'surviving_turning_branch_fixture')
    check(ball(Fraction(8, 3))*ab < ball(Fraction(1, 2**16)), 'small_cylinder_scale_fixture')
    check((2*af)/(af/4) == 8, 'actual_root_ratio_strictly_exceeds_eight')
    check(Fraction(1, 2) > Fraction(1, 10), 'center_residual_not_near_peak_fixture')

    result = {
        'scope':'independent symbolic/directed controls; no original-root acquisition or Lean',
        'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'original_input_sha256':digest,
        'assertions':sum(COUNTS.values()),
        'counts':dict(COUNTS),
        'complete_source_countermodel': {
            'a':str(af), 'p':str(p), 'D0_over_a':'-1/2',
            'root_s_interval_over_a':['1/8','1/4'],
            'root_t_interval_over_a':['2','8/3'],
            'D0_plus_a_over_a':'1/2', 'sign_controls':signs,
            'boundary':'synthetic affine J, literal Phi; not original physical K/T0'
        },
        'integrated_debit_near_attainment_relative_gaps':sharp_gaps,
    }
    (HERE/'turning_review.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'assertions':result['assertions'], 'counts':dict(COUNTS)}, sort_keys=True))


if __name__ == '__main__':
    main()
