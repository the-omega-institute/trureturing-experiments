"""Directed controls for complete-source center clusters.

These controls do not acquire the original physical center, D or p, and
are not Lean acceptance. Affine J fixtures use the literal complete Phi
but are explicitly synthetic, not the original fixed-height graph.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys

from flint import arb, ctx
import sympy as sp

assert sys.version_info >= (3, 12)
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def check(value, group):
    assert value, group
    COUNTS[group] += 1


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def omega(u):
    return u * (550 - 521*u.log())


def integ(u):
    return u*u*(arb(1621)/4-arb(521)/2*u.log())


def beta(u, M):
    return integ(u)/u+M*u*u


def f(w):
    return w*(1-w.log())


def phi(x):
    """Entire rational source by residue grouping and Hurwitz reflection."""
    x %= 1
    p, q = x.numerator, x.denominator
    pp = arb.pi()**2
    total = pp/(36*q*q)
    for j in range(1, q):
        v = Fraction(p*j, q) % 1
        b2 = v*v-v+Fraction(1, 6)
        total += ball(b2)*pp/(2*q*q*(arb.pi()*j/q).sin()**2)
    return total


def inverse_bracket(target, side):
    """Rational enclosing interval, independent of Lambert-W branches."""
    lo, hi = ((Fraction(1, 16), Fraction(1, 2)) if side == 0
              else (Fraction(3, 2), Fraction(3)))
    for _ in range(120):
        mid = (lo+hi)/2
        val = f(ball(mid))
        if side == 0:
            if val < target:
                lo = mid
            else:
                check(val > target, 'inverse_sign_decisions')
                hi = mid
        else:
            if val > target:
                lo = mid
            else:
                check(val < target, 'inverse_sign_decisions')
                hi = mid
    return lo, hi


def main():
    ctx.prec = 768
    inp = HERE.parent/'r519/input.json'
    digest = hashlib.sha256(inp.read_bytes()).hexdigest()
    check(digest == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
          'unchanged_original_input')
    M = arb.pi()**2/36
    T = ball(Fraction(1, 2**16))
    maxa = ball(Fraction(1, 2**24))
    check(M < ball(Fraction(7, 25)), 'complete_source_amplitude')
    check(beta(T, M) < ball(Fraction(1, 10)), 'global_root_capture_debit')
    check(4*beta(4*maxa, M) < ball(Fraction(1, 100)), 'uniform_eta_budget')
    check(omega(T)+3*M*T*T < ball(Fraction(1, 10)), 'same_tube_slope_debit')
    check(ball(Fraction(11, 10)).exp() < 4, 'root_capture_scale')
    check(f(ball(Fraction(1, 16))) < ball(Fraction(6, 25)), 'left_tube_outer_endpoint')
    check(f(ball(Fraction(1, 2))) > ball(Fraction(19, 25)), 'left_tube_inner_endpoint')
    check(f(ball(Fraction(3, 2))) > ball(Fraction(19, 25)), 'right_tube_inner_endpoint')
    check(f(arb(3)) < 0, 'right_tube_outer_endpoint')
    check(arb(2).log() > ball(Fraction(2, 5)), 'left_tube_derivative_margin')
    check(ball(Fraction(3, 2)).log() > ball(Fraction(2, 5)), 'right_tube_derivative_margin')
    check(ball(Fraction(3, 10))/T-ball(Fraction(3, 2)) > ball(Fraction(1, 4))/T,
          'gap_exponent_absorption')
    check(ball(Fraction(3, 10)) > 2*M*T, 'large_width_impossible')

    # Exact complete-source divided-difference decomposition.
    s, t, ps, pt, Jsec, p = sp.symbols('s t Ps Pt Jsec p', real=True)
    d = t-s
    v = d/(s*t)
    DP = (ps-pt)/v
    cubic = (t**3*pt-s**3*ps)/d
    check(sp.cancel(cubic-((s*s+s*t+t*t)*pt-s*s/t*DP)) == 0,
          'exact_signed_cubic_decomposition')
    u, a = sp.symbols('u a', positive=True)
    check(sp.simplify(u*(1+sp.log(a)-sp.log(u))
                     -a*(u/a)*(1-sp.log(u/a))) == 0,
          'exact_turning_rescaling')
    check(sp.simplify(sp.diff(u*u*(sp.Rational(1621, 4)
                         -sp.Rational(521, 2)*sp.log(u)), u)
                      -u*(550-521*sp.log(u))) == 0,
          'exact_integrated_envelope')

    tube_table = []
    for power in (24, 32, 48):
        aa = ball(Fraction(1, 2**power))
        eta = 4*beta(4*aa, M)
        check(eta < ball(Fraction(1, 100)), 'eta_fixture')
        for df in (Fraction(1, 4), Fraction(1, 3), Fraction(1, 2),
                   Fraction(2, 3), Fraction(3, 4)):
            delta = ball(df)
            row = {'a_power': power, 'delta': str(df), 'eta': str(eta)}
            for side in (0, 1):
                low = inverse_bracket(delta-eta, side)
                high = inverse_bracket(delta+eta, side)
                if side == 0:
                    low_outer, high_outer = low[0], high[1]
                else:
                    low_outer, high_outer = high[0], low[1]
                check(ball(high_outer-low_outer) < 5*eta, 'inverse_tube_width')
                check(Fraction(1, 16) < low_outer < high_outer < 3,
                      'inverse_tube_order')
                if side == 0:
                    check(high_outer < Fraction(1, 2), 'left_cluster_location')
                else:
                    check(low_outer > Fraction(3, 2), 'right_cluster_location')
                row[str(side)] = [str(low_outer), str(high_outer)]
            tube_table.append(row)

    # Literal complete-source controls at rational phases, including all tails.
    # J=p*u+theta*I(u), |theta|<=1 obeys the prefix oscillation supplier.
    literal_count = 0
    for power in (24, 32, 64):
        af = Fraction(1, 2**power)
        aa = ball(af)
        pp = 1+aa.log()
        eta = 4*beta(4*aa, M)
        for alphaf in (Fraction(0), Fraction(1, 3), Fraction(1, 2)):
            for wf, expected_sign in ((Fraction(1, 16), -1), (Fraction(1, 2), 1),
                                      (Fraction(3, 2), 1), (Fraction(3), -1)):
                uf = af*wf
                ub, wb = ball(uf), ball(wf)
                phase = (1/uf-alphaf) % 1
                full = phi(phase)
                if phase == 0:
                    check(full.overlaps(M), 'literal_integer_source_exact_formula')
                else:
                    check(abs(full) < M, 'literal_rational_source_amplitude')
                for df in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
                    delta = ball(df)
                    for thetaf in (Fraction(-1), Fraction(0), Fraction(1)):
                        theta = ball(thetaf)
                        ee = theta*integ(ub)-ub**3*full
                        val = -delta+f(wb)+ee/aa
                        check(abs(ee)/aa < eta, 'complete_error_inside_uniform_eta')
                        check(expected_sign*val > 0, 'literal_two_cluster_IVT_signs')
                        literal_count += 1

    # Satellite-cusp countercontrol. No tiny h is added to u0 numerically.
    # q=1 full cusp, h_B=u0² exp(-B/u0), implies exactly
    # v=h_B/(u0*u), log(1/v)=B/u0+log(u/u0).
    x, h = sp.symbols('x h', positive=True)
    up = x+h
    check(sp.cancel((up**3*(h/(x*up)))/h-up**2/x) == 0,
          'satellite_exact_cusp_prefactor')
    check(sp.cancel((up**3*(h/(x*up))**2)/h-up*h/x**2) == 0,
          'satellite_exact_remainder_prefactor')
    # For m>=24, x=a/4<=2^-26, u/x in[3/4,5/4].
    x0 = Fraction(1, 2**26)
    check(Fraction(25, 16)*x0*Fraction(4, 3)+Fraction(75, 2)*x0
          < Fraction(1, 1000), 'satellite_complete_error_budget')
    check(Fraction(9, 16)*8-Fraction(1, 1000) > 4,
          'satellite_small_scale_cusp_lower')
    check(Fraction(25, 16)*Fraction(1, 8)+Fraction(1, 1000) < Fraction(1, 4),
          'satellite_larger_scale_cusp_upper')
    check(ball(Fraction(16, 5)).log()-3*M*ball(Fraction(5, 4)*x0)**2 > arb(1)/2,
          'satellite_smooth_derivative_lower')
    check(ball(Fraction(16, 3)).log() < 2,
          'satellite_smooth_derivative_upper')
    # delta=f(1/4)-M*a²/64+h8/a is in the acquisition slab.
    # 0<h8/a<u0²/a=a/16, enough for a uniform conservative enclosure.
    check(f(arb(1)/4)-M*maxa**2/64 > arb(1)/4,
          'four_root_model_delta_lower')
    check(f(arb(1)/4)+maxa/16 < arb(3)/4,
          'four_root_model_delta_upper')
    check(Fraction(5, 16) < Fraction(1, 2), 'three_left_roots_location')
    check(Fraction(3, 16) > Fraction(1, 16), 'three_left_roots_location')

    result = {
        'scope': 'conditional written center localization; finite directed controls, not Lean',
        'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'original_input_sha256': digest,
        'literal_affine_or_integrated_J_fixtures': literal_count,
        'synthetic_fixtures_are_original_physical_graph': False,
        'actual_center_delta_or_p_acquired': False,
        'Lean_verified_metric_delta': 0,
        'endpoint_budgets': {
            'beta_T': str(beta(T, M)),
            'eta_at_max_a': str(4*beta(4*maxa, M)),
            'slope_debit_T': str(omega(T)+3*M*T*T)},
        'inverse_tube_fixture_count': len(tube_table),
        'counts': dict(COUNTS),
        'total_assertions': sum(COUNTS.values()),
    }
    (HERE/'center_cluster_certificate.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
