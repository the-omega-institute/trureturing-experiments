"""Joint ratio/residual controls for the complete Bernoulli cusp.

Python 3.12+, sympy and python-flint. Written-mathematics controls only;
synthetic J fixtures do not acquire the original physical graph or its roots.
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
COUNTS = Counter()


def check(value, group):
    assert value, group
    COUNTS[group] += 1


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def bernoulli2(value):
    value %= 1
    return value * value - value + Fraction(1, 6)


def full_rational_phi(value):
    """Entire series by periodic residue pairing and Hurwitz reflection."""
    value %= 1
    aa, bb = value.numerator, value.denominator
    pi = arb.pi()
    return pi**2 / (36 * bb**2) + sum(
        ball(bernoulli2(Fraction(aa * j, bb))) * pi**2
        / (2 * bb**2 * (pi * j / bb).sin()**2)
        for j in range(1, bb)
    )


def integrated(u):
    return u**2 * (ball(Fraction(1621, 4)) + arb(521) / 2 * (-u.log()))


def omega(u):
    return u * (550 + 521 * (-u.log()))


def stable_mean_omega(s, h):
    # t=s*(1+h); h=d/s. This expression has no subtraction of I(t), I(s).
    aa = ball(Fraction(1621, 4)) + arb(521) / 2 * (-s.log())
    return s * ((2 + h) * aa - arb(521) / 2 * (1 + h)**2 * h.log1p() / h)


def main():
    ctx.prec = 1536
    original = HERE.parent / 'r519/input.json'
    digest = hashlib.sha256(original.read_bytes()).hexdigest()
    check(digest == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
          'unchanged_original_input')

    s, t = sp.symbols('s t', positive=True)
    D, Js, Jt, Ps, Pt, p = sp.symbols('D Js Jt Ps Pt p', real=True)
    d = t-s
    B = s*t/d*sp.log(t/s)
    DP = s*t/d*(Ps-Pt)
    Fs, Ft = D-s*sp.log(s)+Js-s**3*Ps, D-t*sp.log(t)+Jt-t**3*Pt
    Jsec = (s*Jt-t*Js)/d
    check(sp.simplify((t*Fs-s*Ft)/d -
                     (D+B-Jsec-s*s*DP+s*t*(s+t)*Pt)) == 0,
          'weighted_complete_source_identity')
    u = sp.symbols('u', positive=True)
    II = u*u*(sp.Rational(1621, 4)+sp.Rational(521, 2)*sp.log(1/u))
    check(sp.simplify(sp.diff(II, u)-u*(550+521*sp.log(1/u))) == 0,
          'exact_integrated_prefix_envelope')
    h, aa, bb, ls = sp.symbols('h A B log_s', positive=True)
    Itu = (s*(1+h))**2*(aa+bb*(ls-sp.log(1+h)))
    Isu = s*s*(aa+bb*ls)
    mean = s*((2+h)*(aa+bb*ls)-bb*(1+h)**2*sp.log(1+h)/h)
    check(sp.simplify((Itu-Isu)/(s*h)-mean) == 0,
          'stable_integrated_secant_identity')

    MM = arb.pi()**2/36
    TT = Fraction(1, 2**16)
    tb = ball(TT)
    check(omega(tb)+2*ball(Fraction(7, 25))*tb**2+
          2*ball(Fraction(7, 25))*tb < ball(Fraction(1, 10)),
          'large_reciprocal_width_relative_intercept_budget')
    check(omega(tb)+3*ball(Fraction(7, 25))*tb**2+
          2*ball(Fraction(7, 25))*tb < ball(Fraction(1, 10)),
          'large_reciprocal_width_slope_budget')

    ratio_fixtures = 0
    for exponent in (16, 24, 64, 256):
        sf = Fraction(1, 2**exponent)
        for hf in (Fraction(1, 2**400), Fraction(1, 2**100), Fraction(1, 2**20),
                   Fraction(1, 100), Fraction(1, 3), Fraction(1), Fraction(9), Fraction(255)):
            tf = sf*(1+hf)
            sb, hb, tb = ball(sf), ball(hf), ball(tf)
            db = sb*hb
            la = hb.log1p()/hb
            L = tb.log()+la
            BB = tb*la
            a0 = tb*(la-1).exp()
            mu = stable_mean_omega(sb, hb)
            check(omega(sb) < mu < omega(tb), 'integrated_debit_strict_refinement')
            direct = (integrated(tb)-integrated(sb))/db
            check(mu.overlaps(direct), 'stable_and_direct_debits_agree')
            check(sb < BB < tb, 'entropy_intercept_bracket')
            check(sb < a0 < tb, 'unperturbed_turning_location')
            xi = la*(1-la).exp()
            zz = 1-la
            deficit = 1-xi
            check(zz**2/2 < deficit < zz.exp()*zz**2/2,
                  'exact_turning_deficit_integral_bounds')
            peak = a0-BB
            check(db**2/(8*tb) < peak < db**2/(8*sb),
                  'quadratic_peak_chord_bounds')
            for ef in (Fraction(-1, 10), Fraction(0), Fraction(1, 10)):
                eb = ball(ef)
                actual_a = (L+eb-1).exp()
                check(actual_a.overlaps(a0*eb.exp()), 'signed_turning_shift')
                check((BB/actual_a).overlaps(xi*(-eb).exp()), 'ratio_residual_normalization')
            ratio_fixtures += 1

    literal_fixtures = 0
    for power in (16, 32, 64, 96):
        K = 2**power
        sf = Fraction(1, K)
        for vf in (Fraction(1, 16), Fraction(1, 2), Fraction(1),
                   Fraction(3, 2), Fraction(4), Fraction(8)):
            tf = 1/(Fraction(K)-vf)
            df = tf-sf
            sb, tb, db, vb = map(ball, (sf, tf, df, vf))
            hb = ball(df/sf)
            mu = stable_mean_omega(sb, hb)
            BB = tb*hb.log1p()/hb
            L = tb.log()+hb.log1p()/hb
            Z = sb*sb+sb*tb+tb*tb
            for alf in (Fraction(0), Fraction(1, 3), Fraction(1, 2)):
                ps = full_rational_phi(1/sf-alf)
                pt = full_rational_phi(1/tf-alf)
                DP = (ps-pt)/vb
                psi = min((-vb.log()+arb(3)/2), 2*MM/vb) if vf <= 1 else 2*MM/vb
                check(abs(DP) < psi, 'literal_complete_source_width_budget')
                cubic = Z*pt-sb*sb/tb*DP
                for betaf in (Fraction(-1), Fraction(0), Fraction(1)):
                    beta = ball(betaf)
                    pp = L+cubic-beta*mu
                    center = tb*(tb.log()-pp)-beta*integrated(tb)+tb**3*pt
                    jsec = beta*(sb*integrated(tb)-tb*integrated(sb))/db
                    exact_rhs = jsec+sb*sb*DP-sb*tb*(sb+tb)*pt
                    check((center+BB).overlaps(exact_rhs), 'literal_joint_signed_intercept')
                    E = sb*mu+sb*sb*psi+MM*sb*tb*(sb+tb)
                    chi = mu+MM*Z+sb*sb/tb*psi
                    check(abs(center+BB) < E, 'literal_integrated_intercept_enclosure')
                    check(abs(pp-L) < chi, 'literal_integrated_slope_enclosure')
                    actual_a = (pp-1).exp()
                    xi = (hb.log1p()/hb)*(1-hb.log1p()/hb).exp()
                    check(abs(center/actual_a+xi*(L-pp).exp()) < E/actual_a,
                          'literal_joint_turning_window')
                    if vf >= 1 and tf <= TT:
                        check(E/BB < ball(Fraction(1, 10)), 'literal_nonexceptional_negative_center')
                    literal_fixtures += 1

    # A complete-source countermodel to residual concentration. This fitted J
    # is not the original K/T0. At all four nodes the literal phase is integral.
    af = Fraction(1, 2**64)
    ab = ball(af)
    signs = []
    for wf, sign in ((Fraction(1, 8), -1), (Fraction(1, 4), 1),
                     (Fraction(2), 1), (Fraction(8, 3), -1)):
        check((1/(af*wf)).denominator == 1, 'countermodel_integer_complete_phases')
        wb = ball(wf)
        val = -arb(1)/2+wb*(1-wb.log())-MM*ab**2*wb**3
        check(sign*val > 0, 'countermodel_strict_literal_signs')
        signs.append({'u_over_a': str(wf), 'F_over_a': str(val), 'sign': sign})
    # These fixed inequalities also prove the four signs uniformly for all
    # dyadic a=2^-m, m>=64, by monotonicity of the negative cubic debit.
    check(ball(Fraction(69, 100)) < arb(2).log() < ball(Fraction(7, 10)),
          'uniform_dyadic_countermodel_log_bounds')
    check(arb(8).log()-arb(3).log() > ball(Fraction(9, 10)),
          'uniform_dyadic_countermodel_log_bounds')
    check(-Fraction(1, 2)+Fraction(1, 8)*(1+3*Fraction(7, 10)) < 0,
          'uniform_dyadic_countermodel_upper_sign')
    check(-Fraction(1, 2)+Fraction(8, 3)*(1-Fraction(9, 10)) < 0,
          'uniform_dyadic_countermodel_upper_sign')
    for wf, lower_logpart in ((Fraction(1, 4), Fraction(1, 4)*(1+2*Fraction(69, 100))),
                              (Fraction(2), 2*(1-Fraction(7, 10)))):
        check(-Fraction(1, 2)+lower_logpart-Fraction(7, 25)*af**2*wf**3 > 0,
              'uniform_dyadic_countermodel_lower_sign')
    result = {
        'scope': 'written identities and directed controls, not Lean or original root acquisition',
        'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'input_sha256': digest,
        'ratio_fixtures': ratio_fixtures,
        'literal_complete_source_fixtures': literal_fixtures,
        'countermodel_signs': signs,
        'countermodel_is_original_physical_graph': False,
        'responsible_center_acquired': False,
        'original_root_exclusion': False,
        'Lean_verification_claimed': False,
        'verified_metric_delta': 0,
        'assertions': dict(COUNTS),
        'total_assertions': sum(COUNTS.values()),
    }
    (HERE/'joint_turning_certificate.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
