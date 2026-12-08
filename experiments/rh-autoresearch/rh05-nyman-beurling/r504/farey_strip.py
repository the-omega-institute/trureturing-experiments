"""Exact Farey corridor and complete original-height strip diagnostics.

Python >=3.12, python-flint==0.8.0. All graph conclusions retain the
original analytic suppliers; this is supporting arithmetic, not Lean.
"""
import argparse
import hashlib
import importlib.util
import json
import sys
from fractions import Fraction as F
from pathlib import Path

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ROOT = Path(__file__).resolve().parent.parent


def ball(x):
    return arb(x.numerator) / arb(x.denominator)


def rat(x):
    return [str(x.numerator), str(x.denominator)]


def load_module(path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def enclosing_cell(lo, hi):
    """Accelerated common Stern--Brocot decisions; strict exterior walls."""
    assert 0 < lo < hi < 1
    a, c, p, q = 0, 1, 1, 1
    steps = 0
    while not lo <= F(a + p, c + q) <= hi:
        if F(a + p, c + q) < lo:
            t = (lo * c - a) / (p - lo * q)
            k = (t.numerator - 1) // t.denominator
            assert k >= 1
            a, c = a + k * p, c + k * q
        else:
            t = (p - hi * q) / (hi * c - a)
            k = (t.numerator - 1) // t.denominator
            assert k >= 1
            p, q = p + k * a, q + k * c
        assert p * c - a * q == 1
        assert F(a, c) < lo < hi < F(p, q)
        steps += 1
    return a, c, p, q, steps


def exact_checks():
    count = 0
    # Compare the cell denominator with an independent exhaustive search.
    for denominator in range(5, 36):
        for j in range(1, denominator - 1):
            lo, hi = F(j, denominator), F(j + 1, denominator)
            a, c, p, q, _ = enclosing_cell(lo, hi)
            m = F(a + p, c + q)
            assert lo <= m <= hi
            assert m.denominator == c + q
            for v in range(1, c + q):
                assert (lo * v).__ceil__() > (hi * v).__floor__()
                count += 1
            # Unimodular coordinates prove the general denominator bound.
            for k, ell in ((1, 1), (1, 3), (4, 1), (7, 5)):
                u, v = k * a + ell * p, k * c + ell * q
                assert p * v - q * u == k
                assert c * u - a * v == ell
                assert v >= c + q
                count += 1
    return count


def run(output):
    ctx.prec = 40000
    parent = load_module(ROOT / 'r503' / 'transport.py')
    inp = json.loads((ROOT / 'r502' / 'input.json').read_text())
    previous = json.loads((ROOT / 'r503' / 'transport.json').read_text())
    certificate = previous['certificates'][1]
    s = F(1172726393265568745738781, 3861021053645569703537428)
    lo = s + F(50635692473877626502203476191870975, 2**280)
    hi = s + F(50635692473877626502203552617031681, 2**280)
    assert [rat(lo), rat(hi)] == certificate['chart_endpoints']
    a, c, p, q, steps = enclosing_cell(lo, hi)
    new = F(a + p, c + q)
    assert lo < new < hi
    gap_a, gap_b = F(p, q) - lo, F(p, q) - hi
    dstar = q * gap_a
    C = (1 / dstar).__floor__()
    R = c + q
    nu = min(c * lo - a, p - q * hi)
    Kmin = max(R, (1 / nu).__floor__())
    assert 0 < nu and F(1, Kmin + 1) < nu
    W, B0 = arb.pi()**2 / 24, arb(97) / 32
    logq = arb(q).log()
    loss_terms = [2 * (1 + (arb(q) / 2).log()),
                  (2 * logq + 1) / q,
                  abs((1 + ball(gap_b).log()) / q),
                  ball(gap_a),
                  (4 + B0 * ball(gap_a)) * W * q**3 * ball(gap_a)**2]
    loss = sum(loss_terms, arb(0))
    assert 168 < loss < 169 and loss > 126
    assert ball(dstar) < arb(1) / C
    assert arb(C) < arb(1) / ball(dstar)

    T, lam, Y, alpha = parent.original_parent()
    assert 0 < T < 2
    qc, rc = (int(inp[k]) for k in ('chart_q', 'chart_r'))
    P, Pprev, mint = (int(inp[k]) for k in ('chart_P', 'chart_Pprev', 'chart_integer'))
    assert Pprev * qc - P * rc == 1 and 0 <= rc < qc
    y = mint + F(P + Pprev * new, qc + rc * new)
    y0 = F(int(inp['y_num']), int(inp['y_den']))
    assert abs(Y * (ball(y) - (Y - alpha))) < 1
    tr, lin, green, _, _ = parent.uniform_bounds(T, lam, Y)
    source = json.loads((ROOT / 'r502' / 'review' / 'source256.json').read_text())
    J0 = arb(source['finite_approx']) + arb(0, arb(source['analytic_radius']).upper())
    # Reuse the full serialized source interval and every transport debit.
    Jnew = J0 + arb(0, tr.upper())
    Cnew = parent.smooth(ball(y), T, lam)
    Fnew = Cnew - Jnew + arb(0, green.upper())
    assert Fnew.lower() < 0 < Fnew.upper()
    source_band = 2 * arb(source['analytic_radius'])
    Qnew = ball(qc + rc * new)
    denom_new = (c + q) * (qc + rc * new)
    assert denom_new.denominator == 1
    assert y.denominator == denom_new.numerator
    w = W / arb(y.denominator)**3
    assert Fnew.lower() < -w and w < Fnew.upper()

    # Complete original Green error, not only its 4/Y^2 majorant.
    v = 1 / ball(y)
    b, d = 1000, 2001
    B = arb(b * d) / ((b + v) * (d + 2 * v))
    CI = 293 * arb(4).zeta() / 3125
    C3 = 45 * arb(4).zeta() / 192 + 5 * CI / 6
    rho = arb(1) / (4 * b * (2 * b - 1))
    EA = v**4 / (5 * arb(b)**4 * d**3 * (1 - rho))
    Egreen = EA / (B * v*v) + CI * v*v + C3 * v**3 / b
    assert 0 < Egreen < green

    Astar = arb(3) * Y * qc / 4
    assert Astar > 10**9
    # If delta_bound=C^-2 exp(2-C(Astar-169)), retain its log.
    neg_log_delta_bound = 2 * arb(C).log() - 2 + C * (Astar - 169)
    assert neg_log_delta_bound > 0
    # r479's complete finite rotation/Abel consumer, with K=ceil(Astar).
    # No modes up to K are enumerated. The exact exclusion distance
    # proves admission of that choice in the original unchanged chart.
    assert Astar > Kmin
    neg_log_rotation = R * Astar - R * (Astar + 1).log() - R * (B0 * W + arb(1)/2 + R)
    assert neg_log_rotation > neg_log_delta_bound
    log10 = arb(10).log()
    ratio_C_old = arb(C) / 2945591315815252614981361

    # A valid uniform independent Green endpoint allowance is positive.
    # Since Astar*R_B <= Astar*delta, that allowance cannot certify all
    # arbitrarily close approximate endpoint pairs. It is an allowance,
    # not a lower bound on the unknown actual error or on root separation.
    etaE = ball(qc + rc * hi)**3 * green
    etaE_actual_point = Qnew**3 * Egreen
    delta_resolution = etaE / Astar
    assert etaE > 0 and delta_resolution > 0
    # In fact even the *largest* separation allowed by the strip bound
    # is below etaE/Astar. Compare logarithms without forming exp(-10^3989).
    assert neg_log_delta_bound > -delta_resolution.log()

    # A direct global source-modulus test has gamma=1 and constant 2.
    # Even a positive improved gamma leaves a nonempty small diagonal:
    # at delta=exp(-(Astar+K+1)/gamma), its margin upper bound is <0.
    # Finite rational checks validate the dimensionless obstruction.
    diagonal_checks = 0
    for A in (F(10), F(100), F(10000)):
        for gamma in (F(1), F(1, 3), F(1, 97)):
            for K in (F(2), F(6), F(100)):
                L = (A + K + 1) / gamma
                assert A - gamma * L - K < 0
                diagonal_checks += 1

    result = {
        'condition': 'original actual Green, graph, fixed height and all-return window suppliers',
        'repo_input': 'efca014b0eff',
        'r503_certificate_sha256': hashlib.sha256((ROOT/'r503'/'transport.json').read_bytes()).hexdigest(),
        'corridor': [rat(lo), rat(hi)], 'corridor_width': ball(hi-lo).str(40),
        'farey_left': rat(F(a,c)), 'farey_right': rat(F(p,q)),
        'mediant': rat(new), 'sharp_minimum_denominator': str(c+q),
        'determinant': p*c-a*q, 'accelerated_common_decisions': steps,
        'dstar': rat(dstar), 'C': str(C),
        'uniform_exclusion_distance':rat(nu), 'minimal_admissible_K':str(Kmin),
        'R_over_C':ball(F(R,C)).str(60),
        'complete_loss_terms': [x.str(60) for x in loss_terms],
        'complete_loss': loss.str(70), 'loss_cap':169,
        'C_over_previous': ratio_C_old.str(40),
        'log10_Astar': (Astar.log()/log10).str(50),
        'log10_negative_log_separation_bound': (neg_log_delta_bound.log()/log10).str(50),
        'log10_negative_log_rotation_bound': (neg_log_rotation.log()/log10).str(50),
        'rotation_over_cusp_exponent':(neg_log_rotation/neg_log_delta_bound).str(60),
        'full_transported_F_at_mediant': Fnew.str(100),
        'transported_F_lower':Fnew.lower().str(60),
        'transported_F_upper':Fnew.upper().str(60),
        'necessary_straddling_width': w.str(60),
        'log10_straddling_width': (w.log()/log10).str(50),
        'log10_source_analytic_diameter_over_window': ((source_band/w).log()/log10).str(50),
        'source_transport_debit':tr.str(40),
        'uniform_green_majorant':green.str(40),
        'actual_complete_green_error':Egreen.str(40),
        'log10_E_green_allowance':(etaE.log()/log10).str(50),
        'log10_pointwise_actual_Green_scale':(etaE_actual_point.log()/log10).str(50),
        'log10_allowance_over_Astar':(delta_resolution.log()/log10).str(50),
        'supporting_exact_checks':exact_checks(),
        'positive_gamma_diagonal_checks':diagonal_checks,
        'new_source_grid_run':False, 'uniqueness_claimed':False,
        'kernel_verification_claimed':False,
    }
    output.write_text(json.dumps(result, indent=2)+'\n')
    for k in ('farey_left','farey_right','mediant','C','complete_loss',
              'log10_Astar','log10_negative_log_separation_bound',
              'log10_negative_log_rotation_bound','rotation_over_cusp_exponent',
              'full_transported_F_at_mediant','log10_straddling_width',
              'log10_source_analytic_diameter_over_window',
              'log10_E_green_allowance','log10_allowance_over_Astar',
              'supporting_exact_checks'):
        print(k, result[k])


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', type=Path, default=Path(__file__).with_suffix('.json'))
    args = ap.parse_args()
    run(args.output)
