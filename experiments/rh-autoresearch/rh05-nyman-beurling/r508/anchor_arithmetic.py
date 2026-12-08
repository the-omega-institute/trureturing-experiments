"""Fixed-height rational-anchor arithmetic and complete coefficient costs.

Supporting exact algebra and directed arithmetic; no Lean/kernel result or
actual residual evaluation. Large fractions are rebuilt from existing inputs.
"""
import hashlib
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

import sympy as S
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ROOT = Path(__file__).resolve().parent.parent
COUNT = 0


def check(value):
    global COUNT
    assert value
    COUNT += 1


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def algebra():
    b, d, y = S.symbols('b d y', positive=True)
    U, V = b*y+1, d*y+2
    h = S.sqrt(U*V)
    c0 = S.sqrt(b*d)
    a = (U+V)/(2*h)-(b+d)/(2*c0)
    R = (d*d-b*b)*y+2*d-b
    check(S.factor(b*d*(U+V)**2-(b+d)**2*U*V+(d-2*b)*R) == 0)
    check(S.simplify(a*(2*h*c0*((U+V)*c0+(b+d)*h))+(d-2*b)*R) == 0)
    k, astar, z = S.symbols('k astar z', real=True)
    kstar = -z/astar
    check(S.expand(astar*(k-kstar)-(astar*k+z)) == 0)
    # A single chosen error can vanish while the two-error determinant survives.
    a1, a2, z1, z2 = S.symbols('a1 a2 z1 z2', nonzero=True)
    e1, e2 = a1*k+z1, a2*k+z2
    J = a2*z1-a1*z2
    check(S.expand(a2*e1-a1*e2-J) == 0)
    check(S.simplify(e1.subs(k, -z1/a1)) == 0)
    check(S.simplify(e2.subs(k, -z1/a1)+J/a1) == 0)


def finite_checks():
    X = S.symbols('X')
    # The integer polynomial certifying m/(1-zeta_m) is integral.
    for m in range(2, 33):
        polynomial = -sum(j*X**j for j in range(1, m))
        check(S.rem((1-X)*polynomial-m, S.cyclotomic_poly(m, X), X) == 0)
    # All prime-power factors in phi(n)^2/n are >=1 except p^a=2,
    # whose contribution is 1/2; this exact sweep includes that boundary.
    for n in range(1, 257):
        phi = int(S.totient(n))
        check(2*phi*phi >= n)
        if n % 4 == 0:
            check(phi*phi >= n)
    for b in (2, 1000):
        for sigma in (-1, 1):
            d = 2*b+sigma
            for y in (F(4), F(17, 4), F(23, 3), F(10001, 7)):
                U, V = b*y+1, d*y+2
                H, c0 = ball(U*V).sqrt(), arb(b*d).sqrt()
                direct = (ball(U)+ball(V))/(2*H)-(b+d)/(2*c0)
                R = (d*d-b*b)*y+2*d-b
                stable = -sigma*ball(R)/(2*H*c0*((ball(U)+ball(V))*c0+(b+d)*H))
                check((direct-stable).contains(0))
                check(sigma*stable < 0)
                p, q = b*y.numerator+y.denominator, d*y.numerator+2*y.denominator
                check(math.gcd(p, q) == 1)
                check(F(p, q) == U/V)


def height_bounds(p, q):
    """Valid upper bounds for absolute logarithmic Weil heights."""
    lpq = arb(p*q).log()
    log2 = arb(2).log()
    hx = arb(p+q).log()+log2+lpq/2
    hb = arb(max(1, abs(q-p))).log()+log2+lpq/2
    hw = 2*lpq+arb(p*p+q*q).log()
    hz = hw+log2+lpq/2
    return hx, hb, hw, hz


def actual_cost():
    raw_chart = (ROOT/'r502/input.json').read_bytes()
    raw_strip = (ROOT/'r504/farey_strip.json').read_bytes()
    inp, old = json.loads(raw_chart), json.loads(raw_strip)
    anchor = F(*(int(v) for v in old['mediant']))
    qc, rc = int(inp['chart_q']), int(inp['chart_r'])
    pp, prev = int(inp['chart_P']), int(inp['chart_Pprev'])
    check(prev*qc-pp*rc == 1)
    Q = qc+rc*anchor
    y = int(inp['chart_integer'])+(pp+prev*anchor)/Q
    b, d, sigma = int(inp['b']), int(inp['d']), int(inp['sigma'])
    check(d == 2*b+sigma and sigma == 1)
    A, B = y.numerator, y.denominator
    p, q = b*A+B, d*A+2*B
    check(math.gcd(p, q) == 1)
    check(F(p, q) == (b*y+1)/(d*y+2))
    check(d*p-b*q == sigma*B)
    U, V = b*y+1, d*y+2
    H, c0 = ball(U*V).sqrt(), arb(b*d).sqrt()
    R = (d*d-b*b)*y+2*d-b
    # This stable expression avoids subtracting nearly equal square roots.
    ckappa = ball(Q)**3*ball(U*V)*ball(R)/(c0*((ball(U)+ball(V))*c0+(b+d)*H))
    check(ckappa > 0)
    ln10 = arb(10).log()
    C, W = 7*arb.pi()**2/162, arb.pi()**2/24
    Astar = (arb(old['log10_Astar'])*ln10).exp()
    slope = Astar-arb(97)/32*W
    lo, hi = (F(*(int(v) for v in pair)) for pair in old['corridor'])
    left, right = anchor-lo, hi-anchor
    qa = anchor.denominator
    Dq = 2*(1+arb(qa).log())+(2*arb(qa).log()+1)/qa
    Lambda = qa*(slope-Dq)-qa*ball(left)/2-C*qa**4*ball(left)**2
    check(slope-Dq-C*qa**3*ball(right)**2 > 0)
    negative_log_gap_cap = Lambda+1+arb(qa).log()+ckappa.log()
    loglog_cap = negative_log_gap_cap.log()/ln10
    check(arb('3987.76880046055823') < loglog_cap < arb('3987.76880046055824'))
    M = math.lcm(4, b, d, p, q)
    check(all(M % n == 0 for n in (4, b, d, p, q)))
    # Since 4 divides M, every prime-power factor in phi(M)^2/M is >=1.
    # This is a degree bound for the specified ambient field only.
    check(M % 4 == 0)
    log_degree_floor = arb(M).log()/(2*ln10)
    log_Lambda = Lambda.log()/ln10
    log_ratio_floor = log_degree_floor-log_Lambda
    check(log_ratio_floor > 5)
    hx, hb, hw, hz = height_bounds(p, q)
    hx0, hb0, hw0, hz0 = height_bounds(b, d)
    ha = hx+hx0+arb(2).log()
    coefficients = (hb+ha, hb0+ha, hz+hz0+arb(2).log()+ha)
    check(all(v > 0 for v in coefficients))
    physical_coefficient = ckappa/ball(Q)**3
    Flo, Fhi = arb(old['transported_F_lower']), arb(old['transported_F_upper'])
    gaplo, gaphi = -Fhi/physical_coefficient, -Flo/physical_coefficient
    check(gaplo < 0 < gaphi)
    check(negative_log_gap_cap > -gaphi.log())
    return {
        'input_r502_sha256': hashlib.sha256(raw_chart).hexdigest(),
        'input_r504_sha256': hashlib.sha256(raw_strip).hexdigest(),
        'source_anchor': [str(anchor.numerator), str(anchor.denominator)],
        'physical_p_digits': len(str(p)),
        'physical_q_digits': len(str(q)),
        'physical_p_bits': p.bit_length(),
        'physical_q_bits': q.bit_length(),
        'physical_fraction_sha256': hashlib.sha256(f'{p}/{q}'.encode()).hexdigest(),
        'ambient_root_unity_order_digits': len(str(M)),
        'log10_y': str(ball(y).log()/ln10),
        'log10_abs_E_kappa_coefficient': str(ckappa.log()/ln10),
        'log10_Lambda': str(log_Lambda),
        'log10_negative_log_critical_constant_gap_cap': str(loglog_cap),
        'log10_ambient_degree_lower_bound': str(log_degree_floor),
        'ambient_degree_over_Lambda_lower_bound': str((log_ratio_floor*ln10).exp()),
        'cotangent_sum_Weil_height_upper_bound': str(hw),
        'critical_constant_log_coefficient_height_upper_bounds': [str(v) for v in coefficients],
        'inherited_sigma_times_kappa_star_minus_kappa_lower': str(gaplo),
        'inherited_sigma_times_kappa_star_minus_kappa_upper': str(gaphi),
        'inherited_gap_interval_log10_width': str((gaphi-gaplo).log()/ln10),
        'inherited_gap_interval_contains_complete_necessary_strip': True,
        'ambient_field': 'Q(zeta_M,sqrt(p*q),sqrt(b*d)); M=lcm(4,p,q,b,d)',
        'ambient_degree_bounds': 'phi(M)<=degree<=4*phi(M); phi(M)>=sqrt(M) since 4 divides M',
        'minimal_coefficient_field_degree_computed': False,
        'ambient_totient_factored_or_computed': False,
        'actual_anchor_residual_evaluated': False,
        'applicable_effective_single_anchor_lower_bound_supplied': False,
    }


def main():
    ctx.prec = 320
    algebra()
    finite_checks()
    actual = actual_cost()
    result = {
        'scope': 'written mathematics with supporting exact/directed checks; no Lean verification',
        'repo_input': '41db7139f41f9811516f0416d82343b6b637222e',
        'single_anchor_kappa_coefficient_nonzero': True,
        'single_anchor_pure_algebraic_log_reduction': False,
        'two_anchor_elimination_bounds_joint_errors_only': True,
        'critical_constant_gap': '0<sigma*(kappa_star-kappa)<exp(-Lambda-1)/(q_anchor*Ckappa)',
        'actual_cost': actual,
        'supporting_assertions': COUNT,
        'uniqueness_claimed': False,
    }
    output = Path(__file__).with_suffix('.json')
    output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
