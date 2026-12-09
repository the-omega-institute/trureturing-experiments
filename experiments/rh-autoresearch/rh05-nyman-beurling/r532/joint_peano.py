"""Exact finite joint Bernoulli Peano acquisition with complete tail bounds.

These computations support written mathematics; they are not Lean acceptance
or certificates for an acquired physical root pair.
"""

from collections import Counter
from fractions import Fraction as F
from math import floor, gcd
from pathlib import Path
import hashlib
import importlib.util
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(30000)
ctx.prec = 192
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def check(ok, name):
    assert ok, name
    COUNTS[name] += 1


def b(x):
    x = F(x)
    v = x-floor(x)
    return v*v-v+F(1, 6)


def ball(x):
    x = F(x)
    return arb(x.numerator)/x.denominator


def old_module():
    spec = importlib.util.spec_from_file_location('r531_lattice', HERE.parent/'r531/signed_lattice.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def variation(s, theta):
    return (2*(abs(2*theta+1)+(theta+1)**2+theta**2)/s
            +4*(abs(theta+1)+abs(theta))/s**2+F(1, 2)/s**3)


def crossing_nodes(u, c, lo, hi):
    if not c:
        return []
    left, right = sorted((u+c*lo, u+c*hi))
    return [(F(k)-u)/c for k in range(floor(left)-1, floor(right)+2)
            if lo < (F(k)-u)/c < hi]


def numerator_coeff(u, c, mid):
    v = u-floor(u+c*mid)
    return c*c, c*(2*v-1), v*v-v+F(1, 6)


def p_value(r, q, n, delta, s):
    h = q*delta
    return h*h/2*(b(s/h-F(n+r, q))-b(F(-r, q)))


def g_value(u, alpha, beta, s):
    return (b(u+alpha*s)-b(u+beta*s))/s**2


def directional_derivative(u, c, s):
    v = u+c*s
    k = floor(v)
    if c < 0 and v == k:
        k -= 1
    return c*(2*(v-k)-1)


def g_derivative(u, alpha, beta, s):
    return ((directional_derivative(u, alpha, s)-directional_derivative(u, beta, s))/s**2
            -2*g_value(u, alpha, beta, s)/s)


def integrate_ac(a, q, n, delta, theta, stop):
    """Integrate P*g''_ac with rational polynomial coefficients and Arb logs."""
    start, h = n*delta, q*delta
    alpha, beta = theta+1, theta
    total = arb(0)
    pieces = 0
    for r in range(1, q+1):
        u = F(a*(n+r), q)
        shift = F(n+r, q)
        nodes = sorted(set([start, stop]+crossing_nodes(u, alpha, start, stop)
                           +crossing_nodes(u, beta, start, stop)
                           +crossing_nodes(-shift, 1/h, start, stop)))
        for left, right in zip(nodes, nodes[1:]):
            mid = (left+right)/2
            ra, rb = numerator_coeff(u, alpha, mid), numerator_coeff(u, beta, mid)
            r1, r0 = ra[1]-rb[1], ra[2]-rb[2]
            v = -shift-floor(mid/h-shift)
            p2, p1 = F(1, 2), h*(2*v-1)/2
            p0 = h*h/2*(v*v-v+F(1, 6)-b(F(-r, q)))
            # g=r2+r1/s+r0/s^2, so g''_ac=2*r1/s^3+6*r0/s^4.
            coeff = [2*r1*p2, 2*r1*p1+6*r0*p2,
                     2*r1*p0+6*r0*p1, 6*r0*p0]
            value = ball(coeff[0])*ball(right/left).log()
            value += sum((ball(coeff[k]*(left**(-k)-right**(-k))/k)
                          for k in range(1, 4)), arb(0))
            total -= value/q
            pieces += 1
            for sample in [(2*left+right)/3, (left+2*right)/3]:
                actual = (b(u+alpha*sample)-b(u+beta*sample))/sample**2
                poly = ra[0]-rb[0]+r1/sample+r0/sample**2
                check(actual == poly, 'literal_piece_polynomial')
                pp = p2*sample**2+p1*sample+p0
                check(pp == p_value(r, q, n, delta, sample), 'literal_peano_polynomial')
    return total, pieces


def atoms_reciprocal(a, q, n, delta, c, stop):
    if c == 0:
        return F(0), F(0), 0
    t, sign = abs(c), 1 if c > 0 else -1
    inverse = pow(a, -1, q) if q > 1 else 0
    xi = 1/(q*q*t*delta)+F(sign*inverse, q)
    first, last = floor(q*t*n*delta), floor(q*t*stop)
    factor = q**3*delta**2*t**3
    value = factor*sum(((b(j*xi)-b(F(sign*inverse*j+n, q)))/j**2
                        for j in range(first+1, last+1)), F(0))
    # Sum_{j>last} j^-2 <= 1/last, or <=2 at last=0.
    radius = factor/4*(F(1, last) if last else F(2))
    return value, radius, last-first


def atoms_residues(a, q, n, delta, c, stop):
    if not c:
        return F(0)
    start = n*delta
    total = F(0)
    for r in range(1, q+1):
        u = F(a*(n+r), q)
        left, right = sorted((u+c*start, u+c*stop))
        for k in range(floor(left)-1, floor(right)+2):
            s = (F(k)-u)/c
            if start < s <= stop:
                total += 2*abs(c)*p_value(r, q, n, delta, s)/(q*s*s)
    return total


def integrate_g(u, alpha, beta, lo, hi):
    total = arb(0)
    nodes = sorted(set([lo, hi]+crossing_nodes(u, alpha, lo, hi)
                       +crossing_nodes(u, beta, lo, hi)))
    for left, right in zip(nodes, nodes[1:]):
        mid = (left+right)/2
        aa, bb = numerator_coeff(u, alpha, mid), numerator_coeff(u, beta, mid)
        r2, r1, r0 = (aa[k]-bb[k] for k in range(3))
        total += ball(r2*(right-left)+r0*(1/left-1/right))
        total += ball(r1)*ball(right/left).log()
    return total


def finite_euler_check(a, q, n, delta, theta, stop, partial, old):
    start, h = n*delta, q*delta
    alpha, beta = theta+1, theta
    x, z = F(a, q)+beta*delta, F(a, q)+alpha*delta
    direct = sum(((b(k*z)-b(k*x))/(delta*k*k)
                  for k in range(n+1, floor(stop/delta)+1)), F(0))
    mean = integrate_g(F(0), q*alpha, q*beta, start, stop)/(q*q)
    boundary = F(0)
    for r in range(1, q+1):
        u, shift = F(a*(n+r), q), F(n+r, q)
        pp = p_value(r, q, n, delta, stop)
        # right derivative: floor at the integer lattice gives the right side.
        pv = stop/h-shift-floor(stop/h-shift)
        pd = h*(pv-F(1, 2))
        boundary += (pp*g_derivative(u, alpha, beta, stop)
                     -pd*g_value(u, alpha, beta, stop))/q
    alternate = ball(direct-old.corrector(a, q, n, delta, theta)-boundary)-mean
    check(partial.overlaps(alternate), 'finite_joint_euler_identity_including_right_endpoint')
    return alternate


def exact_regroup_tests():
    for q in range(1, 14):
        for a in range(q):
            if gcd(a, q) != 1:
                continue
            for n in [1, 3, 10]:
                delta = F(1, 2*n)
                for c in [F(-3), F(-1), F(-1, 2), F(0), F(1, 3), F(1), F(3)]:
                    for stop in [F(1), F(5, 3)]:
                        got, _, _ = atoms_reciprocal(a, q, n, delta, c, stop)
                        want = atoms_residues(a, q, n, delta, c, stop)
                        check(got == want, 'exact_cusp_reciprocity_vs_residue_enumeration')


def general_joint_tests(old):
    for a, q, n in [(0, 1, 3), (1, 2, 4), (2, 3, 5)]:
        delta = F(1, 2*n)
        for theta in [F(-1), F(-1, 2), F(0), F(1, 3)]:
            for stop in [F(1), F(11, 7)]:
                ac, _ = integrate_ac(a, q, n, delta, theta, stop)
                plus = atoms_reciprocal(a, q, n, delta, theta+1, stop)[0]
                minus = atoms_reciprocal(a, q, n, delta, theta, stop)[0]
                partial = ac+ball(plus-minus)
                finite_euler_check(a, q, n, delta, theta, stop, partial, old)
                x = F(a, q)+theta*delta
                direct = ((old.rational_source_tail(x+delta, n)-old.rational_source_tail(x, n))/ball(delta)
                          -old.integral_mean(old.profile_module(), q, n*delta, theta)
                          -ball(old.corrector(a, q, n, delta, theta)))
                radius = delta**2*q*q*variation(stop, theta)/8
                check((partial+arb(0, ball(radius))).contains(direct),
                      'general_joint_full_tail_with_zero_or_negative_frequencies')


def original_cutoff_resonance(old):
    for q in range(2, 130, 2):
        n, delta, theta = q//2, F(1, q), F(-1)
        k = old.corrector(1, q, n, delta, theta)
        lower = q*sum((F(j, q)*(1-F(j, q))/((q+j)**2)
                       for j in range(1, q+1)), F(0))
        exact_lower = F(q*q-1, 24*q*q)
        check(k == F(1, 2*q), 'original_cutoff_resonant_endpoint_corrector')
        check(lower >= exact_lower >= F(1, 32), 'resonant_uniform_positive_error_floor')
        check(n*delta == F(1, 2) and q*delta == 1,
              'resonant_original_cutoff_and_fixed_mesh')
        check(variation(n*delta, theta) == 28,
              'resonant_variation_normalization')
        if q in [2, 4, 8]:
            direct = ((old.rational_source_tail(F(1, q), n)-old.rational_source_tail(F(0), n))/ball(delta)
                      -old.integral_mean(old.profile_module(), q, n*delta, theta)-ball(k))
            check(direct < -ball(exact_lower), 'complete_resonant_source_error_below_negative_floor')


def fixture(a, old):
    q, n, delta, theta, stop = 3, 100, F(1, 200), F(-1, 2), F(20)
    ac, pieces = integrate_ac(a, q, n, delta, theta, stop)
    plus, plusrad, pc = atoms_reciprocal(a, q, n, delta, theta+1, stop)
    minus, minusrad, mc = atoms_reciprocal(a, q, n, delta, theta, stop)
    atom = plus-minus
    partial = ac+ball(atom)
    radius = delta**2*q*q*variation(stop, theta)/8
    full = partial+arb(0, ball(radius))
    finite_euler_check(a, q, n, delta, theta, stop, partial, old)
    x = F(a, q)+theta*delta
    direct = ((old.rational_source_tail(x+delta, n)-old.rational_source_tail(x, n))/ball(delta)
              -ball(old.corrector(a, q, n, delta, theta)))
    check(full.contains(direct), 'joint_complete_peano_encloses_independent_hurwitz_tail')
    sign = -1 if a == 1 else 1
    check(sign*full > 0, 'complete_joint_remainder_strict_sign')
    check((-sign)*(ball(atom)+arb(0, ball(plusrad+minusrad))) > 0,
          'complete_paired_atom_has_opposite_sign')
    return {'a': a, 'q': q, 'N': n, 'delta': str(delta), 'theta': str(theta),
            'stop': str(stop), 'continuous_pieces': pieces, 'atom_count': pc+mc,
            'continuous_partial': ac.str(28), 'atom_partial_exact': str(atom),
            'atom_partial': ball(atom).str(28), 'atom_full_tail_radius': str(plusrad+minusrad),
            'joint_partial': partial.str(28), 'joint_full_tail_radius': str(radius),
            'joint_full_interval': full.str(28), 'independent_complete': direct.str(28)}


def decade(x):
    k = len(str(x.numerator))-len(str(x.denominator))
    return k-(x < F(10)**k)


def physical_diagnostic():
    source = HERE.parent/'r529/review/scale_review.json'
    data = json.loads(source.read_text())
    a, q = map(int, data['minimum_fraction'])
    width = F(*map(int, data['physical_phase_width']))
    stop = F(20)
    radius = width**2*q*q*variation(stop, F(-1, 2))/8
    n = -(-width.denominator//(2*width.numerator))
    events = 2*(floor(q*stop/2)-floor(q*n*width/2))
    lattice_nodes = floor(stop/width)-n
    sufficient_stop = F(1, 2)
    while width**2*q**4*variation(sufficient_stop, F(-1, 2))/4 >= 1:
        sufficient_stop *= 2
    sufficient_events = 2*(floor(q*sufficient_stop/2)-floor(q*n*width/2))
    check(width**2*q**4*variation(sufficient_stop, F(-1, 2))/4 < 1,
          'physical_omitted_tail_below_global_profile_cap_at_sufficient_stop')
    check(events > 10**1423, 'physical_fixture_requires_more_than_10pow1423_cusp_events')
    return {'scope': 'box-resolution source diagnostic; no physical endpoint pair acquired',
            'q_digits': len(str(q)), 'stop': str(stop), 'joint_tail_radius_decade': decade(radius),
            'tail_radius_over_profile_cap_decade': decade(radius*2*q*q),
            'cusp_event_count_decade': len(str(events))-1,
            'peano_lattice_node_count_decade': len(str(lattice_nodes))-1,
            'first_dyadic_stop_below_profile_cap': str(sufficient_stop),
            'cusp_event_count_at_sufficient_stop_decade': len(str(sufficient_events))-1,
            'scale_source_sha256': hashlib.sha256(source.read_bytes()).hexdigest()}


def main():
    exact_regroup_tests()
    old = old_module()
    general_joint_tests(old)
    original_cutoff_resonance(old)
    rows = [fixture(a, old) for a in [1, 2]]
    diagnostic = physical_diagnostic()
    result = {'scope': 'finite exact/interval support, not Lean or physical-root verification',
              'counts': dict(COUNTS), 'assertions': sum(COUNTS.values()),
              'fixtures': rows, 'physical_diagnostic': diagnostic,
              'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'metric_delta': 0}
    (HERE/'joint_peano.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
