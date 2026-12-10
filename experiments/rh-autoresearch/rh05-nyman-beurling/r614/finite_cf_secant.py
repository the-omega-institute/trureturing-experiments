"""Exact finite secant transport through a continued-fraction cylinder.

The lattice controls retain the original cutoff and endpoint conventions.
They support the written finite identities, not Lean or root exclusion.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()


def ck(value, label):
    assert value, label
    COUNT[label] += 1


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def frac(x):
    return x-floor(x)


def b2(x):
    x = frac(x)
    return x*x-x+F(1, 6)


def harmonic(n):
    return sum((F(1, k) for k in range(1, n+1)), F(0))


def rotation(x, n):
    return sum(((2*frac(k*x)-1)/k for k in range(1, n+1)), F(0))


def secant(y, z, n):
    return sum(((b2(k*z)-b2(k*y))/(k*k*(z-y))
                for k in range(1, n+1)), F(0))


def matrix(prefix):
    pp, p, qp, q = 0, 1, 1, 0
    for digit in prefix:
        pp, p, qp, q = p, digit*p+pp, q, digit*q+qp
    return p, pp, q, qp


def lattice_control(prefix, u, v):
    p, pp, q, qp = matrix(prefix)
    ck(p*qp-pp*q == -1, 'even_prefix_orientation')
    x = lambda t: (p*t+pp)/(q*t+qp)
    y, z = x(v), x(u)
    delta = z-y
    n = ceil(1/(2*delta))
    Du, Dv = q*u+qp, q*v+qp
    ck(delta == (v-u)/(Du*Dv), 'full_physical_gap')
    ck(F(1, 2) <= n*delta < 1, 'literal_pair_cutoff')
    actual = set()
    for k in range(1, n+1):
        if floor(k*z) != floor(k*y):
            ck(floor(k*z)-floor(k*y) == 1, 'binary_actual_crossing_mask')
            actual.add((floor(k*z), k))
    recovered = set()
    cone = []
    unilateral = F(0)
    signed = F(0)
    bins = {}
    rays = {}
    for b in range(1, floor(n/Du)+1):
        amin = max(b+1, ceil(b*u))
        amax = min(ceil(b*v)-1, (n-qp*b)//q)
        for a in range(amin, amax+1):
            height = q*a+qp*b
            numerator = p*a+pp*b
            c = F(numerator, height)
            ck(y < c <= z and height <= n, 'exact_half_open_lattice_support')
            ck(c == x(F(a, b)), 'all_integer_chart_image')
            recovered.add((numerator, height))
            cone.append((a, b))
            term = (a-b*u)/height**2
            unilateral += term
            coefficient = (2*q*u*v+qp*(u+v))*b-(q*(u+v)+2*qp)*a
            signed_term = coefficient/((v-u)*height**2)
            signed += signed_term
            ck(signed_term == (2*c-y-z)/(delta*height),
               'signed_weight_full_denominators')
            j, r = divmod(a, b)
            bins[j] = bins.get(j, F(0))+term
            if r == 0:
                ck(u <= j < v, 'rational_boundary_ray_allocation')
                rays[j] = rays.get(j, F(0))+term
            else:
                # One Euclidean step t=j+1/s; new coordinates (b,r).
                pn, ppn, qn, qpn = j*p+pp, p, j*q+qp, q
                ck(pn*qpn-ppn*qn == 1, 'recursive_orientation_flip')
                ck(height == qn*b+qpn*r, 'recursive_physical_height')
                ck(c == F(pn*b+ppn*r, qn*b+qpn*r),
                   'recursive_same_crossing')
    ck(recovered == actual, 'complete_all_lattice_multiplicity_unfolding')
    truth = secant(y, z, n)
    ck(truth == rotation(y, n)+n*delta-2*Dv/(v-u)*unilateral,
       'all_lattice_unilateral_secant')
    ck(truth == (rotation(y, n)+rotation(z, n))/2+signed,
       'all_lattice_signed_secant')
    ck(sum(bins.values(), F(0)) == unilateral,
       'complete_integer_tail_partition')
    for j in range(ceil(u), ceil(v)):
        expected = F(j-u, (j*q+qp)**2)*harmonic(n//(j*q+qp))
        ck(rays.get(j, F(0)) == expected, 'exact_retained_boundary_harmonic')
    return {'prefix': prefix, 'u': str(u), 'v': str(v), 'N': n,
            'crossings_with_multiplicity': len(cone),
            'integer_bins': sorted(bins), 'boundary_rays': sorted(rays),
            'Sigma': str(truth)}


def abel_control():
    for x in [F(0), F(2, 7), F(1, 2), F(31, 29)]:
        for start in [0, 1, 3, 20]:
            for length in [1, 2, 3, 8, 17]:
                partial = [F(0)]
                for k in range(1, length+1):
                    partial.append(partial[-1]+2*frac((start+k)*x)-1)
                direct = sum(((2*frac((start+k)*x)-1)/(start+k)
                              for k in range(1, length+1)), F(0))
                abel = partial[length]/(start+length)
                abel += sum((partial[k]/((start+k)*(start+k+1))
                             for k in range(1, length)), F(0))
                ck(direct == abel, 'signed_actual_phase_abel_block')
    y, mid, z = F(0), F(1, 8), F(1, 4)
    global_n = ceil(1/(2*(z-y)))
    parent = secant(y, z, global_n)
    fixed = ((mid-y)*secant(y, mid, global_n)
             +(z-mid)*secant(mid, z, global_n))/(z-y)
    reset = ((mid-y)*secant(y, mid, ceil(1/(2*(mid-y))))
             +(z-mid)*secant(mid, z, ceil(1/(2*(z-mid)))))/(z-y)
    ck(parent == fixed == -1, 'one_global_cutoff_subdivision')
    ck(reset == -F(13, 12) and reset != parent, 'child_reset_counterexample')
    return {'parent_N': global_n, 'global_cutoff_value': str(parent),
            'child_reset_value': str(reset)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def physical_prefix():
    from flint import arb, ctx
    ctx.prec = 1024
    ab = lambda value: arb(value.numerator)/value.denominator
    inp_path = ROOT/'r519/input.json'
    band_path = ROOT/'r611/native_child.json'
    inp = json.loads(inp_path.read_text())
    band = json.loads(band_path.read_text())
    ck(sha(inp_path) == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'original_fixed_input')
    ck(band['new_common_cf_length'] == 2828, 'actual_retained_stage')
    center = band['centers'][-1]
    q, qp = int(center['q']), int(center['qprev'])
    r = F(*map(int, center['r']))
    integer = int(inp['chart_integer'])
    p = (r-integer)*q
    ck(p.denominator == 1, 'actual_fractional_chart_numerator')
    p = p.numerator
    pp, remainder = divmod(p*qp+1, q)
    ck(remainder == 0 and p*qp-pp*q == -1, 'actual_even_chart_determinant')
    lo, hi = [F(*map(int, row)) for row in band['original_root_band']]
    tail = lambda x: (1/(q*(x-r))-qp)/q
    u, v = tail(hi), tail(lo)
    ck(3 < u < 4 < 7 < v < 8, 'actual_five_possible_integer_bins')
    x = lambda t: integer+(p*t+pp)/(q*t+qp)
    ck(x(u) == hi and x(v) == lo, 'exact_retained_band_inverse')
    ck(hi-lo == (v-u)/((q*u+qp)*(q*v+qp)), 'actual_full_denominator_band')
    lower, upper = lo-integer, hi-integer
    digits = []
    while lower > 0:
        inverse_lower, inverse_upper = 1/upper, 1/lower
        first, last = floor(inverse_lower), floor(inverse_upper)
        if first != last:
            break
        digits.append(first)
        lower, upper = inverse_lower-first, inverse_upper-first
    ck(len(digits) == 2828, 'common_prefix_recomputed_from_original_band')
    pcheck, ppcheck, qcheck, qpcheck = matrix([0]+digits)
    ck((pcheck, ppcheck, qcheck, qpcheck) == (p, pp, q, qp),
       'all_original_prefix_columns_recomputed')
    digit_budget = sum(digits)+len(digits)
    ck(2*(hi-lo)*(q+qp) < 1, 'every_prefix_BM_cutoff_admissible')
    # The combined secant error is <=5*budget/(4*N), and 1/N<=2*Delta.
    cf_debit = F(5, 2)*digit_budget*(hi-lo)
    source = json.loads((ROOT/'r611/refined_source.json').read_text())
    ck(len(source['error_components']) == 14, 'all_fourteen_source_allowances')
    ck(band['both_original_equations_and_literal_N_preserved'],
       'prior_conditional_pair_scope_unchanged')
    ck(not band['original_pair_exclusion_claimed'], 'no_inherited_exclusion')
    def ball(x):
        return x.str(60, more=True)
    return {'input_sha256': sha(inp_path), 'band_sha256': sha(band_path),
            'source_sha256': sha(ROOT/'r611/refined_source.json'),
            'stage': 2828, 'q_bits': q.bit_length(), 'qprev_bits': qp.bit_length(),
            'q_log10': ball(arb(q).log()/arb(10).log()),
            'containing_tail_lower': ball(ab(u)),
            'containing_tail_upper': ball(ab(v)),
            'containing_width_log10': ball(ab(hi-lo).log()/arb(10).log()),
            'partial_quotient_sum': sum(digits),
            'prefix_inverse_alpha_budget': digit_budget,
            'combined_CF_error_uniform_upper': ball(ab(cf_debit)),
            'possible_integer_bins': [3, 4, 5, 6, 7],
            'allowance_keys': list(source['error_components']),
            'actual_endpoints_or_N_acquired': False}


def bm_controls():
    import sympy as sp
    x, a, b, d = sp.symbols('x a b d')
    ck(sp.cancel(-x*a*a/2-b*b/(2*x)+a*b+(b-x*a)**2/(2*x)) == 0,
       'BM_complete_tail_negative_square')
    ck(sp.expand(d*(d+x-1)+(1-x)**2/4-(d-(1-x)/2)**2) == 0,
       'BM_endpoint_polynomial_exact_minimum')
    ck(sp.expand(x-d*(d+x-1)-(1-d)*(d+x)) == 0,
       'BM_endpoint_polynomial_exact_maximum')
    for xx in [F(k, 31) for k in range(1, 31)]:
        ck(F(1, 2)+(1-xx)**2/8 <= F(5, 8), 'BM_signed_lower_constant')
        ck(((1-xx)**2+xx)/2 <= F(1, 2), 'BM_signed_upper_constant')
        for theta in [F(0), F(1, 5), F(1, 2), F(1)]:
            dd = -xx+(1+xx)*theta
            ck(-(1-xx)**2/4 <= dd*(dd+xx-1) <= xx,
               'BM_complete_endpoint_domain')
    for initial in [F(2, 7), F(8, 13), F(13, 31), F(31, 73)]:
        for n in [2, 7, 31, 80]:
            alpha, cutoff, beta = initial, F(n), F(1)
            source = rotation(initial, n)
            j_initial = sum((F(1, m) for m in range(1, n+1)
                             if (m*initial).denominator == 1), F(0))
            expansion = F(0)
            step = 0
            while alpha > 0:
                def normalized(xx, vv):
                    return sum(((2*frac(m*xx)-1+
                                 int((m*xx).denominator == 1))/m
                                for m in range(1, floor(vv)+1)), F(0))
                following = frac(1/alpha)
                next_cutoff = alpha*cutoff
                forcing = (normalized(alpha, cutoff)
                           +alpha*normalized(following, next_cutoff))
                expansion += (-1)**step*beta*forcing
                beta *= alpha
                step += 1
                terminal = (-1)**step*beta*normalized(following, next_cutoff)
                ck(source == expansion+terminal-j_initial,
                   'finite_CF_rational_corrections_telescope')
                ck(cutoff == n*(beta/alpha), 'actual_moving_cutoff_product')
                alpha, cutoff = following, next_cutoff


def main():
    controls = []
    for prefix in [[0, 1, 2], [0, 2, 1], [2, 1, 2], [0, 3, 1]]:
        for u, v in [(F(7, 5), F(13, 5)), (F(2), F(4)),
                     (F(16, 5), F(36, 5)), (F(5, 2), F(21, 8))]:
            controls.append(lattice_control(prefix, u, v))
    reset = abel_control()
    bm_controls()
    geometry = physical_prefix()
    result = {'scope': 'exact finite identities and retained geometry; not Lean',
              'program_sha256': sha(Path(__file__)),
              'trureturing_observation_pin': '77632b6380ddd7c1388f4e2a55d846fcadc41bc9',
              'finite_reciprocity_source': {
                  'url': 'https://arxiv.org/pdf/1807.05719v1',
                  'pdf_sha256': '32bda8c415fd8b4ec294e861098ff2fecb1b6683e8d392247da588f9d319f907',
                  'definition': 'printed p17 equation31',
                  'identity': 'printed p18 Proposition8 equations34-35',
                  'B1_at_integers': 0,
                  'signed_epsilon_bounds': ['-5/(8*x*v)', '1/(2*x*v)'],
                  'signed_bounds_source': 'derived from the six exact source terms'},
              'assertions': dict(COUNT), 'total_assertions': sum(COUNT.values()),
              'lattice_controls': controls, 'global_cutoff_regression': reset,
              'original_geometry': geometry,
              'original_pair_exclusion_claimed': False,
              'Lean_verification_claimed': False, 'verified_metric_delta': 0}
    (HERE/'finite_cf_secant.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items()
                      if k not in ('lattice_controls', 'original_geometry')}, indent=2))


if __name__ == '__main__':
    main()
