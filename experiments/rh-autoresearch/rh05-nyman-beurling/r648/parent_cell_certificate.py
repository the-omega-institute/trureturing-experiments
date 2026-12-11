"""Complete parent enclosure, two-coset accounting and next-chart geometry.

These finite directed/exact checks do not prove the infinite physical
reconstruction, a twentieth-integral return or original-pair exclusion.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()


def ck(v, label):
    assert v, label
    COUNT[label] += 1


def read(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def st(x, n=180): return x.str(n, more=True)
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def main():
    ctx.prec = 60000
    old, src, band = [read(p) for p in ('r647/refined_source.json', 'r648/refined_source.json',
                                      'r648/fixed_parent_level.json')]
    ck(src['program_sha256'] == sha(HERE/'even_left_extension.py'), 'executed_acquisition_program')
    ck(band['program_sha256'] == sha(ROOT/'r647/odd_left_extension.py'), 'reused_unchanged_physical_consumer')
    ck(band['source_sha256'] == sha(HERE/'refined_source.json'), 'literal_new_source_hash')
    for p, h in src['dependency_sha256'].items():
        ck(sha(ROOT/p) == h, 'exact_executed_dependency_hash')
    for k, v in old['error_components'].items():
        ck(arb(src['error_components'][k]) > 0, 'all_twenty_debits_positive')
        if k not in ('left', 'odd_left'):
            ck(src['error_components'][k] == v, 'other_eighteen_debits_byte_exact')
    ck(src['reverse_conversion_explicit_radius'] == old['reverse_conversion_explicit_radius'],
       'actual_reverse_conversion_metadata_unchanged')
    ck(arb(src['finite_grid']).rad() >= arb(old['finite_grid']).rad(),
       'inherited_serialized_finite_radius_retained')
    tail = sum((arb(src['error_components'][k]) for k in ('left', 'odd_left')), arb(0))
    ck(arb('9.14e-293') < tail < arb('9.141e-293'), 'complete_two_coset_remainder_outward_range')
    lo, hi = map(arb, band['same_T0_parent_level_bounds'])
    jl, ju = map(arb, band['actual_J_band'])
    ck(arb('1.594e-291') < lo < hi < arb('3.820e-290'), 'actual_parent_complete_outward_sign')
    ck(band['parent_level_separated'] and band['parent_endpoint_root_excluded']
       and band['parent_straddle_excluded'], 'conditional_parent_exclusions')
    ck(ab(Q(21,10)) < jl < ju < ab(Q(19,9)), 'both_same_original_roots_in_upper_J_cell')
    ck(not band['original_pair_excluded'] and not band['physical_realization_verified']
       and not band['Lean_acceptance_claimed'], 'unproved_boundaries_retained')
    ck(band['complete_integral_terms'] == 18 and band['raw_offsets'] == 8
       and band['all_twenty_obligations_retained'], 'all_current_return_terms_and_obligations')
    ck(not band['literal_N_changed'] and not band['fixed_T0_changed'], 'same_N_and_fixed_T0')
    ck(arb(band['inherited_gap_log_lower']) > arb('1.46846794351976e4091'),
       'same_inherited_necessary_gap_barrier')
    native = read('r611/native_child.json')['centers'][-1]
    q, q0 = int(native['q']), int(native['qprev'])
    U0 = int(Q(*map(int, native['r']))*q)
    U1 = (U0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0, B)
    D6, P6 = 5317*q+1093*q0, 5317*U0+1093*U1
    D7, P7 = 5784*q+1189*q0, 5784*U0+1189*U1
    D8, P8 = 2*D7+D6, 2*P7+P6
    D9, P9 = 2*D8+D7, 2*P8+P7
    ck(P9*D8-P8*D9 == 1, 'next_chart_positive_physical_orientation')
    ck(D9 == 39554*q+8131*q0 and P9 == 39554*U0+8131*U1,
       'next_literal_unimodular_chart_coefficients')
    xf = lambda z: (P9*z+P8)/(D9*z+D8)
    jf = lambda z: (P8*(2+1/z)+P7)/(D8*(2+1/z)+D7)
    af = lambda z: (424+1101*H)*z+(181+470*H)
    tf = lambda z: (1101*z+470)/af(z)
    zlo, zhi = 1/(ju-2), 1/(jl-2)
    ck(9 < zlo < zhi < 10, 'same_roots_sorted_in_next_Z_cell')
    for k in range(1,100):
        z = 9+Q(k,100)
        u = z+Q(1,1000)
        gap = xf(u)-xf(z)
        N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(xf(z) == jf(z), 'next_chart_retains_literal_physical_point')
        ck(B*af(z) == D9*z+D8, 'next_chart_full_physical_denominator')
        ck(gap > 0 and u-z == gap*(D9*z+D8)*(D9*u+D8), 'next_chart_same_physical_gap')
        ck(tf(u)-tf(z) == B*B*gap, 'next_chart_actual_t_gap')
        ck(Q(1,2) <= N*gap < 1, 'next_chart_literal_original_N')
    result = {'scope': 'conditional parent exclusion and exact next-chart geometry only',
              'program_sha256': sha(Path(__file__)),
              'source_sha256': sha(HERE/'refined_source.json'),
              'physical_consumer_result_sha256': sha(HERE/'fixed_parent_level.json'),
              'complete_even_tail_sum': st(tail),
              'same_J_root_cell': ['21/10', '19/9'], 'next_coordinate': 'Z=1/(J-2)',
              'same_Z_root_band': [st(zlo.lower()), st(zhi.upper())],
              'next_positive_orientation_chart': '(P9*Z+P8)/(D9*Z+D8)',
              'next_denominator_coefficients': [str(D9), str(D8)],
              'next_t_expression': '(1101*Z+470)/((424+1101*H)*Z+(181+470*H))',
              'tenth_return_proved': False, 'infinite_realization_verified': False,
              'original_pair_excluded': False, 'Lean_acceptance_claimed': False,
              'assertions': dict(COUNT), 'total_assertions': sum(COUNT.values())}
    (HERE/'parent_cell_certificate.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ('same_Z_root_band','total_assertions')}, indent=2))


if __name__ == '__main__': main()
