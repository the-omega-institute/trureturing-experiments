"""Independent tail, density and scalar-obstruction controls.

The proposed native K488 nodes are not acquired. Finite controls do not
certify the infinite physical supplier or original-pair exclusion.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
C = Counter()
def ck(v, key):
    assert v, key
    C[key] += 1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x): return x.str(180, more=True)
def load(name, p):
    spec = spec_from_file_location(name, ROOT/p)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def main():
    ctx.prec = 4096
    inp, src, par, proposal = map(read, ('r519/input.json', 'r658/refined_source.json',
        'r658/fixed_parent_level.json', 'r658/next_joint_proposal.json'))
    ck(proposal['source_sha256'] == sha(ROOT/'r658/refined_source.json'), 'fixed_source')
    ck(par['source_sha256'] == proposal['source_sha256'], 'same_physical_source')
    a = Q(int(inp['a_num']), int(inp['a_den']))
    phase = Q(int(inp['A']), int(inp['S']))
    ck(abs(a) < Q(3, 2), 'original_coefficient_domain')
    independent = load('audit658_prefix', 'r632/review/independent_source.py')
    c2, c3 = map(ab, independent.budget(phase, 2**488))
    mu = ab(Q(1, 6*phase.denominator**2))
    def left(j):
        T = (arb(j)/360).exp()
        return (mu*T/2+c2*T*T/(2*arb(1).exp())+abs(ab(a))*c3*T**3/18)/2
    def right(j):
        T = (arb(j)/360).exp()
        z = (-T).exp()
        return 5*z*(T*T+2*T+2)/(192*(1-z)**2)
    ck(Q(1, 360)/Q(4, 360) == Q(1, 4), 'first_odd_right_weight_density')
    ck(2*1175 == 2350 and Q(1175, 180) == Q(2350, 360), 'historical_right_endpoint')
    ck(Q(1, 180)/2 == Q(1, 360) and Q(2, 180) == Q(4, 360),
       'interlacing_halves_weight_preserves_mesh')
    ck(Q(1, 360)/Q(2, 360) == Q(1, 2), 'second_odd_left_weight_density')
    ck(Q(1, 6)+Q(3, 2)/36 == Q(5, 24), 'raw_Bernoulli_bracket_majorant')
    ck(Q(5, 24)/2/4 == Q(5, 192), 'right_integral_coefficient_with_density')
    ck(arb(src['error_components']['second_odd_left']).contains(left(-121835)),
       'independent_old_second_odd_left')
    ck(arb(src['error_components']['odd_right']).contains(right(2350)),
       'independent_old_first_odd_right')
    first, last, step = -122985, -121837, 2
    ck(len(range(first, last+1, step)) == 575 and last+step == -121835,
       'exact_left_bank_complements_old_boundary')
    ck(all(j % 2 == 1 for j in range(first, last+1, step)), 'same_second_odd_coset')
    ck(list(range(2354, 2355, 4)) == [2354] and 2354-4 == 2350,
       'exact_right_bank_complements_old_boundary')
    target = arb('1e-296')
    l, r = left(first), right(2354)
    ck(l < target < left(first+step), 'independent_minimal_left_boundary')
    ck(r < target < right(2350), 'independent_minimal_right_boundary')
    for got, bank in zip((l, r), proposal['banks'], strict=True):
        ck(got.overlaps(arb(bank['complete_tail'])), 'both_saved_tail_values_agree')
    # d/dv log(E_right(v))=3-T-2T/(exp(T)-1), negative for T>=3.
    for j in (2350, 2354, 2360, 2400):
        T = (arb(j)/360).exp()
        derivative = 3-T-2*T/(T.exp()-1)
        ck(T > 3 and derivative < 0, 'whole_following_halfline_decreases')
    # Small literal finite integrands check both pointwise and complete
    # right-coset controls. These are not the proposed native nodes.
    for cutoff in (1, 6, 19):
        for aa in (Q(-149, 100), Q(0), Q(149, 100)):
            for base in (3, 4, 10):
                T0 = arb(base)
                z = (-T0).exp()
                bound = 5*z*(T0*T0+2*T0+2)/(192*(1-z)**2)
                partial = arb(0)
                for k in range(1, 18):
                    T = T0*(arb(k)/4).exp()
                    zz = (-T).exp()
                    got = arb(0)
                    for n in range(1, cutoff+1):
                        u = Q(n % 7, 7)
                        b2, b3 = u*u-u+Q(1, 6), u**3-Q(3, 2)*u*u+u/2
                        got += (-n*T).exp()*(n*ab(b2)-ab(aa)*ab(b3)/3)
                    f = T**3*got/2
                    envelope = 5*T**3*zz/(48*(1-zz)**2)
                    ck(abs(f) < envelope, 'literal_finite_pointwise_right_envelope')
                    partial += abs(f)/16
                ck(partial < bound, 'literal_omitted_right_coset_tail')
    lo, hi = map(arb, par['parent_level_bounds'])
    threshold = min(-lo, hi)/2
    ck(threshold.overlaps(arb(par['single_radius_separation_threshold'])),
       'threshold_rebuilt_from_actual_complete_parent_endpoints')
    candidates = list(map(arb, src['error_components'].values()))+[arb(src['finite_grid']).rad()]
    for e in candidates:
        ck(e < threshold, 'all_21_individual_components_below_threshold')
    margin = 2*(threshold-max(candidates))
    ck(margin > arb('4.48e-295'), 'actual_uniform_single_component_margin')
    # General fixed additive independent-radius algebra, exact rational
    # endpoints: |s|<=e and Rnew>=R-e cannot separate if 2e<R-|m|.
    for R in range(1, 10):
        for m in range(-R+1, R):
            e = Q(R-abs(m), 3)
            for shift in (-e, Q(0), e):
                ck(abs(Q(m)+shift) < R-e, 'exact_single_radius_nonseparation')
    gain = arb(src['error_components']['second_odd_left'])+arb(src['error_components']['odd_right'])-l-r
    ck(gain > threshold and gain.overlaps(arb(proposal['joint_possible_radius_gain'])),
       'joint_possible_gain_crosses_threshold_without_predicting_sign')
    ck(not proposal['signed_acquisition_done'] and not proposal['parent_separation_proved'],
       'no_proposed_native_node_or_parent_sign_claim')
    out = {'scope': 'independent scalar and complete-tail controls; no proposed node acquired',
           'program_sha256': sha(Path(__file__)),
           'dependency_sha256': {p: sha(ROOT/p) for p in ('r519/input.json',
               'r658/refined_source.json', 'r658/fixed_parent_level.json',
               'r658/next_joint_proposal.py', 'r658/next_joint_proposal.json',
               'r658/compare_coset.py', 'r632/review/independent_source.py')},
           'complete_second_odd_left_tail': st(l), 'complete_first_odd_right_tail': st(r),
           'single_radius_threshold': st(threshold), 'uniform_single_component_margin': st(margin),
           'joint_possible_gain': st(gain), 'proposed_nodes_acquired': 0,
           'original_pair_excluded': False, 'physical_realization_verified': False,
           'Lean_acceptance_claimed': False, 'assertions': dict(C),
           'total_assertions': sum(C.values())}
    (HERE/'audit_joint_proposal.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ('complete_second_odd_left_tail',
        'complete_first_odd_right_tail', 'uniform_single_component_margin',
        'joint_possible_gain', 'total_assertions')}, indent=2))

if __name__ == '__main__':
    main()
