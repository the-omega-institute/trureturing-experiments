"""Directed controls of a complete-cusp crossing window.

The universal argument is written mathematics. These finite controls do not
prove it by enumeration, acquire an original separating center, or supply
Lean acceptance. Toy cusps are explicitly separate from the literal source.
"""
from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
from math import gcd
from pathlib import Path
import random
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 768
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()
C = (2*arb.pi()).log()-arb.const_euler()-1


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def aa(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def outer(x, digits=95):
    return [x.lower().str(digits, more=True), x.upper().str(digits, more=True)]


def analytic_controls():
    ck(0 < C < aa(Q(1, 3)), 'classical_constant_range')
    ck(arb(1).exp() > aa(Q(8, 3)), 'exponential_constant_lower')
    ck(arb(4).log() > C+1, 'fixed_total_comparison_margin')
    rng = random.Random(576)
    for q in list(range(1, 81))+[101, 256, 1000]:
        for extra in (0, 1, 10, 100):
            b = arb(30*q+2+extra)
            eps = 30*q*(1-b).exp()
            ck(eps < aa(Q(1, 1000)), 'epsilon_uniform_bound')
            ck(b-C-eps > 30, 'right_distance_denominator_positive')
            debit = eps+(1+1/(2*arb(1).exp()*(b-C-eps))).log()
            ck(debit < aa(Q(1, 100)), 'complete_log_gap_debit')
            ck(30*q*(-b/2-1).exp() < 1, 'bootstrap_smallness')
            entropy_lower = (-1+eps).exp()
            for x in [Q(i, 16) for i in range(1, 65)]+[Q(1, 1000), Q(1, 100)]:
                ax = aa(x)
                t = (-b).exp()*ax
                # Divide the quadratic entropy by exp(-b) before evaluating.
                g_scaled = ax*ax.log()-30*q*(-b).exp()*ax**2
                ck(g_scaled > -entropy_lower, 'quadratic_entropy_window')
                if g_scaled < 0:
                    ck(ax.log() < eps, 'negative_entropy_root_localization')
            for _ in range(8):
                t = aa(Q(rng.randint(1, 100), 201))
                g = t*(t.log()+b)-30*q*t*t
                ck(g > 0, 'macroscopic_offsets_cannot_have_negative_center')
    # Fixed-total comparison: never substitute global monotonicity of g0.
    for den in range(3, 101):
        for num in range(1, den//2):
            t, s = aa(Q(num, 2*den)), aa(Q(den-num, 2*den))
            gt = t*((1/t).log()-C)
            gs = s*((1/s).log()-C)
            ck(gt < gs, 'fixed_total_antisymmetric_sign')
    ck(arb(2).log()-C-1 < 0, 'global_g0_monotonicity_is_false')


def toy_crossings():
    """Exact E=0 local cusp with one fixed linear S on both sides.

    The smooth slope is Y-14, so b=q*(Y-14)+C and T=0. The
    constant is chosen in this toy model only, never in the original F.
    """
    samples = []
    for q in (1, 2, 3, 5):
        b = arb(30*q+2)
        alpha = b-C
        Y = alpha/q+14
        eps = 30*q*(1-b).exp()
        for x in (Q(1, 10), Q(1, 3), Q(1, 2), Q(9, 10)):
            ax = aa(x)
            lam = -ax*ax.log()
            t = (-b).exp()*ax
            D = -(-b).exp()*lam/q**3
            lo, hi = Q(0), x
            for _ in range(600):
                mid = (lo+hi)/2
                v = aa(mid)
                residual = v*(2*b-2*C-v.log())-lam
                if residual > 0:
                    hi = mid
                elif residual < 0:
                    lo = mid
                else:
                    raise AssertionError('insufficient directed root precision')
            vl, vh = aa(lo), aa(hi)
            ck(vl*(2*b-2*C-vl.log()) < lam, 'toy_right_root_bracket_low')
            ck(vh*(2*b-2*C-vh.log()) > lam, 'toy_right_root_bracket_high')
            sl, sh = (-b).exp()*vl, (-b).exp()*vh
            ck(sh < t, 'toy_crossing_is_after_midpoint')
            ck(t+sh < aa(Q(1, 2)), 'toy_complete_cusp_domains')
            ck(D < 0, 'toy_same_signed_center')
            ck(D > -(-b-1+eps).exp()/q**3, 'toy_center_window')
            ck(t < (-b+eps).exp(), 'toy_left_distance_bound')
            right_bound = (-b-1+eps).exp()/(2*(b-C-eps))
            ck(sh < right_bound, 'toy_right_distance_bound')
            ck(t+sh < (-b+aa(Q(1, 100))).exp(), 'toy_complete_gap_bound')
            # Same S is used; subtracting the same center value preserves
            # both root equations. Left is exact, right is a signed bracket.
            # Direct local-source expression: P(r-h)-P(r)=t*(log t+C)/q^3.
            left_phi = t*(t.log()+C)/q**3
            left_F = D-(Y-14)*t/q**2-left_phi
            ck(left_F.contains(0), 'toy_literal_left_equation')
            for s, want_positive in ((sl, False), (sh, True)):
                right_phi = s*(s.log()+C)/q**3
                right_F = D+(Y-14)*s/q**2-right_phi
                ck(right_F > 0 if want_positive else right_F < 0,
                   'toy_literal_right_equation_bracket')
            samples.append({'q':q, 'x':str(x), 'b':str(b),
                            'q3_D_div_exp_minus_b':outer(-lam),
                            's_div_t_upper':outer(vh/ax)})
    return {'scope':'toy complete-cusp suppliers; not actual P or original roots',
            'fixtures':samples}


def denominator_controls():
    rng = random.Random(2576)
    for _ in range(160):
        ds = [rng.randint(1, 14) for _ in range(rng.randint(1, 14))]
        pm, p, qm, q = 1, 0, 0, 1
        for digit in ds:
            pm, p, qm, q = p, digit*p+pm, q, digit*q+qm
        for d in range(2, 22):
            for a in range(1, d):
                if gcd(a, d) != 1:
                    continue
                numerator = d*p+a*pm
                denominator = d*q+a*qm
                ck(gcd(numerator, denominator) == 1,
                   'unimodular_tail_preserves_full_reduced_denominator')
                ck(denominator >= 2*q+qm,
                   'open_cylinder_rational_denominator_floor')


def original_scale():
    ctx.prec = 18000
    rootpath = ROOT/'r573/original_root.json'
    basepath = ROOT/'r560/finite_wilton.json'
    smoothpath = ROOT/'r558/joint_supplier.json'
    inputpath = ROOT/'r519/input.json'
    oldpath = ROOT/'r575/complete_cusp_modulus.json'
    root = json.loads(rootpath.read_text())
    base = json.loads(basepath.read_text())
    ds = base['original_band']['digits']+root['common_cf_after_stage2765']
    ck(len(ds) == 2779, 'same_original_common_cylinder_length')
    pm, p, qm, q = 1, 0, 0, 1
    for digit in ds:
        ck(isinstance(digit, int) and digit >= 1, 'original_positive_ordered_digit')
        pm, p, qm, q = p, digit*p+pm, q, digit*q+qm
    ck(pm*q-p*qm == -1, 'original_odd_unimodular_tail_map')
    ck(sha(inputpath) == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'unchanged_original_fixed_input')
    Y = arb(json.loads(smoothpath.read_text())['physical']['fresh_Y_ball_absolute_precision_retained'])
    c = (2*arb.pi()).log()-arb.const_euler()-1
    qsep = 2*q+qm
    B0 = aa(qsep)*(Y-aa(qsep).log()-16)+c
    ck(aa(qsep).log() < Y-48, 'minimum_denominator_in_moderate_branch')
    ck(B0 >= 30*aa(qsep)+2, 'original_threshold_window_margin')
    ck(B0 > arb('1.1437')*arb(10)**4064, 'outward_original_log_radius_threshold')
    olddata = json.loads(oldpath.read_text())
    old = arb(olddata['actual_box']['necessary_log_inverse_gap'][0])
    ck(B0 > 2*old, 'conditional_crossing_threshold_exceeds_twice_old_barrier')
    saved = outer(B0)
    ck(arb(saved[0]).lower() <= B0.lower() and B0.upper() <= arb(saved[1]).upper(),
       'serialized_log_radius_threshold_encloses_value')
    return {'scope':'conditional crossing-center consumer; separating center NOT acquired',
            'additional_geometry':'y<r<z, q^2*(z-y)<=1/2, log(q)<=Y-48',
            'common_stage':2779, 'q_stage':str(q), 'q_previous':str(qm),
            'minimum_interior_reduced_denominator':str(qsep),
            'log10_minimum_denominator':outer(aa(qsep).log()/arb(10).log()),
            'B0_log_radius_threshold':saved,
            'ratio_to_r575_gap_lower':outer(B0/old),
            'input_hashes':{str(p.relative_to(ROOT)):sha(p) for p in
                            (rootpath,basepath,smoothpath,inputpath,oldpath)},
            'original_center_acquired':False, 'original_root_exclusion':False}


if __name__ == '__main__':
    analytic_controls()
    toy = toy_crossings()
    denominator_controls()
    original = original_scale()
    result = {'scope':'written conditional mathematics with directed finite controls; not Lean',
              'program_sha256':sha(Path(__file__)), 'toy':toy,
              'original':original, 'assertions':dict(COUNTS),
              'total_assertions':sum(COUNTS.values()),
              'Lean_verification_claimed':False, 'verified_metric_delta':0}
    (HERE/'signed_center_window.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'total_assertions':result['total_assertions'],
                      'B0':original['B0_log_radius_threshold'],
                      'ratio':original['ratio_to_r575_gap_lower']},indent=2))
