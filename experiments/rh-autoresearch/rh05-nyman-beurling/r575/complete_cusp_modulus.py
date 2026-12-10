"""Complete Bernoulli cusp chords and a finite-cylinder root consequence.

The source values include their infinite tails by a rational residue formula.
Written universal proofs are supported by these exact/directed controls; this
program supplies no Lean acceptance or original-root exclusion.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
import hashlib
import json
from pathlib import Path
import random
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def ck(test, name):
    assert test, name
    COUNTS[name] += 1


def aa(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def fr(x):
    return x-x.numerator//x.denominator


def b2(x):
    x = fr(x)
    return x*x-x+Q(1, 6)


def outer(x, digits=85):
    return [x.lower().str(digits, more=True), x.upper().str(digits, more=True)]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


@cache
def phi(x):
    """Full rational source from paired Hurwitz reflection, not truncation."""
    p, q = fr(Q(x)).as_integer_ratio()
    if q == 1:
        return arb.pi()**2/36
    return arb.pi()**2*(arb(1)/(36*q*q)+sum((
        aa(b2(Q(p*r, q)))/(arb.pi()*r/q).sin()**2
        for r in range(1, q)), arb(0))/(2*q*q))


M = arb.pi()**2/36
KAPPA = (2*arb.pi()).log()-arb.const_euler()
C = KAPPA-1


def remainder(t):
    if not t:
        return arb(0)
    x = aa(t)
    return phi(t)-M-x*x.log()-C*x


def logplus(x):
    return arb(0) if x <= 1 else aa(x).log()


def joint_controls():
    rng = random.Random(575)
    cases = [(Q(0), Q(1, n)) for n in range(2, 180)]
    for n in range(4, 101):
        for _ in range(5):
            i = rng.randrange(0, n//2)
            j = rng.randrange(i+1, n//2+1)
            cases.append((Q(i, n), Q(j, n)))
    for s, t in cases:
        delta, H = t-s, t
        bound = aa(delta*H)*(logplus(H*H/delta)+aa(Q(5, 2))+8*M*aa(H))
        ck(abs(remainder(t)-remainder(s)) < bound, 'complete_joint_cusp_modulus')
        if s:
            width = delta/(s*t)
            if width <= 1:
                head = aa(width)*((1/aa(width)).log()+aa(Q(3, 2)))
            else:
                head = 2*M
            exact_split = aa(delta)*(aa(H)+8*M*aa(H*H))+aa(s**3)*head
            ck(abs(remainder(t)-remainder(s)) < exact_split,
               'complete_unsimplified_reciprocal_width_bound')
        ck(abs(remainder(t)+aa(t*t)/2) < 8*M*aa(t**3)/3,
           'complete_cubic_correction_bound')
    samples = []
    for q in (2, 3, 4, 5):
        H = Q(1, q)
        for m in (16, 64, 256):
            delta = Q(1, q*q*m)
            s = H-delta
            value = remainder(H)-remainder(s)
            leading = aa(delta*H)*(aa(H*H/delta)).log()
            upper = aa(delta*H)*(logplus(H*H/delta)+aa(Q(5, 2))+8*M*aa(H))
            ck(abs(value) < upper, 'rational_endpoint_logarithmic_bound')
            samples.append({'H':str(H), 'delta':str(delta),
                            'signed_secant':outer(value/aa(delta)),
                            'ratio_to_H_delta_log':outer(value/leading)})
    return {'pairs':len(cases), 'rational_endpoint_samples':samples}


def continuants(ds):
    pp, p, qp, q = 1, 0, 0, 1
    for d in ds:
        pp, p, qp, q = p, d*p+pp, q, d*q+qp
    return pp, p, qp, q


def cylinder_controls():
    rng = random.Random(1575)
    for _ in range(200):
        ds = [rng.randrange(1, 15) for _ in range(rng.randrange(1, 15))]
        pp, p, qp, q = continuants(ds)
        ends = []
        for xi in (Q(1, 31), Q(4, 9), Q(7, 10)):
            t = (p+pp*xi)/(q+qp*xi)
            x, w, sumw = t, Q(1), Q()
            prevq, currq = 0, 1
            for i, d in enumerate(ds):
                ck(0 < x < 1, 'literal_cylinder_phase_domain')
                ck(prevq*w <= 1, 'continuant_weight_derivative_bound')
                sumw += w
                ck(w == 1/(currq+prevq*x), 'exact_affine_residual_weight')
                ck(x.numerator and (1/x).numerator//(1/x).denominator == d,
                   'same_ordered_digit')
                w, x = w*x, 1/x-d
                prevq, currq = currq, d*currq+prevq
            ck(x == xi, 'exact_terminal_phase')
            ck(w == 1/(q+qp*xi), 'exact_terminal_weight')
            ck(sumw < 4, 'two_step_weight_sum_bound')
            ends.append((t, xi, w))
        for left, right in zip(ends, ends[1:]):
            ta, xa, wa = left
            tb, xb, wb = right
            ck(abs(tb-ta) == abs(xb-xa)*wa*wb,
               'exact_joint_endpoint_transport')
            ck(abs(wb-wa) == qp*abs(tb-ta), 'exact_joint_weight_variation')


def original_consequence():
    ctx.prec = 18000
    rootpath = ROOT/'r573/original_root.json'
    basepath = ROOT/'r560/finite_wilton.json'
    smoothpath = ROOT/'r558/joint_supplier.json'
    inputpath = ROOT/'r519/input.json'
    oldpath = ROOT/'r574/denominator_tail.json'
    root, base = json.loads(rootpath.read_text()), json.loads(basepath.read_text())
    ds = base['original_band']['digits']+root['common_cf_after_stage2765']
    ck(len(ds) == 2779, 'unchanged_complete_acquired_digits')
    pp, p, qp, q = continuants(ds)
    ck(pp*q-p*qp == -1, 'actual_common_odd_stage')
    ck(sha(inputpath) == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'unchanged_original_input')
    smooth = json.loads(smoothpath.read_text())
    Y = arb(smooth['physical']['fresh_Y_ball_absolute_precision_retained'])
    m = arb.pi()**2/36
    kappa = (2*arb.pi()).log()-arb.const_euler()
    prefix = (aa(2*q)).log()+4*kappa+4+44*m
    threshold = aa(q)*(Y-14-prefix)-aa(Q(3, 2))-3*m
    old = arb(json.loads(oldpath.read_text())['actual_box']['best']['necessary_log_inverse_gap_lower'])
    ck(threshold > old, 'complete_source_barrier_exceeds_r574')
    ck(threshold > arb('5.70836')*arb(10)**4063, 'outward_original_barrier')
    packed = outer(threshold)
    ck(arb(packed[0]).lower() <= threshold.lower() and
       threshold.upper() <= arb(packed[1]).upper(), 'serialized_threshold_encloses_value')
    return {'original_input_sha256':sha(inputpath),
            'r573_root_data_sha256':sha(rootpath),
            'r560_prefix_data_sha256':sha(basepath),
            'r558_physical_data_sha256':sha(smoothpath),
            'r574_comparison_data_sha256':sha(oldpath),
            'common_stage':2779, 'q':str(q), 'qprev':str(qp),
            'log10_q':outer(aa(q).log()/arb(10).log()),
            'prefix_derivative_upper':outer(prefix),
            'necessary_log_inverse_gap':packed,
            'improvement_factor_over_r574':outer(threshold/old),
            'unchanged_cutoff':'N=ceil(1/(2*Delta)); no cutoff replacement',
            'actual_root_exclusion':False,
            'scope':'Conditional on original reconstruction, smooth supplier and acquired common cylinder; exact complete-source reciprocity used, not a new root acquisition.'}


def main():
    joint = joint_controls()
    cylinder_controls()
    original = original_consequence()
    result = {'scope':'written complete-source proof with exact and directed supporting tests; not Lean',
              'program_sha256':sha(Path(__file__)), 'joint':joint,
              'actual_box':original, 'assertions':dict(COUNTS),
              'total_assertions':sum(COUNTS.values()),
              'Lean_verification_claimed':False, 'verified_metric_delta':0}
    (HERE/'complete_cusp_modulus.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'assertions':result['total_assertions'],
                      'necessary_log_inverse_gap':original['necessary_log_inverse_gap'],
                      'improvement':original['improvement_factor_over_r574']}))


if __name__ == '__main__':
    main()
