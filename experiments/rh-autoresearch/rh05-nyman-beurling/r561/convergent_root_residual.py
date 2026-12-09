"""Signed convergent-cusp tubes for the complete Bernoulli source.

Finite exact geometry and Arb controls support written mathematics. Engineered
smooth suppliers are explicitly distinct from the fixed physical supplier.
The inherited original-band calculation retains all r558 acquisition errors.
Requires Python >= 3.12 and python-flint; no Lean acceptance is asserted.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import floor, gcd
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 320
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def ck(ok, label):
    assert ok, label
    COUNTS[label] += 1


def ball(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def outer(x):
    return [x.lower().str(65), x.upper().str(65)]


def hull(endpoints):
    lo, hi = arb(endpoints[0]), arb(endpoints[1])
    return arb((lo.lower()+hi.upper())/2, ((hi.upper()-lo.lower())/2).upper())


def frac(x):
    return x-floor(x)


def bernoulli(x):
    x = frac(x)
    return x*x-x+Q(1, 6)


@cache
def phi(x):
    """Complete rational value, including all residue classes and the tail."""
    x = frac(x)
    p, q = x.numerator, x.denominator
    return arb.pi()**2*(arb(1)/(36*q*q)+sum((
        ball(bernoulli(Q(p*r, q)))/(arb.pi()*r/q).sin()**2
        for r in range(1, q)), arb(0))/(2*q*q))


@cache
def drift(p, q):
    return arb.pi()/q*sum((
        ball(frac(Q(p*r, q))-Q(1, 2))*(arb.pi()*r/q).cot()
        for r in range(1, q)), arb(0))


C = (2*arb.pi()).log()-arb.const_euler()-1


def convergents(digits):
    pp, p, qp, q = 1, 0, 0, 1
    for a in digits:
        pp, p, qp, q = p, a*p+pp, q, a*q+qp
    return pp, p, qp, q


def geometry_controls():
    prefixes = [[2], [1, 3], [2, 1, 4], [1, 1, 1, 1],
                [3, 2, 5, 1, 7], [1, 2, 1, 2, 1, 2], [2]*7]
    for digits in prefixes:
        pp, p, qp, q = convergents(digits)
        sigma = (-1)**len(digits)
        ck(pp*q-p*qp == sigma, 'exact_convergent_orientation')
        for m in (3, 7, 37, 100, 10**1200):
            for xi in (Q(1, m), Q(2, 2*m+1)):
                x = (p+pp*xi)/(q+qp*xi)
                h = abs(x-Q(p, q))
                t = q*q*h
                ck(x-Q(p, q) == sigma*xi/(q*(q+qp*xi)),
                   'exact_signed_convergent_offset')
                ck(t == xi/(1+Q(qp, q)*xi), 'exact_normalized_offset')
                ck(0 < h <= Q(1, 2*q*q), 'exact_cusp_domain')
                state = x
                for a in digits:
                    ck(floor(1/state) == a, 'exact_literal_cf_branch')
                    state = 1/state-a
                ck(state == xi, 'exact_recovered_geometric_tail')
                ell = -ball(xi).log()
                correction = ball(Q(qp, q)*xi).log1p()
                ck((-ball(t).log()-ell-correction).contains(0),
                   'directed_geometric_log_identity')
                ck(0 < correction < arb(2).log(), 'directed_log_correction_range')


def complete_source_controls():
    samples = []
    for q in range(2, 61):
        for p in range(1, q):
            if gcd(p, q) != 1:
                continue
            es = [2*frac(Q(p*r, q))-1 if r < q else Q(0)
                  for r in range(1, q+1)]
            ck(sum(es, Q(0)) == 0, 'exact_symmetric_period_zero')
            ck(max(map(abs, es)) <= 1, 'exact_symmetric_period_cap')
            ck(abs(drift(p, q)) < arb(q).log()+2, 'directed_complete_drift_bound')
    for q in range(2, 10):
        for p in range(1, q):
            if gcd(p, q) != 1:
                continue
            r = 2+Q(p, q)
            T = drift(p, q)
            for k in (3, 7, 16):
                for sigma in (-1, 1):
                    h, t = Q(1, k*q*q), Q(1, k)
                    y = r+sigma*h
                    Y = arb(40)
                    # One actual-source root for an engineered bounded-slope S.
                    # This S is not the original fixed-height physical supplier.
                    S = lambda z: phi(y)+Y*ball(z-y)+7*(ball(z).sin()-ball(y).sin())
                    Fr = S(r)-phi(r)
                    A = C-sigma*q*(Y-T)
                    residual = q**3*Fr-ball(t)*(A+ball(t).log())
                    radius = q*ball(t)*(14+30*ball(t))
                    ck(abs(residual) < radius, 'complete_signed_root_residual_tube')
                    ck((S(y)-phi(y)).contains(0), 'complete_engineered_root_identity')
                    # The smooth term's physical integer part is retained.
                    smooth_only = 7*(ball(r).sin()-ball(y).sin())
                    ck(abs(smooth_only) <= 7*ball(h), 'directed_smooth_transport')
                    samples.append({'p': p, 'q': q, 'sigma': sigma, 't': str(t),
                                    'residual_over_radius': outer(abs(residual)/radius)})
    return samples


def two_root_control():
    q, p = 2, 1
    A = arb(16)
    T = drift(p, q)
    Y = T+(A-C)/q
    ck(Y > 0 and A > arb(1920*q).log(), 'two_root_parameter_domain')
    # If d=-exp(-A-1)/(2q³) and S'=Y, the COMPLETE source remainder
    # at t=q²h is at most 30*q*t² after multiplication by q³.
    signs = []
    for c, expected in ((3, -1), (1, 1), (0, -1)):
        t = (-A-c).exp()
        model = -(-A-1).exp()/2+c*t
        error = 30*q*t*t
        ck(model+error < 0 if expected < 0 else model-error > 0,
           'complete_cusp_two_root_sign_budget')
        ck(t < arb(1)/2, 'two_root_local_domain')
        signs.append({'log_t': outer(-A-c), 'normalized_F_interval': outer(model+arb(0, error.upper()))})
    # Exact elementary constant margins used for the all-q proof.
    ck(arb(1)/(2*arb(1).exp())-3/arb(3).exp() > arb(1)/32,
       'directed_first_negative_sign_margin')
    ck(arb(1)/(2*arb(1).exp()) > arb(1)/32,
       'directed_middle_and_last_sign_margin')
    return {'q': q, 'A': outer(A), 'Y': outer(Y), 'signs': signs,
            'supplier_is_original': False,
            'root_existence_basis': 'IVT and complete cusp error, not root enumeration'}


def signed_envelope_controls():
    for q in (2, 3, 7, 19):
        for L in (1, 3, 9):
            b = arb(-L).exp()
            d = q*(14+30*b)
            for shift in (-40, -2, 0, 3, 40):
                A = arb(L)+d+shift
                lower = (-(d-A-1).exp() if A-d >= L-1
                         else b*(A-d-L))
                upper = max(arb(0), b*(A+d-L))
                for k in (2, 9, 41):
                    t = b/k
                    center = t*(A+t.log())
                    error = q*t*(14+30*t)
                    ck(center-error >= lower and center+error <= upper,
                       'directed_signed_envelope_with_actual_cusp_error')
                    if A+d < L:
                        ck(center+error < 0, 'directed_signed_center_exclusion')


def original_band_and_precision():
    inp_path = ROOT/'r519/input.json'
    geo_path = ROOT/'r519/anchor_exclusion.json'
    inherited_path = ROOT/'r558/joint_supplier.json'
    prefix_path = ROOT/'r560/finite_wilton.json'
    inp = json.loads(inp_path.read_text())
    geo = json.loads(geo_path.read_text())
    inherited = json.loads(inherited_path.read_text())['physical']
    saved = json.loads(prefix_path.read_text())['original_band']
    qc, rc, pn, pv, integer = (int(inp[k]) for k in
        ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    p, pp, q, qp = map(int, geo['surviving_root_candidate_odd_chart']['matrix'])

    def coordinate(s):
        z = (1+s)/(2+s)
        v = (p+pp*z)/(q+qp*z)
        return integer+(pn+pv*v)/(qc+rc*v)

    star = coordinate(Q(253213163, 1337468359))
    R = Q(1, 2*star.denominator**2)
    I = [star+6*R, star+14*R]
    digits = saved['digits']+[35, 2]
    pp, p, qp, q = convergents(digits)
    r = integer+Q(p, q)
    ck(len(digits) == 2767 and len(digits) % 2 == 1,
       'original_band_odd_later_stage')
    ck(I[0] < r < I[1], 'exact_original_band_convergent_center')
    # Both the xi=1/2 endpoint and xi=0 limit lie in I. Monotonicity
    # then places EVERY xi in (0,1/2] here, including arbitrary huge digits.
    x_half = integer+(p+Q(pp, 2))/(q+Q(qp, 2))
    ck(I[0] < x_half < r < I[1], 'entire_arbitrary_digit_family_in_original_band')
    for m in (2, 10, 10**100, 10**1200):
        xi = Q(1, m)
        y = integer+(p+pp*xi)/(q+qp*xi)
        ck(I[0] < y < r < I[1], 'exact_original_band_giant_digit_control')
        ck(r-y == xi/(q*(q+qp*xi)), 'exact_full_physical_offset')
        ck(floor(1/xi) == m, 'exact_unbounded_next_digit')
    Y = arb(inherited['fresh_Y_ball_absolute_precision_retained'])
    ck(Y > 1 and Y < arb(10)**2633, 'original_Y_bound_for_uniform_precision')
    ck(0 < C < 1, 'directed_cusp_constant_range')
    L = arb(143*10**4053)
    root_band = inherited['remaining_root_offset_in_cusp_radii']
    ck(arb(root_band[0]) > arb(13)/2 and arb(root_band[1]) < arb(27)/2,
       'original_roots_have_half_radius_interior_margin')
    ck(L > -ball(2*R).log(), 'forced_convergent_stays_in_original_supplier_band')
    # For ell>=L, q>=2, the necessary residual is bounded by L*exp(-L).
    # Work on logarithms: exp(-L) is never constructed or rounded to zero.
    coeff = (Y+46+arb(2).log())/4+(L+2)/8
    ck(coeff < L, 'uniform_root_pinned_residual_coefficient')
    digits_needed = (L-L.log())/arb(10).log()
    ck(digits_needed > arb(621*10**4052), 'root_pinned_absolute_digit_threshold')
    Fstar = hull(inherited['unchanged_secondary_cusp_F'])
    h = r-star
    hb = ball(h)
    transport = 14*hb+hb*(-hb.log()+arb(3)/2)
    Fr = Fstar+Y*hb+arb(0, transport.upper())
    source_radius = hull(inherited['source_analytic_radius_used'])
    ck(source_radius > arb(10)**(-217), 'retained_current_absolute_error_scale')
    ck(Fr.contains(0), 'selected_original_center_sign_still_unresolved')
    qY_over_L = arb(q)*Y/L
    ck(qY_over_L > 1, 'unweighted_log_threshold_does_not_fix_center_sign')
    return {
        'input_sha256': {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (inp_path, geo_path, inherited_path, prefix_path)},
        'stage': len(digits), 'appended_digits': [35, 2],
        'full_physical_convergent_denominator_log10': outer(arb(q).log()/arb(10).log()),
        'center_offset_in_original_cusp_radii': outer(ball((r-star)/R)),
        'original_center_F_with_all_inherited_errors': outer(Fr),
        'selected_center_qY_over_minimum_forced_log': outer(qY_over_L),
        'necessary_log10_inverse_residual_lower': outer(digits_needed),
        'absolute_precision_is_a_universal_complexity_lower_bound': False,
        'actual_root_containment_for_giant_digit_family': False,
        'original_root_uniqueness': False,
        'all_inherited_physical_errors_retained': True,
        'new_Lean_kernel_evidence': False,
    }


def main():
    geometry_controls()
    samples = complete_source_controls()
    two_roots = two_root_control()
    signed_envelope_controls()
    physical = original_band_and_precision()
    result = {'scope': 'Finite supporting checks for signed complete-source cusp tubes; not Lean acceptance',
              'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'assertions': dict(COUNTS), 'total_assertions': sum(COUNTS.values()),
              'complete_source_samples': samples, 'two_root_surrogate': two_roots,
              'original_band': physical}
    (HERE/'convergent_root_residual.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'total_assertions': result['total_assertions'],
                      'original_band': physical}, indent=2))


if __name__ == '__main__':
    main()
