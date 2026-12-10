"""Directed controls for affine height slabs and denominator covers.

No literal H-value is acquired. Synthetic height-center fixtures test only
the explicitly stated scalar inference, not the original fixed height.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import sys

from flint import arb, ctx
import sympy as sp

assert sys.version_info >= (3, 12)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def check(value, label):
    assert value, label
    COUNTS[label] += 1


def ball(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def geometry(r):
    r = ball(r)
    aa, bb = 1000*r+1, 2001*r+2
    K = 2*(aa*bb)*(aa*bb).sqrt()
    rate = (arb(3)/2)*(1000/aa+2001/bb)
    return K, rate*K, rate


def factor(lam):
    return (2*lam).exp()/(2*(1-2*lam))


def enclosure(value):
    return [value.lower().str(60), value.upper().str(60)]


def main():
    ctx.prec = 768
    y, b, k, z, lam = sp.symbols('y b k z lam', positive=True)
    hc, h, pc, D, q, KK = sp.symbols('hc h pc D q KK', real=True)
    check(sp.simplify(sp.diff(y*sp.exp(-b*y)/k, y)
                      -sp.exp(-b*y)*(1-b*y)/k) == 0,
          'exact_inverse_derivative')
    check(sp.simplify((pc-b*(h-hc))-(pc+b*(hc-h))) == 0,
          'exact_affine_physical_sign')
    check(sp.simplify(2*lam*(1-2*lam)-lam-lam*(1-4*lam)) == 0,
          'principal_inverse_upper_bound_identity')
    r = sp.symbols('r', positive=True)
    rate = sp.Rational(3, 2)*(1000/(1000*r+1)+2001/(2001*r+2))
    check(sp.simplify(3/r-rate-
          3*(4001*r+4)/(2*r*(1000*r+1)*(2001*r+2))) == 0,
          'literal_K_log_derivative_bound')

    cap = arb(2)**-24
    L = F(1, 8)
    fixtures = []
    centers = [F(a, den) for den in range(1, 23)
               for a in range(1, 3*den+1)
               if F(1, 8) <= F(a, den) <= 3 and F(a, den).denominator == den]
    for rr in centers:
        qq = rr.denominator
        K, Kp, rate = geometry(rr)
        bb = qq*Kp
        check(0 < rate < 3/ball(rr) <= 3/ball(L), 'physical_positive_geometry')
        # This p_c is an explicit fixture, not an acquired physical p_c.
        pp = 1+cap.log()-qq/8
        kk = (pp-1).exp()/(qq**3*K)
        beta = bb*kk
        lamq = 9*cap/(4*ball(L)*qq**2)
        check(0 < 3*beta/4 < lamq < arb(1)/4, 'eligible_small_branch')
        zl = -(-beta/4).lambertw()
        zu = -(-3*beta/4).lambertw()
        yl, yu = zl/bb, zu/bb
        check(0 < zl < zu < 2*lamq < 1, 'principal_inverse_region')
        check((zl*(-zl).exp()).overlaps(beta/4), 'lower_exact_inverse_equation')
        check((zu*(-zu).exp()).overlaps(3*beta/4), 'upper_exact_inverse_equation')
        check(yu-yl < factor(lamq)*kk, 'directed_band_width')
        zm = -(-beta/2).lambertw()
        ym = zm/bb
        check(yl < ym < yu, 'middle_delta_in_exact_band')
        check((ym*(-bb*ym).exp()/kk).overlaps(arb(1)/2), 'middle_delta_half')
        aa = (pp+zm-1).exp()
        check(aa < cap, 'middle_full_scale_cap')
        check(ym < 3*cap/(4*qq**3*K), 'event_implies_one_sided_radius')
        zlarge = -(-beta/2).lambertw(-1)
        check(zlarge > 1, 'second_Lambert_branch_exists')
        check((pp+zlarge-1).exp() > cap, 'second_branch_rejected_by_full_scale_cap')
        if qq in (1, 7, 22) and len(fixtures) < 12:
            fixtures.append({'r': str(rr), 'q': qq,
                             'principal_width': enclosure(yu-yl),
                             'large_branch_z': enclosure(zlarge)})

    # Exact reduced-center counting; the bound does not assume equidistribution.
    for left, right in [(F(1, 8), F(3)), (F(1), F(2)),
                        (F(7, 3), F(57, 19)), (F(11, 7), F(11, 7))]:
        for qq in range(1, 81):
            lo = -((-left*qq).numerator//(-left*qq).denominator)
            hi = (right*qq).numerator//(right*qq).denominator
            count = sum(F(n, qq).denominator == qq for n in range(lo, hi+1))
            check(count <= qq*(right-left)+2, 'exact_center_count')

    # Termwise integral majorants prove the all-q tail, without truncation.
    for qq in range(2, 162):
        check(F(1, qq**2) < F(1, qq-1)-F(1, qq), 'inverse_square_integral_cell')
        check(F(1, qq**3) < F(1, 2*(qq-1)**2)-F(1, 2*qq**2),
              'inverse_cube_integral_cell')
    for Y in (128, 256, 1024, 10000):
        for qq in (1, 2, 17, 1000, 10**8):
            check(arb(qq).log() <= arb(Y)/2, 'finite_window_denominator')
            worst = arb(Y)-14-arb(Y)/8-arb(qq).log()-2
            check(worst >= arb(Y)/4, 'finite_window_original_slope_margin')
        check(F(3*Y, 8)-16 >= F(Y, 4), 'exact_uniform_slope_absorption')

    # Generic fixed-height nonexclusion: actual K,b, synthetic h_c and p_c.
    # Every q has the SAME h0=0 in its capped slab, despite shrinking covers.
    for qq in range(2, 50):
        rr = F(qq+1, qq)
        K, Kp, _ = geometry(rr)
        bb = qq*Kp
        yc = cap/(2*qq**3*K)
        pp = 1+cap.log()-bb*yc
        pzero = pp+bb*yc
        check(pzero.overlaps(1+cap.log()), 'countermodel_fixed_original_scalar_height')
        delta = qq**3*K*yc/(pzero-1).exp()
        check(delta.overlaps(arb(1)/2), 'countermodel_all_q_delta_half')
        for hh in (F(0), F(1, 3), F(1)):
            ph = 1+cap.log()-bb*ball(hh)
            if hh == 0:
                check((ph-1).exp().overlaps(cap), 'countermodel_exact_cap_boundary')
            else:
                check((ph-1).exp() < cap, 'countermodel_uniform_height_cap')

    # Explicit nonzero Hausdorff exponents for the standard covering sum.
    for ss in (F(7, 10), F(3, 4), F(1), F(2)):
        check(1-3*ss < -1, 'Hausdorff_cover_exponent_above_two_thirds')
    Kmin, _, _ = geometry(L)
    Q = 16
    lamQ = 9*cap/(4*ball(L)*Q**2)
    coarse = 3*cap/(4*Kmin)*(ball(3-L)/(Q-1)+arb(1)/(Q-1)**2)
    refined = factor(lamQ)*cap/Kmin*(ball(3-L)/(Q-1)+arb(1)/(Q-1)**2)
    check(refined < coarse, 'correlated_width_improves_one_sided_cover')
    hybrid_samples = []
    for YY in (128, 256):
        A, QQ = arb(YY)/4, 2
        ee = (arb(YY)/2).exp()
        RR = int(ee.floor().unique_fmpz())
        check(arb(RR).log() < arb(YY)/2, 'hybrid_exact_finite_window_cutoff')
        check(ee/2 < RR, 'hybrid_floor_lower_bound')
        tail = cap*(ball(3-L)/RR+arb(1)/RR**2)
        tail_majorant = cap*(2*ball(3-L)*(-arb(YY)/2).exp()
                             +4*(-arb(YY)).exp())
        check(tail < tail_majorant, 'hybrid_large_denominator_tail_preserved')
        head = (-1-A*QQ).exp()/(1-(-A).exp())*(ball(3-L)/QQ**2+arb(2)/QQ**3)
        lambda_small = 9*cap/(4*ball(L)*QQ**2)
        hybrid = factor(lambda_small)/Kmin*(head+tail)
        cap_only = factor(lambda_small)*cap/Kmin*(ball(3-L)/(QQ-1)+arb(1)/(QQ-1)**2)
        check(0 < hybrid < cap_only, 'hybrid_all_denominator_refinement')
        hybrid_samples.append({'Y': YY, 'Q': QQ, 'R': str(RR),
                               'outer_length_upper': enclosure(hybrid)})
    program = Path(__file__)
    result = {
        'scope': 'written conditional mathematics and directed finite controls; not Lean',
        'program_sha256': hashlib.sha256(program.read_bytes()).hexdigest(),
        'original_input_sha256': hashlib.sha256((ROOT/'r519/input.json').read_bytes()).hexdigest(),
        'literal_K_geometry_used': True,
        'literal_H_values_acquired': False,
        'fixtures_are_original_center_values': False,
        'physical_affine_height_dependence': 'p_h=p_c-q*Kprime(r)*(h-h_c)',
        'global_full_slab_cover_dimension_upper_bound': '2/3, conditional on inherited physical source realization',
        'dimension_zero_for_original_problem_claimed': False,
        'original_fixed_height_excluded': False,
        'all_multiple_roots_imply_full_slab_claimed': False,
        'original_global_uniform_exponential_slope_supplier': False,
        'finite_exponential_window': 'log(q)<=Y/2 and |h-h0|<=Y/(8*Kprime_max), Y>=128',
        'sample_cover': {'L': str(L), 'U': '3', 'Q': Q,
                         'refined_outer_length_upper': enclosure(refined),
                         'coarse_outer_length_upper': enclosure(coarse)},
        'hybrid_all_denominator_fixtures': hybrid_samples,
        'sample_inverse_fixtures': fixtures,
        'verified_metric_delta': 0,
        'assertions': dict(COUNTS), 'total_assertions': sum(COUNTS.values())}
    (HERE/'height_slab_cover.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'total_assertions': result['total_assertions'],
                      'sample_cover': result['sample_cover'],
                      'scope': result['scope']}, indent=2))


if __name__ == '__main__':
    main()
