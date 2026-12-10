"""Signed weighted Wilton cusp and the complete Bernoulli source bridge.

Finite symbolic/directed controls for written mathematics, not Lean acceptance.
The unchanged fixed-T0 root pair is not constructed or excluded here.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys

import sympy as sp
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ab(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def outer(x):
    return [x.lower().str(80, more=True), x.upper().str(80, more=True)]


def symbolic_controls():
    B, h, v = sp.symbols('B h v', positive=True)
    K = ((1/(2*(B+h)**2)-1/(2*B**2))*sp.log(h)
         +sp.log(B+h)/(2*B**2)-1/(2*B*(B+h)))
    ck(sp.simplify(sp.diff(K, h)+sp.log(h)/(B+h)**3) == 0,
       'positive_closed_primitive_derivative')
    Kminus = ((1/(2*(B-v)**2)-1/(2*B**2))*sp.log(v)
              +sp.log(B-v)/(2*B**2)-1/(2*B*(B-v)))
    ck(sp.simplify(-sp.diff(Kminus, v)+sp.log(v)/(B-v)**3) == 0,
       'negative_closed_primitive_derivative')
    Kzero = (sp.log(B)-1)/(2*B**2)
    ck(sp.simplify(sp.limit(K, h, 0, dir='+')-Kzero) == 0,
       'nonzero_primitive_constant_retained')
    x = sp.symbols('x', real=True)
    mobius = (1000*x+1)/(2001*x+2)
    ck(sp.factor(sp.diff(mobius, x)+1/(2001*x+2)**2) == 0,
       'original_mobius_orientation_minus_one')
    s, t, r = sp.symbols('s t r', positive=True)
    d = t-s
    aw = (2*r*r-s*s-t*t)/(2*d)
    eta = (t+s-2*r)/d
    corr = ((r-s)**2+(t-r)**2)/(2*d)
    ck(sp.factor(aw+r*eta+corr) == 0,
       'exact_physical_asymmetry_correction')
    a, b = sp.symbols('a b', nonnegative=True)
    ss, tt = 1/(B+b), 1/(B-a)
    ck(sp.factor(tt-ss-(a+b)/((B-a)*(B+b))) == 0,
       'actual_reciprocal_mass')
    mass_sign = 1/B**2-1/(2*(B+b)**2)-1/(2*(B-a)**2)
    ck(sp.factor(mass_sign-(2/B**2-ss**2-tt**2)/2) == 0,
       'exact_signed_log_coefficient')
    u = sp.symbols('u', positive=True)
    alpha = sp.symbols('alpha', positive=True)
    P = sp.Function('P')
    tau = 1/u-alpha
    Pu = P(tau)
    source = u**3*Pu
    deriv = sp.diff(source, u)
    W, G = sp.symbols('W G', real=True)
    derivative_terms = list(deriv.atoms(sp.Subs))
    ck(len(derivative_terms) == 1, 'unique_terminal_chain_derivative')
    terminal_derivative = derivative_terms[0]
    ck(terminal_derivative.point == (tau,)
       and terminal_derivative.expr.expr.func == P,
       'terminal_chain_derivative_is_literal_P')
    substituted = deriv.xreplace({terminal_derivative: -W+2*G})
    ck(sp.simplify(substituted-(3*u*u*Pu+u*W-2*u*G)) == 0,
       'literal_source_derivative_with_bounded_G')
    p, ej, L, avgP, TW, TG = sp.symbols('p ej L avgP TW TG')
    root_chord = p+ej-L-3*avgP-TW+2*TG
    ck(sp.solve(root_chord, TW)[0] == p+ej-L-3*avgP+2*TG,
       'both_root_signed_transport_identity')
    return 10


def closed_cusp(h, B):
    if h == 0:
        return arb(0)
    z = ab(h)
    kk = ((1/(2*(B+z)**2)-1/(2*B**2))*abs(z).log()
          +(1+z/B).log()/(2*B**2)+z/(2*B**2*(B+z)))
    return kk if h > 0 else -kk


def series_cusp(radius, B, side, terms=100):
    """Integral_0^radius log(1/v)/(B+side*v)^3 dv, with a tail ball."""
    if radius == 0:
        return arb(0)
    v = ab(radius)
    total = arb(0)
    for n in range(terms):
        coefficient = (-side)**n * ((n+1)*(n+2)//2)
        total += (coefficient*v**(n+1)/((n+1)*B**(n+3))
                  *((1/v).log()+arb(1)/(n+1)))
    z = v/B
    tail = (arb((terms+1)*(terms+2))/2 * z**terms
            *(1+z)/(1-z)**3 * v/B**3 *((1/v).log()+1))
    return total+arb(0, tail.upper())


def finite_cusp_controls(alpha):
    fixtures = 0
    for aa in (Q(1,4), Q(1,2), Q(3,4), alpha):
        B = 3+ab(aa)
        for width in (Q(1,8), Q(1,100), Q(1,10**5), Q(1,10**20), Q(1,10**50)):
            cp = closed_cusp(width, B)
            cm = closed_cusp(-width, B)
            ck(cp.overlaps(series_cusp(width, B, 1)), 'closed_plus_vs_independent_series')
            ck(cm.overlaps(series_cusp(width, B, -1)), 'closed_minus_vs_independent_series')
            ck(cp > 0 and cm > 0, 'both_endpoint_to_zero_primitives_positive')
            ck(cp < cm, 'equal_reciprocal_radii_have_strict_negative_weight_bias')
            for theta in (Q(0), Q(1,8), Q(1,2), Q(7,8), Q(1)):
                a, b = theta*width, (1-theta)*width
                lo, hi = -a, b
                actual = closed_cusp(hi, B)-closed_cusp(lo, B)
                independent = series_cusp(b, B, 1)-series_cusp(a, B, -1)
                ck(actual.overlaps(independent), 'crossing_and_tie_full_weight_identity')
                s, t, r = 1/(B+ab(b)), 1/(B-ab(a)), 1/B
                d = ab(width)/((B-ab(a))*(B+ab(b)))
                aw = (2*r*r-s*s-t*t)/(2*d)
                lam = (1/ab(width)).log()
                ent = actual/d-lam*aw
                bound = t*t/s*(1+arb(2).log())
                ck(abs(ent) < bound, 'actual_mass_entropy_bound')
                eta = (s+t-2*r)/d
                left_distance, right_distance = r-s, t-r
                corr = (left_distance*left_distance+right_distance*right_distance)/(2*d)
                ck((aw+r*eta+corr).contains(0), 'asymmetry_with_exact_weight')
                ck(corr*lam < ab(Q(1,3))**2/(2*arb.const_e()),
                   'geometric_log_charge_has_no_inverse_gap')
                fixtures += 1
    return fixtures


def native_and_constants():
    old_path = ROOT/'r597/native_child.json'
    old = json.loads(old_path.read_text())
    finite_path = ROOT/'r597/refined_source.json'
    finite = json.loads(finite_path.read_text())
    earlier = json.loads((ROOT/'r596/refined_source.json').read_text())
    initial = ROOT/'r519/input.json'
    ck(sha(initial) == old['input_sha256'] == finite['input_sha256'],
       'literal_original_fixed_T0_source')
    for name, value in earlier['error_components'].items():
        ck(finite['error_components'][name] == value, 'all_nine_analytic_debits_retained')
    row = next(row for row in old['centers'] if row['stage'] == 2803)
    q, qp = int(row['q']), int(row['qprev'])
    alpha = Q(qp, q)
    parent = Q(*map(int, row['r']))
    lo, hi = [Q(*map(int, z)) for z in old['original_root_band']]
    s, t = q*q*(parent-hi), q*q*(parent-lo)
    r = 1/(3+alpha)
    child = parent-Q(1, q*(3*q+qp))
    ck(Q(1,4) < s < r < t < Q('0.268'), 'native_unchanged_containing_domain')
    ck(child.denominator == 3*q+qp, 'full_child_denominator_preserved')
    ck(q.bit_length() == 4793 and child.denominator.bit_length() == 4795,
       'distinct_parent_child_denominator_bits')
    kappa = (2*arb.pi()).log()-arb.const_euler()
    Gmax = 4*kappa+2/arb.const_e()
    ck(Gmax < arb('5.779'), 'explicit_complete_G_bound')
    M, S, T = arb.pi()**2/36, arb('0.25'), arb('0.268')
    omega = T*(550+521*(1/T).log())
    root_error = omega+1+3*M*T*T+2*Gmax*T
    entropy = T*T/S*(1+arb(2).log())
    geometry = T*T/(2*arb.const_e())
    ck(root_error < 336, 'complete_root_transport_debit')
    ck(entropy < arb('0.487'), 'signed_cusp_entropy_debit')
    ck(geometry < arb('0.014'), 'signed_cusp_geometry_debit')
    ck(root_error+entropy+geometry+1 < 338, 'complete_crossing_asymmetry_debit')
    A_min = min(-arb(x).upper() for x in row['p'])
    ck(A_min > arb('2.9e4074'), 'unchanged_actual_slope_magnitude_lower_bound')
    crossing_gap = (A_min-338)/ab(r)+2*arb(q).log()-2*T.log()
    ck(crossing_gap > arb('1.098e4075'), 'conditional_crossing_gap_lower_bound')
    A0 = arb('2.9e4074')
    ck(arb(1100).log()+7000+(1+A0).log() < A0/2,
       'retained_R598_actual_crossing_residual_less_than_one')
    A_max = max(-arb(x).lower() for x in row['p'])
    height_prefactor_log = ((A_max+340+arb('0.268')*A0)/arb(q)).log()
    ck(height_prefactor_log < 6061, 'conditional_negative_center_window_log_prefactor')
    height = old['fixed_stage2803_fan']['samples']['3']['F']
    ck(arb(height[0]) < 0 and arb(height[1]) > 0,
       'original_third_child_height_remains_unresolved')
    return alpha, {
        'input_sha256': sha(initial),
        'physical_source_sha256': sha(old_path),
        'finite_source_sha256': sha(finite_path),
        'source_parameters_retained': {k: finite[k] for k in ('K_bits','B_bits','left','right','h')},
        'analytic_debits_retained': len(earlier['error_components']),
        'parent_denominator_bits': q.bit_length(),
        'child_denominator_bits': child.denominator.bit_length(),
        'G_absolute_bound': outer(Gmax),
        'whole_root_transport_debit': outer(root_error),
        'entropy_debit': outer(entropy),
        'geometric_log_debit': outer(geometry),
        'conditional_crossing_gap_lower_expression': outer(crossing_gap),
        'conditional_negative_center_window_log_prefactor': outer(height_prefactor_log),
        'unchanged_third_child_F': height,
    }


def main():
    ctx.prec = 1024
    symbolic_controls()
    alpha, native = native_and_constants()
    fixtures = finite_cusp_controls(alpha)
    out = {
        'scope': 'written literal-source weighted identity and conditional actual-crossing certificate',
        'program_sha256': sha(Path(__file__)),
        **native,
        'synthetic_cusp_fixtures': fixtures,
        'actual_mass': 'd=t-s=ell/((B-a)*(B+b))=q^2*Delta',
        'exact_root_identity': 'T_W=p+epsJ-L-3*Avg(u^2*Phi)+2*T_G',
        'crossing_asymmetry': 'abs(r*eta*log(1/ell)-A)<338; eta=(t+s-2*r)/(t-s)>0',
        'literature_source': 'Balazard-Martin arXiv:1305.4395 (39),(40),(44),(45),(57),(70)',
        'same_side_sign_exclusion_claimed': False,
        'actual_crossing_acquired': False,
        'new_height_sign_acquired': False,
        'both_original_fixed_T0_equations_and_literal_N_retained': True,
        'inherited_physical_Green_realization_is_Lean_verified': False,
        'original_pair_exclusion_claimed': False,
        'Lean_verification_claimed': False,
        'verified_metric_delta': 0,
        'assertions': dict(COUNTS),
        'total_assertions': sum(COUNTS.values()),
    }
    (HERE/'signed_source_bridge.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'assertions': out['total_assertions'], 'fixtures': fixtures,
                      'root_debit': out['whole_root_transport_debit'],
                      'crossing_gap': out['conditional_crossing_gap_lower_expression']}, indent=2))


if __name__ == '__main__':
    main()
