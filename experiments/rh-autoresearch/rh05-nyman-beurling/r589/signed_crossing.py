"""Complete signed phase-four chord and unchanged physical center acquisition.

Python >=3.12, SymPy, python-flint. Finite controls, not Lean acceptance.
Fitted-J fixtures do not replace the original fixed-height graph.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

import sympy as sp
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def read(p):
    return json.loads(p.read_text())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check(v, label):
    assert v, label
    COUNTS[label] += 1


def ball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def outer(x):
    return [x.lower().str(90, more=True), x.upper().str(90, more=True)]


def omega(u):
    return u * (550 - 521 * u.log())


def integral_omega(u):
    return u*u*(arb(1621)/4-arb(521)/2*u.log())


def xlog(x):
    return arb(0) if x == 0 else x*x.log()


def symbolic_controls():
    s, t, r = sp.symbols('s t r', positive=True)
    a, b, delta = r-s, t-r, t-s
    W = (t*t*b-s*s*a)/(r*delta)
    eta = (b-a)/delta
    check(sp.factor(W-r*eta-(2*(a*a+b*b)+(b**3-a**3)/r)/delta) == 0,
          'exact_geometric_coefficient')
    theta = t*a/(r*delta)
    check(sp.factor(1-theta-s*b/(r*delta)) == 0, 'phase_fraction_partition')
    check(sp.factor(W-(t*t/s*(1-theta)-s*s/t*theta)) == 0,
          'phase_and_geometric_coefficients_agree')
    M, C, A, L, ej, Rs, Rt, lam, lt, lnt = sp.symbols(
        'M C A L ej Rs Rt Lambda logtheta logonethet', real=True)
    hs, ht = a/(r*s), b/(r*t)
    Ps = M+hs*(-lam+lt+C)+Rs
    Pt = M+ht*(-lam+lnt+C)+Rt
    Z = s*s+s*t+t*t
    V = t*t/s*(1-theta)*lnt-s*s/t*theta*lt
    Rsec = (t**3*Rt-s**3*Rs)/delta
    actual = -A-L+ej-(t**3*Pt-s**3*Ps)/delta
    expected = W*lam-(A+L+M*Z+C*W+V+Rsec-ej)
    check(sp.factor(actual-expected) == 0, 'exact_signed_complete_crossing_chord')
    D, Js, Jr, logh, logs, logr, Eh = sp.symbols('D Js Jr logh logs logr Eh')
    hs = (r-s)/(r*s)
    Fs = D-s*logs+Js-s**3*(M+hs*logh+C*hs+Eh)
    Fr = D-r*logr+Jr-r**3*M
    height_rhs = -(r*logr-s*logs)+(Jr-Js)-M*(r**3-s**3)+s**3*(hs*logh+C*hs+Eh)
    check(sp.factor(Fr-Fs-height_rhs) == 0, 'exact_center_height_source_sign')


def rational_source_controls():
    module_path = ROOT/'r581/joint_turning_certificate.py'
    spec = importlib.util.spec_from_file_location('retained_rational_phi', module_path)
    retained = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(retained)
    phi = retained.full_rational_phi
    M, C = arb.pi()**2/36, (2*arb.pi()).log()-arb.const_euler()-1
    fixtures = 0
    for alpha in (Q(1,2), Q(3,4), Q(1)):
        rr = 1/(4+alpha)
        for hs in (Q(0), Q(1,64), Q(1,8), Q(1,4)):
            for ht in (Q(0), Q(1,64), Q(1,8), Q(1,4)):
                if hs+ht == 0:
                    continue
                sf, tf = 1/(4+alpha+hs), 1/(4+alpha-ht)
                check(Q(3,16) < sf < tf < Q(1,4), 'fixture_in_general_domain')
                s, t, r, hsb, htb = map(ball, (sf, tf, rr, hs, ht))
                d, nu = ball(tf-sf), ball(hs+ht)
                Ps, Pt = phi(hs), phi(ht)
                Es = Ps-M-xlog(hsb)-C*hsb
                Et = Pt-M-xlog(htb)-C*htb
                for h, E in ((hsb, Es), (htb, Et)):
                    check((E+h*h/2).contains(0) if h == 0 else
                          abs(E+h*h/2) < 8*M/3*h**3, 'complete_cusp_remainder')
                W = (t**3*htb-s**3*hsb)/d
                theta = ball(hs/(hs+ht))
                V = t*t/s*xlog(1-theta)-s*s/t*xlog(theta)
                Rsec = (t**3*Et-s**3*Es)/d
                L = (t*t.log()-s*s.log())/d
                Z = s*s+s*t+t*t
                mean = (integral_omega(t)-integral_omega(s))/d
                lam = -nu.log()
                for beta in (-1, 0, 1):
                    ej = beta*mean
                    p = L+(t**3*Pt-s**3*Ps)/d-ej
                    D = s*s.log()-p*s-beta*integral_omega(s)+s**3*Ps
                    check((D-t*t.log()+p*t+beta*integral_omega(t)-t**3*Pt).contains(0),
                          'both_fitted_root_equations')
                    check((W*lam-(-p+L+M*Z+C*W+V+Rsec-ej)).contains(0),
                          'literal_complete_source_signed_identity_including_ties')
                    check(abs(W*lam+p) < 322, 'general_chord_debit')
                    check(abs(r*ball((tf+sf-2*rr)/(tf-sf))*lam+p) < 323,
                          'general_geometric_debit')
                    center = D-r*r.log()+p*r+beta*integral_omega(r)-r**3*M
                    from_left = -(r*r.log()-s*s.log())+p*(r-s)+beta*(integral_omega(r)-integral_omega(s))
                    from_left += -M*(r**3-s**3)+s**3*(xlog(hsb)+C*hsb+Es)
                    check((center-from_left).contains(0), 'literal_center_height_source_sign_including_tie')
                    fixtures += 1
    return {'fitted_J_fixtures': fixtures, 'rational_source_program_sha256': sha(module_path)}


def native_consumer():
    ctx.prec = 22000
    inp = read(ROOT/'r519/input.json')
    smooth_data = read(ROOT/'r519/smooth.json')
    src = read(ROOT/'r588/refined_source.json')
    native = read(ROOT/'r588/native_child.json')
    phy = read(ROOT/'r558/joint_supplier.json')['physical']
    row = native['centers'][-1]
    check(row['stage'] == 2787 and row['epsilon'] == -1, 'same_fixed_odd_center')
    check(sha(ROOT/'r519/input.json') == src['input_sha256'] == native['input_sha256'] ==
          smooth_data['input_sha256'] ==
          'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
          'unchanged_original_input')
    check(src['program_sha256'] == sha(ROOT/'r588/refine_source.py'), 'retained_source_identity')
    analytic = sum((arb(x).upper() for x in src['error_components'].values()), arb(0))
    source = (arb(src['finite_grid'])+arb(0, analytic.upper())).union(arb(src['complete_source']))
    scale = arb(10)**smooth_data['smooth_floor_places']
    smooth = arb(2*int(smooth_data['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(smooth_data['complete_Green_error']).upper(),
                sum((arb(x).upper() for x in smooth_data['Green_error_components']), arb(0)).upper())
    anchor = smooth-source+arb(0,green)
    Y = arb(phy['fresh_Y_ball_absolute_precision_retained'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    c = Q(int(row['r'][0]), int(row['r'][1]))
    q, qp = int(row['q']), int(row['qprev'])
    alpha, rr = Q(qp,q), Q(q,4*q+qp)
    Q4 = 4*q+qp
    c4 = c-Q(1,q*Q4)
    check(c.denominator == q and c4.denominator == Q4, 'full_reduced_physical_denominators')
    check(q*q*(c-c4) == rr, 'same_original_chart_center_four')
    low, high = (Q(int(a),int(b)) for a,b in native['original_root_band'])
    check(low < c4 < high, 'phase_four_crosses_acquired_tube_only')
    ulo, uhi = sorted((q*q*(c-low), q*q*(c-high)))
    S, T = Q('0.1925573'), Q('0.2325078')
    check(S < ulo < rr < uhi < T, 'same_original_root_coordinate_domain')
    check(T/(1-alpha*T) < 1, 'whole_normalized_segment_in_same_ordered_cylinder')
    def in_domain(x):
        return abs(arb(smooth_data['original_window_coordinate'])+Y*ball(x-yc)) < 1
    check(in_domain(c) and in_domain(c-T/(q*q)),
          'whole_normalized_segment_in_original_physical_domain')
    displacement = ball(abs(c4-yc))
    allowance = 14*displacement+displacement*(-displacement.log()+arb(3)/2)
    F4 = anchor+Y*ball(c4-yc)+arb(0,allowance.upper())
    check(in_domain(c4),
          'center_four_in_original_physical_supplier_domain')
    check(F4.lower() < 0 < F4.upper(), 'actual_center_height_sign_unresolved')
    M, C = arb.pi()**2/36, (2*arb.pi()).log()-arb.const_euler()-1
    S, T, r = map(ball, (S,T,rr))
    nu_max = 1/S-1/T
    check(nu_max < 1, 'all_acquired_crossings_have_small_actual_reciprocal_width')
    # Whole-domain estimates, not endpoint sampling of a desired theorem.
    width = T-S
    smooth_debit = omega(T)
    entropy_debit = 2*T*T/(S*arb(1).exp())
    remainder_debit = T*width/(2*r*r)+(8*M/3)*width**2/r**3
    debit = 1+smooth_debit+3*M*T*T+C*T*T/S+entropy_debit+remainder_debit
    geometric_debit = (2+width/r)*T*T/arb(1).exp()
    check(debit < 307 and debit+geometric_debit < 308, 'native_uniform_signed_and_geometric_debits')
    A = arb(q)*(Y+arb(0,(14+arb(q).log()+2).upper()))+C
    old_barrier = arb(native['complete_source_gap_barrier'][0]).union(
        arb(native['complete_source_gap_barrier'][1]))
    B0 = ball(Q('3.24693'))*arb(10)**4068
    check(old_barrier > B0, 'stronger_original_gap_barrier_retained')
    crossing_barrier = (A-308)/r+2*arb(q).log()-2*T.log()
    check(crossing_barrier > old_barrier, 'crossing_branch_gap_barrier_stronger')
    # Retain the exponential result in logarithmic form, without evaluating
    # an exp whose exponent would itself require thousands of decimal digits.
    log_height_bound = -B0+(A+322+B0/4).log()-arb(q).log()
    height_prefactor_log = (A+322+B0/4).log()-arb(q).log()
    return {
        'input_sha256': sha(ROOT/'r519/input.json'),
        'source_sha256': sha(ROOT/'r588/refined_source.json'),
        'native_parent_sha256': sha(ROOT/'r588/native_child.json'),
        'normalized_phase_four': outer(r),
        'full_denominator_bits': Q4.bit_length(),
        'full_denominator_sha256': hashlib.sha256(str(Q4).encode()).hexdigest(),
        'F_at_physical_phase_four': outer(F4),
        'parent_q_cubed_F_at_phase_four': outer(arb(q)**3*F4),
        'source_radius_all_allowances_and_serialization': outer(source.rad()),
        'slope_magnitude_A': outer(A),
        'uniform_chord_error_upper': outer(debit),
        'uniform_geometric_extra_upper': outer(geometric_debit),
        'conditional_crossing_gap_barrier': outer(crossing_barrier),
        'ratio_to_retained_all_pair_barrier': outer(crossing_barrier/old_barrier),
        'strict_crossing_log_physical_height_upper': outer(log_height_bound),
        'physical_height_prefactor_log': outer(height_prefactor_log),
        'phase_four_center_height_resolved': False,
        'both_original_root_equations_and_literal_N_preserved': True,
        'both_roots_known_to_cross_phase_four': False,
    }


def main():
    ctx.prec = 1536
    symbolic_controls()
    fixtures = rational_source_controls()
    native = native_consumer()
    out = {'scope': 'written conditional mathematics and finite directed controls; not Lean',
           'program_sha256': sha(Path(__file__)), **fixtures, **native,
           'original_root_exclusion_claimed': False, 'Lean_verification_claimed': False,
           'verified_metric_delta': 0, 'assertions': dict(COUNTS),
           'total_assertions': sum(COUNTS.values())}
    (HERE/'signed_crossing.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__ == '__main__':
    main()
