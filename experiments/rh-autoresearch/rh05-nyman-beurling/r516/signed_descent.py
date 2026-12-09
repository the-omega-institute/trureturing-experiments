"""Exact diagnostics for signed CF transport; not Lean/kernel verification.

The symbolic source is a polynomial used only to check covariance algebra.
The final geometry uses the unchanged r514 actual-return corridor. Its
analytic realization and the finite Wilton cocycle remain written suppliers.
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import sympy as s
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = {}


def check(condition, category):
    assert condition, category
    COUNTS[category] = COUNTS.get(category, 0) + 1


def zero(expr, category):
    check(s.cancel(expr) == 0, category)


def cf(value):
    digits = []
    while value:
        value = 1 / value
        a = value.numerator // value.denominator
        digits.append(a)
        value -= a
    return digits


def matrix(digits):
    p0, p1, q0, q1 = 0, 1, 1, 0
    for a in digits:
        p0, p1, q0, q1 = a*p0+p1, p0, a*q0+q1, q0
    return p0, p1, q0, q1


def covariance():
    z, x = s.symbols('z x', real=True)
    f = (x**3 + 2*x*x + x + 3)/7
    prefixes = ((2,), (3,), (1, 2), (3, 4), (2, 3, 1),
                (1, 1, 2, 3), (4, 2, 1, 5))
    records = []
    for digits in prefixes:
        p, pp, q, r = matrix(digits)
        eps = (-1)**len(digits)
        Q = q+r*z
        h = (p+pp*z)/Q
        check(pp*q-p*r == eps, 'determinant')
        zero(s.diff(h,z)-eps/Q**2, 'oriented_jacobian')
        for z0, z1 in ((s.Rational(1,5),s.Rational(4,5)),
                       (s.Rational(1,3),s.Rational(2,3))):
            x0, x1 = h.subs(z,z0), h.subs(z,z1)
            Q0 = Q.subs(z,z0)
            E = (x-x0)*(x-x1)*(1+x)
            g = f+E
            B = 1/(1+x)
            A = s.diff(g,x)-B*E
            m = (1+x0)/(1+x)
            UK = -s.diff(f,x).subs(x,h)+eps*s.diff(f,x).subs(x,z)/Q
            psi = f.subs(x,h)-f.subs(x,z)/Q**3
            gamma = Q**3*(g.subs(x,h)-psi)
            Et = gamma-f.subs(x,z)
            At = eps*Q*(A.subs(x,h)+UK)
            Bt = eps*B.subs(x,h)/Q**2+3*r/Q
            M = m.subs(x,h)*Q0**3/Q**3
            zero(s.diff(psi,z)+eps*UK/Q**2-3*r*f.subs(x,z)/Q**4,
                 'cubic_source_identity')
            zero(Et-Q**3*E.subs(x,h), 'graph_identity')
            zero(s.diff(gamma,z)-At-Bt*Et, 'transformed_ode')
            zero(s.diff(M,z)+Bt*M, 'integrating_factor')
            zero(M.subs(z,z0)-1, 'integrating_factor')
            zero(M*At-Q0**3*m.subs(x,h)*(A.subs(x,h)+UK)*s.diff(h,z),
                 'force_flux_covariance')
            zero(M*s.diff(f,x).subs(x,z)-Q0**3*m.subs(x,h)*
                 (s.diff(f,x).subs(x,h)+UK)*s.diff(h,z),
                 'source_flux_covariance')
            zero(M*Et-Q0**3*(m*E).subs(x,h), 'weighted_defect')
            zero(Et.subs(z,z0), 'two_root_equations')
            zero(Et.subs(z,z1), 'two_root_equations')
            zero(x1-x0-eps*(z1-z0)/(Q.subs(z,z1)*Q0),
                 'oriented_distance')
            # In the same GLOBAL factor the two anchor defects cancel.
            c = (x0+x1)/2
            integrand = s.cancel(s.diff(m*E,x))
            primitive = s.integrate(integrand,x)
            left = primitive.subs(x,c)-primitive.subs(x,x0)
            right = primitive.subs(x,x1)-primitive.subs(x,c)
            zero(left-(m*E).subs(x,c), 'rational_split_defect')
            zero(right+(m*E).subs(x,c), 'rational_split_defect')
            check((m*E).subs(x,c) != 0, 'rational_split_negative_control')
            check(s.cancel(s.diff(gamma,z)-Q*(A.subs(x,h)+UK)-Bt*Et) != 0
                  if eps == -1 else True, 'parity_negative_control')
            check(s.cancel(M*Et-(m*E).subs(x,h)) != 0,
                  'cubic_weight_negative_control')
        records.append({'digits':list(digits),'parity':eps})
    return records


def geometry():
    path = ROOT/'r514/transport_cell.json'
    old = json.loads(path.read_text())
    lo, hi = [F(int(a),int(b)) for a,b in old['certificates'][1]['corridor']]
    c = F(*map(int,old['mediant']))
    check(lo<c<hi, 'unchanged_corridor')
    digits = cf(c)
    if len(digits)%2 == 0:
        check(digits[-1] >= 2, 'odd_expansion')
        digits[-1:] = [digits[-1]-1,1]
    p,pp,q,r = matrix(digits)
    check(len(digits)%2==1, 'odd_expansion')
    check(F(p,q)==c, 'odd_expansion')
    check(pp*q-p*r==-1, 'odd_expansion')
    check(0<=r<q, 'odd_expansion')
    distance = c-lo
    boundary = (1/distance-q*r)/(q*q)
    b0 = max(1,boundary.numerator//boundary.denominator+1)
    if b0>1:
        check(F(p*(b0-1)+pp,q*(b0-1)+r)<=lo,
              'minimal_containment_digit')
    # h_j(1/(b+z)) is an even descendant, lying to the LEFT of c.
    for b in (b0,b0+1,2*b0,10*b0):
        def child(z):
            return F(p*(b+z)+pp,q*(b+z)+r)
        check(lo<child(0)<child(1)<c<hi, 'descendant_containment')
        for z in (F(0),F(1,3),F(1)):
            t = 1/(b+z)
            check((q+r*t)*(b+z)==q*(b+z)+r, 'composed_denominator')
            check(1/q-1/(q+r*t) >= 0, 'positive_denominators')
        check(p*(q*b+r)-(p*b+pp)*q==1, 'even_descendant')
    # log(a+1)<=a and every beta<=1 give this explicit finite prefix cap.
    Cj = sum(a+3 for a in digits)
    inp = json.loads((ROOT/'r513/input.json').read_text())
    Yupper = int(inp['chart_integer'])+2
    qc, rc = int(inp['chart_q']),int(inp['chart_r'])
    Amax = F(qc+rc)*(F(17,16)*Yupper+8)
    threshold = 3+(q+r)*(Amax+Cj)
    # Never construct exp(threshold), nor an integer with that many digits.
    check(threshold>3, 'force_sign_threshold')
    check(Cj-(threshold-3)/(q+r)+Amax==0, 'force_sign_threshold')
    ctx.prec = 256
    log_threshold = (arb(threshold.numerator)/threshold.denominator).log()/arb(10).log()
    check(4046<log_threshold<4047, 'directed_force_threshold')
    return {'corridor_input_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'original_source_input_sha256':hashlib.sha256((ROOT/'r513/input.json').read_bytes()).hexdigest(),
            'anchor':[str(c.numerator),str(c.denominator)],
            'odd_prefix_digits':digits,'odd_prefix_length':len(digits),
            'odd_prefix_matrix':list(map(str,(p,pp,q,r))),
            'finite_U_prefix_cap':Cj,'containment_digit_lower_bound':str(b0),
            'force_threshold_log_b_numerator':str(threshold.numerator),
            'force_threshold_log_b_denominator':str(threshold.denominator),
            'force_threshold_decimal_length':len(str(threshold.numerator))-len(str(threshold.denominator))+1,
            'log10_force_log_b_threshold':log_threshold.str(55),
            'actual_root_pair_produced':False}


if __name__ == '__main__':
    charts = covariance()
    actual = geometry()
    result = {'scope':'exact finite diagnostics; no Lean/kernel acceptance',
              'repo_input':'9c75bcd6bd0b9347cf34acb24751e29e4f55c226',
              'symbolic_source':'polynomial controls only; not a replacement for literal Bernoulli source',
              'geometry':actual,'checked_charts':charts,'counts':COUNTS,
              'assertions':sum(COUNTS.values())}
    (HERE/'signed_descent.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'assertions':result['assertions'],'counts':COUNTS,
                      'odd_prefix_length':actual['odd_prefix_length'],
                      'Cj':actual['finite_U_prefix_cap'],
                      'b0':actual['containment_digit_lower_bound'],
                      'force_log_b_decimal_length':actual['force_threshold_decimal_length']}))
