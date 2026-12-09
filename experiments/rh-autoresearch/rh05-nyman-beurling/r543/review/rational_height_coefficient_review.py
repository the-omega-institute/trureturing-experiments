"""Independent BBLS rational-height coefficient and normalization controls.

Primary Proposition 89 supplies the closed form. Finite diagnostics check
its rational map, coefficient sign and reciprocal consistency; no lower
bound theorem for the Euler--Mascheroni combination is asserted.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import math
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 512
HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1]/'r541'/'signed_secondary_cusp.json'
d = json.loads(OLD.read_text())
CNT = Counter()

def check(ok, key):
    assert ok, key
    CNT[key] += 1

def ball(x):
    x = F(x)
    return arb(x.numerator)/x.denominator

def enc(x):
    return [x.lower().str(65), x.upper().str(65)]

Q, P = int(d['physical_cusp_denominator']), int(d['physical_cusp_numerator'])
r = F(P, Q)+F(5, Q*Q)
v = (1000*r+1)/(2001*r+2)
w = F(1000,2001)
check(v-w == 1/(2001*(2001*r+2)), 'exact_original_argument_shift')
check(w < v < 1, 'both_arguments_below_one')
check(v.denominator == 2001*r.numerator+2*r.denominator,
      'full_reduced_argument_denominator')
check(math.gcd(1000*r.numerator+r.denominator,
               2001*r.numerator+2*r.denominator) == 1,
      'unimodular_argument_reduction')

def coeff(x):
    x = ball(x)
    return (1+x)/(2*x.sqrt())

cv, cw = coeff(v), coeff(w)
sqdiff = (v-w)*(1-1/(v*w))/4
stable = ball(sqdiff)/(cv+cw)
check(sqdiff < 0 and stable < 0, 'kappa_coefficient_strictly_negative')
for a in range(1, 17):
    for b in range(1, 17):
        x, y = F(a,b), F(3,5)
        left = (x+1)**2/(4*x)-(y+1)**2/(4*y)
        right = (x-y)*(1-1/(x*y))/4
        check(left == right, 'exact_coefficient_square_difference')

pi = arb.pi()
kap = (2*pi).log()-arb.const_euler()
def V(a,b):
    return sum((ball(F((j*a)%b,b))*(pi*j/b).cot()
                for j in range(1,b)),arb(0))

def Aclosed(x):
    x = F(x)
    a,b = x.numerator,x.denominator
    z = ball(x)
    return ((1-z)*z.log()/2+(1+z)*kap/2
            -pi*(V(a,b)+V(b,a))/(2*b))

check(Aclosed(F(1)).overlaps(kap), 'prop89_unit_normalization')
for a in range(1,9):
    for b in range(1,9):
        x = F(a,b)
        direct = Aclosed(x)
        reciprocal = ball(x)*Aclosed(1/x)
        check(direct.overlaps(reciprocal), 'prop85_prop89_reciprocal_consistency')
        check((direct/ball(x).sqrt()).overlaps(
            Aclosed(1/x)/ball(1/x).sqrt()),
            'normalized_height_reciprocal_consistency')

result = {
    'scope':'independent primary-source formula audit and finite diagnostics, not Lean acceptance',
    'primary_pdf_sha256':'4c786619a6d2a81b1de6808f489a8a4f8c85de42d4a50d5c20f58f4a518fd9f9',
    'primary_formula_locator':'printed page39 Proposition89; page38 Proposition85',
    'r541_input_sha256':hashlib.sha256(OLD.read_bytes()).hexdigest(),
    'full_rational_argument_denominator_digits':len(str(v.denominator)),
    'stable_nonzero_kappa_coefficient_difference':enc(stable),
    'standard_Baker_log_algebraic_hypotheses_automatically_discharged':False,
    'transcendence_impossibility_or_no_other_route_claimed':False,
    'original_fixed_height_changed':False,
    'assertions':dict(CNT),
    'total_assertions':sum(CNT.values()),
}
(HERE/'rational_height_coefficient_review.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
