"""Directed finite controls for a written rational-height multiplicity argument.

This does not verify Baker's theorem, the universal height theorem, an actual
physical root, or any Lean declaration. The original physical height is fixed.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 384
HERE = Path(__file__).resolve().parent
counts = Counter()
coverage = Counter()

def check(condition, key):
    assert condition, key
    counts[key] += 1

def ball(r):
    r = F(r)
    return arb(r.numerator) / r.denominator

def out(x):
    return [x.lower().str(45), x.upper().str(45)]

pi = arb.pi()
kappa = (2*pi).log() - arb.const_euler()

def V(a, b):
    # Literal full sum, including its rational weights, with no paired formula.
    return sum((arb((a*j) % b)/b * (pi*j/b).cot()
                for j in range(1, b)), arb(0))

def data(v):
    a, b = v.numerator, v.denominator
    z = ball(v)
    root = z.sqrt()
    c = (z+1)/(2*root)
    d = (1-z)/(2*root)
    f = d*z.log()
    e = -(V(a, b) + V(b, a))/(2*arb(a*b).sqrt())
    return c, f, e, c*kappa+f+pi*e

vs = sorted({F(a, b) for b in range(1, 15) for a in range(1, b+1)}, reverse=True)
D = {v: data(v) for v in vs}
for v in vs:
    c, f, e, H = D[v]
    cr, fr, er, Hr = data(1/v)
    check((c-cr).contains(0) and (f-fr).contains(0) and (e-er).contains(0),
          'reciprocal_formula_components')
    check((H-Hr).contains(0), 'reciprocal_height')
    check((c*c-1-((1-ball(v))/(2*ball(v).sqrt()))**2).contains(0),
          'hyperbolic_algebra')

# Independent literal-integral controls. Between integer and v-integer walls
# the integrand is an explicit rational function. The complete omitted tail
# is nonnegative and at most 1/R. These are finite formula controls only.
R = 128
for v in (F(1),F(1,2),F(2,3),F(1,3),F(2,5),F(3,7)):
    walls = sorted({F(j) for j in range(R+1)} |
                   {F(j)/v for j in range(int(R*v)+1)} | {F(R)})
    total = arb(0)
    for a,b in zip(walls,walls[1:]):
        mid=(a+b)/2
        n,m=mid.numerator//mid.denominator,(v*mid).numerator//(v*mid).denominator
        term=ball(v*(b-a))
        if a:
            term-=ball(m+v*n)*(ball(b)/ball(a)).log()
            term+=ball(n*m*(1/a-1/b))
        total+=term
    value = ball(v).sqrt()*D[v][3]
    check(value>total and value<total+arb(1)/R,
          'literal_autocorrelation_integral_complete_positive_tail')

# Each ordered triple c1<c2<c0 has positive strict Jensen determinant.
# Check all triples in a modest bank, including multiplicatively dependent
# sources and the v=1 endpoint. Finite controls do not replace concavity proof.
bank = [F(1), F(4,5), F(2,3), F(1,2), F(1,3), F(1,4), F(1,8), F(1,9)]
samples = []
for v1, v2, v0 in combinations(bank, 3):
    c1,f1,e1,H1 = D[v1]
    c2,f2,e2,H2 = D[v2]
    c0,f0,e0,H0 = D[v0]
    s, u, t = c0-c1, c0-c2, c2-c1
    check(s>0 and u>0 and t>0, 'ordered_algebraic_weights')
    check((s-u-t).contains(0), 'annihilate_constant')
    check((s*c2-u*c1-t*c0).contains(0), 'annihilate_kappa')
    J = s*f2-u*f1-t*f0
    lower = 2/(3*c0**3)*(c0-c1)*(c2-c1)*(c0-c2)
    check(J>lower>0, 'strict_concavity_quantitative_log_component')
    L = J+pi*(s*e2-u*e1-t*e0)
    check((L-(s*H2-u*H1-t*H0)).contains(0), 'complete_height_determinant')
    check(not L.contains(0), 'finite_full_determinant_separation')
    if L < 0:
        coverage['negative_full_determinant_with_positive_log_component'] += 1
    if v1 == 1:
        coverage['endpoint_one_included'] += 1
    samples.append({'v':[str(v1),str(v2),str(v0)],'log_component':out(J),
                    'full_determinant':out(L), 'log_lower_bound':out(lower)})

# Strict f'' negativity including its removable endpoint. Its analytic proof
# is separate; these controls sample t without differentiating a series.
for t in [arb(1)/10**k for k in range(1,8)] + [arb(j)/8 for j in range(1,41)]:
    sh,ch=t.sinh(),t.cosh()
    curvature=2*(sh*ch-t)/(sh**3)
    check(curvature>4/(3*ch**3)>0, 'positive_negative_second_derivative')

# Exact interval algebra and exact physical rational-map injectivity.
for c1,c2,c0 in [(F(1),F(3,2),F(2)),(F(5,4),F(7,4),F(3))]:
    s,u,t=c0-c1,c0-c2,c2-c1
    for B1 in (F(1,100),F(1,3)):
        for B2 in (F(1,200),F(2,7)):
            for j in range(6):
                for k in range(6):
                    r1,r2=B1*j/5,B2*k/5
                    L=s*r2-u*r1
                    check(-u*B1 <= L <= s*B2, 'complete_two_slab_interval')

w=F(1000,2001)
def vphysical(y): return F(1000*y+1,2001*y+2)
for y1 in (F(1,3),F(1),F(100),F(10**30)):
    for y2 in (y1+1,y1+F(1,7)):
        v1,v2=vphysical(y1),vphysical(y2)
        check(w<v2<v1<F(1,2), 'original_rational_physical_arguments')
        check(v1-v2 == (y2-y1)/((2001*y1+2)*(2001*y2+2)),
              'exact_original_physical_difference')
        check((1/v1-w)*(1/v2-w)>0, 'no_physical_reciprocal_identification')

# Cusp-domain obstruction: a pair of gap delta can straddle at most one
# reduced r=p/q with both offsets <=1/(2q^2). This is a Farey fact, not an
# exclusion theorem for the original graph.
farey = sorted({F(0),F(1,2),F(1,3),F(2,3),F(1,5),F(2,5),F(3,5),F(4,5),F(1),F(7,11)})
for r1,r2 in combinations(farey,2):
    q1,q2 = r1.denominator,r2.denominator
    check(r2-r1 >= F(1,q1*q2) >= min(F(1,q1*q1),F(1,q2*q2)),
          'at_most_one_small_radius_cusp_for_one_straddling_pair')

# Adverse finite scope check: a positive log-only Jensen determinant is NOT
# a positive full determinant. The signed cotangent term is retained.
check(coverage['negative_full_determinant_with_positive_log_component'] > 0,
      'log_component_not_a_full_determinant_lower_bound')
result={'scope':'finite directed supporting diagnostics; written theorem uses external Baker',
        'fixed_trureturing_input':'0bfd2147cbda680ea2e9b4872abf86ad8ca7d1e5',
        'source':'BBLS math/0306251v1 Propositions 85 and 89',
        'rational_height_formula_bank':len(vs), 'triple_examples':samples,
        'counts':dict(counts), 'coverage':dict(coverage),
        'total_assertions':sum(counts.values()),
        'actual_original_root_or_irrational_exclusion_claimed':False,
        'universal_theorem_or_Baker_kernel_verified':False}
(HERE/'rational_height_determinant.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:result[k] for k in ('rational_height_formula_bank','counts','total_assertions')},indent=2))
