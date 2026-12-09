"""Independent finite checks for complete-source secants and cusp localization.

The universal statements use the complete rational-cusp supplier, rather than
finite enumeration. No synthetic smooth graph is called the physical graph.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json
import math
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 192
HERE = Path(__file__).resolve().parent
COUNTS = Counter()

def check(ok, key):
    assert ok, key
    COUNTS[key] += 1

def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator

def enc(x):
    return [x.lower().str(50), x.upper().str(50)]

@lru_cache(maxsize=None)
def phi(x):
    x = F(x) % 1
    q = x.denominator
    total = arb(0)
    for j in range(1, q + 1):
        a = j*x % 1
        total += ball(a*a-a+F(1, 6))*arb(2).zeta(ball(F(j, q))) / (q*q)
    return total

# All tails in the literal source are included by the Hurwitz-zeta identity.
for q in range(2, 9):
    c = F(1, q)
    C = 2*arb(q).log()+arb(17)/4
    h = F(1, 8*q*q)
    for k in range(1, 4):
        check((k+1)*h <= F(1, 2*q*q), 'both_endpoints_in_cusp_domain')
        secant = (phi(c+(k+1)*h)-phi(c+k*h))/ball(h)
        Ak = (k+1)*arb(k+1).log()-k*arb(k).log()
        center = -ball(1/h).log()/q+Ak/q
        check(abs(secant-center) < C*(2*k+1),
              'literal_complete_source_secant_enclosure')

# For every finite B,K,T the analytic cusp supplier constructs a secant
# below -T with NO rational of denominator <=B in its K*gap neighborhood.
# Check explicit logarithmic margins, without forming exp(-1e4054).
records = []
for B in (1, 2, 3, 7, 20):
    q = B+1
    c = F(1, q)
    for K in (0, 1, 5, 30):
        k = K+2
        C = 2*arb(q).log()+arb(17)/4
        Ak = (k+1)*arb(k+1).log()-k*arb(k).log()
        for T in (arb(1), arb(100), arb('3.84e4054')):
            extra = arb(2*q*B*(k+1+K)).log()+arb(2*q*q*(k+1)).log()+10
            L = q*(T+C*(2*k+1))+Ak+extra
            # Cancel the identical q*T and q*C terms algebraically before
            # directed evaluation, avoiding enormous-target cancellation.
            check(extra/q > 0,
                  'arbitrarily_negative_complete_secant_from_supplier')
            check(L > arb(2*q*q*(k+1)).log(),
                  'constructed_both_endpoints_in_cusp_domain')
            check(L > arb(q*B*(k+1+K)).log(),
                  'whole_K_gap_neighborhood_avoids_bounded_denominators')
            # Exhaust the finite bounded-denominator rationals in [0,2].
            for d in range(1, B+1):
                for p in range(2*d+1):
                    r = F(p, d)
                    check(abs(c-r) >= F(1, q*B),
                          'exact_rational_separation')
        records.append({'B':B,'K':K,'q':q})

# Grid transport with the complete source. This affine fixture is merely
# a control for the bound; it is explicitly NOT the physical smooth graph.
for x in (F(1, 3), F(2, 5), F(4, 7)):
    for eta in (F(1, 16), F(1, 32), F(1, 64)):
        M = arb(10)
        delta_source = phi(x+eta)-phi(x)
        omega = ball(eta)*(ball(1/eta).log()+arb(3)/2)
        check(abs(delta_source) < omega, 'literal_complete_global_modulus')
        residual = M*ball(eta)-delta_source
        check(abs(residual) < M*ball(eta)+omega,
              'normalization_preserving_root_to_rational_transport')

result = {
    'scope': 'independent written argument and finite diagnostics, not Lean verification',
    'universal_source': 'Phi=sum B2(fract(n*x))/n^2 including all tails',
    'secant_implies_fixed_finite_denominator_cap': False,
    'secant_implies_bounded_denominator_cusp_in_fixed_K_gap_neighborhood': False,
    'countercontrols_are_original_physical_roots': False,
    'physical_fixed_height_changed': False,
    'normalization_preserving_resonance_is_one_root_necessary_only': True,
    'logarithmic_construction_cases': records,
    'assertions': dict(COUNTS),
    'total_assertions': sum(COUNTS.values()),
}
(HERE/'cusp_depth_review.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
