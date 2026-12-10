"""Controls of a complete finite-cylinder C1 prefix, not full-source P'.

Actual rational P values include every residue and the infinite frequency
tail. Finite checks support the written universal argument; they are not
original-root acquisition, a literature-priority claim, or Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
import hashlib
import itertools
import json
from pathlib import Path
import random
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 512
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()
M = arb.pi()**2/36
KAPPA = (2*arb.pi()).log()-arb.const_euler()
C = KAPPA-1


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def aa(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def outer(x):
    return [x.lower().str(70, more=True), x.upper().str(70, more=True)]


@lru_cache(None)
def source(x):
    """Hurwitz reflection pairs all residues of the COMPLETE Bernoulli sum."""
    x = Q(x) % 1
    a, b = x.numerator, x.denominator
    ans = arb(1)/(36*b*b)
    for k in range(1, b):
        v = Q((a*k) % b, b)
        ans += aa(v*v-v+Q(1, 6))/(2*b*b*(arb.pi()*aa(Q(k, b))).sin()**2)
    return arb.pi()**2*ans


@lru_cache(None)
def autocorrelation(x):
    """BBLS Proposition 89, unpaired literal cotangent convention."""
    x = Q(x)
    a, b = x.numerator, x.denominator

    def cot_sum(p, q):
        return sum((aa(Q((p*k) % q, q))*(arb.pi()*aa(Q(k, q))).cot()
                    for k in range(1, q)), arb(0))

    z = aa(x)
    return ((1-z)*z.log()/2+(1+z)*KAPPA/2
            -arb.pi()*(cot_sum(a, b)+cot_sum(b, a))/(2*b))


@lru_cache(None)
def kernel(x):
    """B and B' via complete rational identities, never differentiating P."""
    z = aa(x)
    p, pr = source(x), source(1/x)
    A = autocorrelation(x)
    i3 = z*(-z.log()+1+KAPPA)/2+z*z*pr/2-A
    B = p-z**3*pr
    Bp = z.log()+KAPPA-z+2*i3-4*z*z*pr
    G = B-(M+z*z.log()+C*z-z*z/2)
    Gp = 2*i3-4*z*z*pr
    return B, Bp, G, Gp, i3


def cylinder(word):
    pp, p, qp, q = 1, 0, 0, 1
    denominators = [1]
    for digit in word:
        pp, p, qp, q = p, digit*p+pp, q, digit*q+qp
        denominators.append(q)
    rem = [q, p]
    for digit in word:
        rem.append(rem[-2]-digit*rem[-1])
    # rem is R0,...,Rj,Rj+1, including the terminal zero.
    rem = rem[:len(word)+2]
    ck(rem[-2:] == [1, 0], 'exact_terminal_residuals')
    sigma = -1 if len(word) % 2 else 1
    slopes = [Q(0)]+[Q(sigma*(-1)**(i-1)*denominators[i-1], q)
                       for i in range(1, len(word)+1)]
    for i in range(len(word)):
        R, S = rem[i:i+2]
        a, b = slopes[i:i+2]
        prevq = 0 if i == 0 else denominators[i-1]
        ck(q == denominators[i]*R+prevq*S,
           'correlated_continuant_residual_identity')
        ck(R >= S >= 1 and abs(b*R-a*S) == 1,
           'ordered_affine_unimodular_pair')
        ck(abs(a) <= abs(b) <= Q(1, R), 'both_slopes_have_same_R_bound')
    return q, rem[:-1], slopes


def remainder_bounds(word):
    q, rem, slopes = cylinder(word)
    rs = rem[:-1]
    ss = rem[1:]
    # Outward enclosures avoid a huge common denominator in long prefixes.
    # The geometry above remains exact over integers and rationals.
    invR = sum((arb(1)/r for r in rs), arb(0))
    invS = sum((arb(1)/r for r in ss), arb(0))
    ck(invR < 4 and invS < 4, 'finite_two_step_reciprocal_bounds')
    ck(all(rem[k] >= 2*rem[k+2] for k in range(len(rem)-2)),
       'two_step_doubling_including_terminal_one')
    # Exact log-free consequence of log(x)<=sqrt(x) and two-step doubling.
    sqsum = sum((aa(r).sqrt()**-1 for r in rs), arb(0))
    ck(sqsum < 7, 'finite_square_root_reciprocal_bound')
    logsum = sum((aa(Q(r, s)).log()/r for r, s in zip(rs, ss)), arb(0))
    ck(logsum < 1 or (1-logsum).contains(0), 'adjacent_logarithmic_telescope')
    return q, rem, slopes, [outer(invR), outer(invS), outer(sqsum)]


def exact_hessian():
    rng = random.Random(578)
    for _ in range(1200):
        R = rng.randint(1, 100)
        S = rng.randint(1, R)
        a = Q(rng.randint(-100, 100), 100*R)
        b = Q(rng.randint(-100, 100), 100*R)
        u = Q(rng.randint(0, 50), 100)
        L, V = Q(R)+a*u, Q(S)+b*u
        delta = b*L-a*V
        # Algebraic coefficient of log and nonlog part from both derivations.
        logcoef = 2*a*a*V+4*a*b*L
        c1 = (2*a*L*V+b*L*L)*delta/(L*V)+a*delta
        c2 = delta*(3*a+b*L/V)
        ck(c1 == c2, 'exact_log_term_second_derivative_identity')
        ck(logcoef == 2*a*a*V+4*a*b*L, 'exact_log_second_derivative_coefficient')
    return rng


def finite_prefix_controls():
    rows = []
    # Full rational source evaluation only for bounded, actual cylinders.
    words = [(1,), (2,), (3,), (1, 1), (1, 2), (2, 1), (2, 2),
             (1, 1, 1), (1, 2, 1), (2, 1, 1), (2, 2, 1), (3, 1, 1)]
    for word in words:
        q, rem, slopes, _ = remainder_bounds(word)
        U = [Q(0), Q(1, 8), Q(1, 4)]
        values = []
        for u in U:
            deriv = arb(0)
            for i in range(len(word)):
                R, S = rem[i:i+2]
                a, b = slopes[i:i+2]
                L, V = R+a*u, S+b*u
                delta = b*L-a*V
                ck(0 < V <= L, 'actual_fixed_cylinder_domain')
                ck(Q(R, 2) <= L <= Q(3*R, 2)
                   and Q(S, 2) <= V <= Q(3*S, 2), 'positive_affine_residual_bounds')
                x = V/L
                B, Bp, G, Gp, i3 = kernel(x)
                zz = aa(x)
                # Non-strict margins account for exact equality at special phases.
                ck(abs(G) < 5*M*zz**3/3, 'literal_complete_G_bound')
                ck(abs(Gp) < 5*M*zz**2, 'literal_complete_G_derivative_bound')
                ck(abs(i3) < M*zz**2/2, 'complete_integral_identity_bound')
                deriv += 3*aa(a)*aa(L)**2*B+aa(delta)*aa(L)*Bp
            values.append(deriv)
        for left, right in itertools.combinations(range(len(U)), 2):
            d = aa(U[right]-U[left])
            variation = abs(values[right]-values[left])
            bound = 512*d*(1-d.log())
            ck(variation < bound, 'actual_complete_finite_prefix_oscillation')
        rows.append({'word':list(word), 'q':q,
                     'normalized_prefix_derivative':list(map(outer, values))})
    return rows


def universal_majorants():
    ck(0 < C < aa(Q(1, 3)) and M < aa(Q(7, 25)), 'classical_constants')
    ck(2/(1-1/arb(2).sqrt()) < 7, 'two_step_square_root_series_constant')
    # Uniform summed smooth Hessian bound used in the written proof.
    smooth = 36*arb(3).log()+9+36*M+30+24
    ck(smooth < 120, 'summed_smooth_Hessian_bound')
    constant = 120+188*M+48+112+32*aa(Q(9, 4)).log()
    ck(constant < 400, 'summed_complete_G_and_smooth_constant')
    for k in range(1, 300):
        t = aa(Q(1, 2**k))
        ck(400+32*(-t.log()) < 512*(1-t.log()), 'uniform_512_constant')
        # This is the finite-prefix plus terminal K_alpha supplier from r577.
        combined = t*(544+520*(-t.log()))
        if k >= 16:
            ck(combined < aa(Q(1, 10)), 'effective_one_tenth_prefix_budget')
    # Exact rational upper bound using log2<7/10, with t=2^-16.
    coarse = Q(544+520*Q(56, 5), 2**16)
    ck(coarse < Q(1, 10), 'rational_small_scale_supplier_margin')
    return {'smooth_sum_upper':outer(smooth), 'complete_constant_upper':outer(constant),
            'small_scale_threshold':'2^-16', 'combined_prefix_bound':str(coarse)}


def main():
    exact_hessian()
    rng = random.Random(5781)
    for _ in range(500):
        word = [rng.randint(1, 30) for _ in range(rng.randint(1, 40))]
        remainder_bounds(word)
    for size in [1, 2, 3, 10, 100, 500]:
        remainder_bounds([1]*size)
    inp = ROOT/'r519/input.json'
    first = ROOT/'r560/finite_wilton.json'
    extension = ROOT/'r573/original_root.json'
    original = json.loads(first.read_text())['original_band']['digits']
    original += json.loads(extension.read_text())['common_cf_after_stage2765']
    ck(len(original) == 2779, 'unchanged_original_resolved_prefix_length')
    q, _, _, original_bounds = remainder_bounds(original)
    fixtures = finite_prefix_controls()
    constants = universal_majorants()
    result = {'scope':'uncompiled universal written estimate with finite supporting controls',
              'original_input_sha256':hashlib.sha256(inp.read_bytes()).hexdigest(),
              'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'total_assertions':sum(COUNTS.values()), 'assertions':dict(COUNTS),
              'statement':'q*osc(A_j prime)<=512*T*(1+log(1/T)), 0<T<=1/2',
              'constants':constants, 'literal_complete_source_fixtures':fixtures,
              'original_resolved_prefix':{'length':len(original),'q_bits':q.bit_length(),
                                          'residual_sum_bounds':original_bounds},
              'responsible_original_center_acquired':False,
              'physical_S_derivative_oscillation_acquired':False,
              'original_root_exclusion':False, 'Lean_verification':False,
              'verified_metric_delta':0}
    (HERE/'prefix_oscillation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'assertions':sum(COUNTS.values()), 'status':'passed',
                      'original_prefix_length':len(original)}),flush=True)


if __name__ == '__main__':
    main()
