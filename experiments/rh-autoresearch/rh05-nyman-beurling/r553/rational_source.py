"""Complete rational Bernoulli source and physical transport allocations.

Exact cyclotomic arithmetic and directed real checks support written universal
arguments. They do not establish Lean acceptance or actual-root containment.
Requires Python >=3.12 and python-flint.
"""
from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx, fmpz_poly

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def ck(ok, label):
    assert ok, label
    COUNTS[label] += 1


def b2(t):
    return t*t-t+F(1, 6)


def ball(t):
    t = F(t)
    return arb(t.numerator)/t.denominator


def alpha(p, q):
    return (arb(1)/(36*q*q) + sum((ball(b2(F((p*r) % q, q))) /
        (arb.pi()*r/q).sin()**2 for r in range(1, q)), arb(0))/(2*q*q))


def hurwitz(p, q):
    return sum((ball(b2(F((p*r) % q, q)))*arb(2).zeta(arb(r)/q)
        for r in range(1, q+1)), arb(0))/(q*q*arb.pi()**2)


def beta_polynomial(p, q):
    """36 q^6 alpha(p/q), integral in Z[x]/cyclotomic(q)."""
    mod = fmpz_poly.cyclotomic(q)
    beta = fmpz_poly([q**4])
    for r in range(1, q):
        coeff = [0]*q
        for k in range(1, q):
            coeff[(r*k) % q] += k
        s = fmpz_poly(coeff) % mod
        z = fmpz_poly([0]*r+[1]) % mod
        j = (p*r) % q
        dj = 6*j*j-6*j*q+q*q
        beta = (beta-12*dj*z*s*s) % mod
    return beta


def main():
    # A second exact representation, including the irrational q=5 source.
    b5 = beta_polynomial(1, 5)
    mod5 = fmpz_poly.cyclotomic(5)
    ck(((b5+2375)**2-5*720**2) % mod5 == 0,
       'exact_q5_irrational_minimal_polynomial')
    ck(b5 != fmpz_poly([int(b5[0])]), 'q5_nonconstant_exact_source')
    ck(alpha(1, 5).overlaps(-arb(19)/4500+arb(4)*arb(5).sqrt()/3125),
       'exact_q5_algebraic_multiple_not_rational_multiple')
    # Compare complete, independently grouped infinite sums, not finite heads.
    for q in [1, 2, 3, 4, 5, 6, 8, 12, 15, 21, 28, 36, 42, 60]:
        for p in range(1, q+1):
            if gcd(p, q) != 1:
                continue
            ck(alpha(p, q).overlaps(hurwitz(p, q)),
               'complete_hurwitz_endpoint_and_midpoint_normalization')
    # Unit actions on residues which need not themselves be units.
    for q in range(81, 161):
        m = (q-1)//2
        bs = [b2(F(j, q)) for j in range(1, m+1)]
        ws = [1/(arb.pi()*j/q).sin()**2 for j in range(1, m+1)]
        ck(all(bs[i] > bs[i+1] for i in range(m-1)), 'strict_B2_fold_order')
        ck(all(ws[i] > ws[i+1] for i in range(m-1)), 'strict_cosecant_fold_order')
        for p in range(1, q):
            if gcd(p, q) != 1:
                continue
            perm = [min((p*j) % q, q-(p*j) % q) for j in range(1, m+1)]
            ck(sorted(perm) == list(range(1, m+1)), 'all_residue_pair_permutation')
            if q % 2 == 0:
                ck((p*(q//2)) % q == q//2, 'fixed_even_midpoint')
            if p in (1, q-1):
                continue
            ck(perm[0] != 1, 'distinguished_conjugate_moved')
            deficit = F(0)
            prefixes = []
            for j in range(m):
                deficit += bs[j]-bs[perm[j]-1]
                prefixes.append(deficit)
            ck(prefixes[0] >= bs[0]-bs[1] and
               all(d >= 0 for d in prefixes) and prefixes[-1] == 0,
               'exact_prefix_sum_rearrangement_gap')
            defect = sum((ball(bs[j]-bs[perm[j]-1])*ws[j]
                for j in range(m)), arb(0))
            gap = arb.pi()**2/q**2*defect
            ck(gap >= arb(q-3)/(2*q*q), 'paid_original_Phi_gap')
            ck(gap > arb(1)/(5*q), 'one_over_five_q_gap')
    # Integral Galois-orbit checks at composite conductors.
    for q in [8, 9, 10, 12, 15, 16, 18, 20, 24, 30, 36, 40]:
        units = [p for p in range(1, q) if gcd(p, q) == 1]
        polys = {p: beta_polynomial(p, q) for p in units}
        ck(len({tuple(v.coeffs()) for v in polys.values()}) == len(units)//2,
           'complete_exact_real_orbit_size')
        for p in units:
            ck(polys[p] == polys[q-p], 'exact_even_source')
            ck((polys[p] == polys[1]) == (p in (1, q-1)),
               'exact_stabilizer_plus_minus_one')
    # Reconstruct the SAME physical fixtures and BOTH denominator systems.
    src = ROOT/'r541/signed_secondary_cusp.json'
    raw = json.loads(src.read_text())
    p, q = int(raw['physical_cusp_numerator']), int(raw['physical_cusp_denominator'])
    ck(gcd(p, q) == 1, 'unchanged_reduced_physical_cusp')
    fixtures = []
    for j in (4, 6):
        rawnum = p*q+j
        divisor = gcd(rawnum, q*q)
        y = F(rawnum, q*q)
        v = (1000*y+1)/(2001*y+2)
        ck(j*j % divisor == 0, 'physical_gcd_divides_j_squared')
        ck(v.numerator == 1000*y.numerator+y.denominator,
           'unimodular_height_numerator')
        ck(v.denominator == 2001*y.numerator+2*y.denominator,
           'unimodular_height_denominator')
        # n/phi(n)<=omega(n)+1<=bitlength(n), without factoring n.
        n = y.denominator
        lower_degree = (n+2*n.bit_length()-1)//(2*n.bit_length())
        ck(lower_degree >= isqrt(n//8), 'stronger_factorization_free_degree_bound')
        fixtures.append(dict(j=j, physical_denominator_digits=len(str(y.denominator)),
            raw_gcd=divisor, height_denominator_digits=len(str(v.denominator)),
            guaranteed_source_degree_lower_decimal_exponent=len(str(lower_degree))-1,
            log10_physical_denominator=arb(y.denominator).log()/arb(10).log()))
    # Explicit actual-root approximation allocation: eps_i<=theta*Delta.
    # The complete proof is logarithmic and never constructs exp(-10^4055).
    for yval in [F(1), F(2), F(100), F(10**20)]:
        for aval in [max(F(10), yval+16), (yval+16)*10, (yval+16)**2]:
            theta = yval/(128*aval)
            ck(theta < F(1, 128), 'relative_endpoint_perturbation_small')
            ck(ball(1/theta).log() <= ball(aval), 'complete_log_transport_debit')
            bracket = ball(yval+F(31, 2)+aval)+ball(1/theta).log()
            cost = 6*ball(theta)*bracket
            ck(cost <= 9*ball(yval)/64, 'paid_two_endpoint_and_gap_perturbation')
            ck(cost < ball(yval)/4, 'strict_original_endpoint_budget')
    # The universal norm certificate is too small for this specified grid radius.
    dyadics = []
    for k in range(3, 81):
        t = 2**k
        d = t//4
        log_inv = arb(36).log()+6*arb(t).log()+(d-1)*(arb(F(3,2).numerator).log()-arb(2).log()+6*arb(t).log())
        radius = (arb(2*t).log()+arb(3)/2)/(2*t)
        ck(log_inv+radius.log()-2*arb.pi().log() > 0,
           'norm_lower_certificate_below_single_source_grid_radius')
        if k in (3, 10, 40, 80):
            dyadics.append(dict(k=k, degree=str(d), log_inverse_bound=log_inv,
                source_grid_radius=radius))
    A0 = arb(166)*arb(10)**4053
    Yupper = arb('4.57975147e2631')
    theta_upper = Yupper/(128*A0)
    ck(theta_upper < arb('2.156e-1426'), 'original_gap_relative_tolerance')
    result = dict(assertions=sum(COUNTS.values()), counts=dict(COUNTS),
        fixed_input_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
        source_q5='-19/4500 + 4*sqrt(5)/3125',
        q5_scaled_integer='-2375 + 720*sqrt(5)', fixtures=fixtures,
        dyadic_norm_budget=dyadics, original_theta_upper=theta_upper,
        limits='Written mathematics and finite support only; no Lean, actual endpoint acquisition, root uniqueness, or full-graph algebraic separation.')
    (HERE/'rational_source.json').write_text(json.dumps(result, indent=2, default=lambda x:x.str(60))+'\n')
    print(json.dumps(dict(assertions=result['assertions'], counts=result['counts'],
        fixtures=fixtures, original_theta_upper=theta_upper), default=lambda x:x.str(40)))


if __name__ == '__main__':
    main()
