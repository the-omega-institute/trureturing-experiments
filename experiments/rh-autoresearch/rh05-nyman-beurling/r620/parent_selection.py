"""Exact finite controls for rational-parent selection and quadratic obstructions.

No original roots, infinite-source realization, or Lean acceptance are asserted.
Python >= 3.12; standard library only. All quadratic comparisons are exact.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path
import hashlib
import json
import sys

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = F(5, 17)
COUNTS = Counter()


def ck(test, label):
    assert test, label
    COUNTS[label] += 1


@dataclass(frozen=True)
class Quad:
    """The real embedding of Q(sqrt(5)) with positive sqrt(5)."""
    a: F
    b: F = F(0)

    def __post_init__(self):
        object.__setattr__(self, 'a', F(self.a))
        object.__setattr__(self, 'b', F(self.b))

    def __add__(self, other):
        other = asquad(other)
        return Quad(self.a+other.a, self.b+other.b)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b)

    def __sub__(self, other):
        return self+-asquad(other)

    def __rsub__(self, other):
        return asquad(other)+-self

    def __mul__(self, other):
        other = asquad(other)
        return Quad(self.a*other.a+5*self.b*other.b,
                    self.a*other.b+self.b*other.a)

    __rmul__ = __mul__

    def inv(self):
        norm = self.a*self.a-5*self.b*self.b
        assert norm
        return Quad(self.a/norm, -self.b/norm)

    def __truediv__(self, other):
        return self*asquad(other).inv()

    def sign(self):
        if not self.b:
            return (self.a > 0)-(self.a < 0)
        if not self.a:
            return (self.b > 0)-(self.b < 0)
        if self.a*self.b > 0:
            return (self.a > 0)-(self.a < 0)
        norm = self.a*self.a-5*self.b*self.b
        assert norm
        return ((self.a > 0)-(self.a < 0))*((norm > 0)-(norm < 0))

    def __lt__(self, other):
        return (self-asquad(other)).sign() < 0

    def __le__(self, other):
        return (self-asquad(other)).sign() <= 0

    def __gt__(self, other):
        return (self-asquad(other)).sign() > 0

    def __ge__(self, other):
        return (self-asquad(other)).sign() >= 0

    def __abs__(self):
        return self if self.sign() >= 0 else -self

    def floor(self):
        ends = [self.a+2*self.b, self.a+3*self.b]
        lo, hi = min(ends).__floor__(), max(ends).__floor__()+1
        while hi-lo > 1:
            mid = (lo+hi)//2
            if self < mid:
                hi = mid
            else:
                lo = mid
        return lo


def asquad(value):
    return value if isinstance(value, Quad) else Quad(F(value))


def convergents_up_to(x, bound):
    x = asquad(x)
    pm2, pm1, qm2, qm1 = 0, 1, 1, 0
    result = set()
    while True:
        digit = x.floor()
        p, q = digit*pm1+pm2, digit*qm1+qm2
        if q > bound:
            return result
        result.add(F(p, q))
        rem = x-digit
        if rem.sign() == 0:
            return result
        pm2, pm1, qm2, qm1 = pm1, p, qm1, q
        x = rem.inv()


def orientations(y, z, r):
    y, z, r = map(asquad, (y, z, r))
    Q = r.a.denominator  # r is rational in every call
    assert not r.b and y < z
    return (z < r and 2*(r-z) <= r-y and Q*Q*(r-y) <= C,
            r < y and 2*(y-r) <= z-r and Q*Q*(z-r) <= C)


def collars(y, z, r):
    y, z, r = map(asquad, (y, z, r))
    Q, gap = r.a.denominator, z-y
    return (z < r and r <= z+gap and r <= y+C/(Q*Q),
            r < y and y-gap <= r and z-C/(Q*Q) <= r)


def finite_case(y, gap):
    y, z = asquad(y), asquad(y)+gap
    ratio = C/gap
    Qmax = isqrt((ratio.numerator-1)//ratio.denominator)
    common = convergents_up_to(y, Qmax) & convergents_up_to(z, Qmax)
    found = set()
    for Q in range(1, 2*Qmax+6):
        for P in range((Q*(y-gap)).floor()-1, (Q*(z+gap)).floor()+2):
            if gcd(P, Q) != 1:
                continue
            r = F(P, Q)
            direct, classified = orientations(y, z, r), collars(y, z, r)
            ck(direct == classified, 'both_orientation_collar_equivalence')
            if any(direct):
                ck(Q <= Qmax and Q*Q*gap < C, 'strict_finite_denominator_bound')
                ck(r in common, 'eligible_is_convergent_of_both_endpoints')
                found.add(r)
    filtered = {r for r in common if any(collars(y, z, r))}
    ck(found == filtered, 'complete_finite_convergent_filter')
    return {'gap': str(gap), 'Qmax': Qmax, 'candidates': sorted(map(str, found))}


def chart(A0, B0, q, q0):
    ck(B0*q-A0*q0 == 1 and q >= q0 >= 1, 'integer_unimodular_physical_chart')
    AA = 11*q*q+7*q*q0+q0*q0
    BB = -22*q*A0-7*(q*B0+q0*A0)-2*B0*q0
    CC = 11*A0*A0+7*A0*B0+B0*B0
    ck(BB*BB-4*AA*CC == 5, 'physical_polynomial_discriminant_five')
    ck(gcd(gcd(AA, BB), CC) == 1, 'primitive_integral_physical_polynomial')
    w = Quad(F(7, 22), F(-1, 22))
    alpha = Quad(F(-BB, 2*AA), F(-1, 2*AA))
    X = lambda v: (A0+B0*asquad(v))/(q+q0*asquad(v))
    ck(alpha == X(w), 'exact_quadratic_mobius_transport')
    ck(AA*alpha*alpha+BB*alpha+CC == Quad(0), 'literal_polynomial_root')
    ck(2*AA*alpha+BB == Quad(0, -1), 'signed_discriminant_derivative')
    ck(Quad(F(3, 14)) < w < F(13, 60), 'exact_all_one_tail_bounds')
    ck(11*q*q <= AA, 'physical_leading_coefficient_lower_bound')
    ck(Quad(0, 1)+F(1, 5) < F(17, 5), 'strict_all_denominator_norm_contradiction')
    ck(F(95, 306)*(Quad(0, 1)+F(9, 40)) < 1,
       'strict_robust_rectangle_norm_contradiction')
    ck(F(1, 34)+F(1, 8)+F(4375, 46818) < F(1, 2),
       'short_complete_remainder_two_sided_sign_budget')
    delta0 = F(1, 10*AA)
    ck(alpha-X(F(1, 5)) > F(8, 875*q*q) > delta0,
       'entire_left_collar_inside_fixed_tail_box')
    ck(X(F(1, 4))-alpha > F(8, 375*q*q) > 2*delta0,
       'entire_right_collar_inside_fixed_tail_box')
    # These exact identities are the all-Q norm proof, not a finite enumeration.
    for P, Q in [(a, b) for b in [1, 2, 5, 13, 31] for a in range(-3, 5)]:
        norm = AA*P*P+BB*P*Q+CC*Q*Q
        r = F(P, Q)
        diff = Quad(r)-alpha
        ck(norm != 0 and abs(norm) >= 1, 'nonzero_integer_norm')
        ck(Q*Q*diff*(AA*diff+2*AA*alpha+BB) == Quad(norm),
           'exact_physical_quadratic_norm_identity')
        ck(Q*Q*abs(diff)*(Quad(0, 1)+AA*abs(diff)) >= 1,
           'physical_norm_lower_bound_no_denominator_exceptions')
    for j in [0, 1, 2, 8, 64]:
        gap = delta0/F(2**j)
        N = 5*AA*2**j
        ck(N*gap == F(1, 2), 'literal_original_cutoff_exact')
        ck(2*AA*gap <= F(1, 5), 'every_scale_norm_margin')
    return alpha, AA, BB, CC


def physical_controls():
    band_path = ROOT/'r611/native_child.json'
    band = json.loads(band_path.read_text())
    center = band['centers'][-1]
    q, q0 = int(center['q']), int(center['qprev'])
    r = F(*map(int, center['r']))
    a0 = r*q
    ck(a0.denominator == 1, 'actual_center_has_original_denominator')
    A0 = a0.numerator
    b0 = F(A0*q0+1, q)
    ck(b0.denominator == 1, 'actual_chart_integer_shift_absorbed')
    B0 = b0.numerator
    alpha, AA, BB, CC = chart(A0, B0, q, q0)
    X = lambda w: F(A0+B0*w, q+q0*w)
    lo, hi = [F(*map(int, pair)) for pair in band['original_root_band']]
    ck(lo < X(F(1, 5)) < X(F(1, 4)) < hi,
       'full_counterfamily_and_both_collars_in_unchanged_band')
    inp = ROOT/'r519/input.json'
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    ck(sha(inp) == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'unchanged_fixed_T0_input')
    source = ROOT/'r619/refined_source.json'
    errors = json.loads(source.read_text())['error_components']
    ck(len(errors) == 14, 'all_fourteen_inherited_allowances_retained')
    return {'stage': center['stage'], 'q_digits': len(str(q)),
            'leading_coefficient_digits': len(str(AA)),
            'band_sha256': sha(band_path), 'source_sha256': sha(source),
            'input_sha256': sha(inp), 'allowance_keys': list(errors),
            'all_denominators_excluded_by_norm_proof': True,
            'synthetic_endpoints_are_original_roots': 'not established',
            'actual_original_pair_excluded': False}


if __name__ == '__main__':
    rational = [finite_case(F(i, 11), gap) for i in [-13, 0, 2, 7, 18]
                for gap in [F(1, 2), F(1, 7), F(1, 31), F(1, 101)]]
    quadratic = []
    rectangles = []
    for q, q0, A0, B0 in [(1, 1, 0, 1), (2, 1, 1, 1),
                          (5, 3, 3, 2), (13, 8, 8, 5)]:
        alpha, AA, _, _ = chart(A0, B0, q, q0)
        for j in [0, 1, 3, 5]:
            record = finite_case(alpha, F(1, 10*AA*2**j))
            ck(not record['candidates'], 'finite_quadratic_counterfamily_confirmation')
            quadratic.append(record)
        for j in [0, 2]:
            delta = F(1, 10*AA*2**j)
            for left in [F(-1, 20), F(0), F(1, 20)]:
                for right in [F(19, 20), F(1), F(21, 20)]:
                    gap = (right-left)*delta
                    ck(F(9, 10)*delta <= gap <= F(11, 10)*delta,
                       'robust_rectangle_exact_gap_range')
                    record = finite_case(alpha+left*delta, gap)
                    ck(not record['candidates'], 'robust_rectangle_no_eligible_parent')
                    rectangles.append(record)
    output = {'scope': 'exact finite arithmetic and algebraic identities; no Lean acceptance',
              'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'rational_cases': rational, 'quadratic_cases': quadratic,
              'rectangle_cases': rectangles,
              'physical': physical_controls(), 'assertions': dict(COUNTS),
              'total_assertions': sum(COUNTS.values()), 'verified_metric_delta': 0}
    (HERE/'parent_selection.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({'rational_cases': len(rational), 'quadratic_cases': len(quadratic),
                      'rectangle_cases': len(rectangles),
                      'assertions': output['total_assertions'], 'verified_metric_delta': 0}))
