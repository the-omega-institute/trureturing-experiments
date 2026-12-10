#!/usr/bin/env python3
"""Exact arithmetic checks for the geometric parent-selection obstruction."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from math import gcd
from pathlib import Path
import json
import sys

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(0)


@dataclass(frozen=True)
class Q5:
    a: F = F(0)
    b: F = F(0)

    @staticmethod
    def coerce(value):
        return value if isinstance(value, Q5) else Q5(F(value))

    def __add__(self, other):
        other = self.coerce(other)
        return Q5(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Q5(-self.a, -self.b)

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) - self

    def __mul__(self, other):
        other = self.coerce(other)
        return Q5(self.a * other.a + 5 * self.b * other.b,
                  self.a * other.b + self.b * other.a)

    __rmul__ = __mul__

    def inverse(self):
        norm = self.a * self.a - 5 * self.b * self.b
        assert norm
        return Q5(self.a / norm, -self.b / norm)

    def __truediv__(self, other):
        return self * self.coerce(other).inverse()

    def __rtruediv__(self, other):
        return self.coerce(other) / self

    def sign(self):
        if not self.b:
            return (self.a > 0) - (self.a < 0)
        if not self.a:
            return (self.b > 0) - (self.b < 0)
        if (self.a > 0) == (self.b > 0):
            return 1 if self.a > 0 else -1
        comparison = self.a * self.a - 5 * self.b * self.b
        assert comparison
        return ((comparison > 0) - (comparison < 0)) * (1 if self.a > 0 else -1)

    def __lt__(self, other):
        return (self - other).sign() < 0

    def __le__(self, other):
        return (self - other).sign() <= 0

    def __gt__(self, other):
        return (self - other).sign() > 0

    def __ge__(self, other):
        return (self - other).sign() >= 0

    def __abs__(self):
        return self if self.sign() >= 0 else -self


checks = {}


def check(name, condition):
    assert condition, name
    checks[name] = True


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def original_side(y, z, r):
    c = F(5, 17)
    if r > z and (r-y)/(r-z) >= 2 and r.denominator**2*(r-y) <= c:
        return "right"
    if r < y and (z-r)/(y-r) >= 2 and r.denominator**2*(z-r) <= c:
        return "left"
    return None


def finite_candidates(y, z):
    delta, c = z-y, F(5, 17)
    answer = set()
    Q = 1
    while Q*Q*delta < c:
        right_lo = floor(Q*z) + 1
        right_hi = min(floor(Q*(z+delta)), floor(Q*y+c/Q))
        for P in range(right_lo, right_hi+1):
            if gcd(P, Q) == 1:
                answer.add((P, Q, "right"))
        left_lo = max(ceil(Q*(y-delta)), ceil(Q*z-c/Q))
        left_hi = ceil(Q*y)-1
        for P in range(left_lo, left_hi+1):
            if gcd(P, Q) == 1:
                answer.add((P, Q, "left"))
        Q += 1
    return answer, Q-1


def check_finite_classification():
    pairs = [(F(-5, 17), F(-5, 34)), (F(5, 34), F(5, 17)),
             (F(0), F(5, 17)), (F(-1, 10), F(1, 10))]
    pairs += [(F(n, 7), F(n, 7)+F(k, 1000))
              for n in range(-3, 4) for k in (1, 2, 5, 17)]
    for i, (y, z) in enumerate(pairs):
        classified, B = finite_candidates(y, z)
        brute = set()
        for Q in range(1, B+3):
            for P in range(floor(Q*(2*y-z))-1, ceil(Q*(2*z-y))+2):
                if gcd(P, Q) == 1:
                    side = original_side(y, z, F(P, Q))
                    if side:
                        brute.add((P, Q, side))
        check(f"finite_classification_{i}", classified == brute)
    check("right_both_nonstrict_boundaries", (0, 1, "right") in finite_candidates(F(-5,17), F(-5,34))[0])
    check("left_both_nonstrict_boundaries", (0, 1, "left") in finite_candidates(F(5,34), F(5,17))[0])
    check("strict_denominator_bound", finite_candidates(F(0), F(5,17))[1] == 0)
    return len(pairs)


def main():
    review_dir = Path(__file__).resolve().parent
    source = review_dir.parents[1] / "r611" / "native_child.json"
    source_bytes = source.read_bytes()
    data = json.loads(source_bytes)
    by_stage = {entry["stage"]: entry for entry in data["centers"]}
    P, q = map(int, by_stage[2828]["r"])
    P0, q0 = map(int, by_stage[2827]["r"])
    P00, q00 = map(int, by_stage[2826]["r"])
    K, p = divmod(P, q)
    p0 = P0-K*q0
    check("source_input_identity", data["input_sha256"] == "a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7")
    check("chart_stage_sum", (P, q) == (P0+P00, q0+q00))
    check("physical_unimodularity", P*q0-P0*q == -1)
    check("shifted_unimodularity", p*q0-p0*q == -1)
    check("positive_denominator_order", q >= q0 >= 1)
    check("integer_shift_remainders", 0 <= p < q and 0 <= p0 < q0)

    root5 = Q5(F(0), F(1))
    w = (7-root5)/22
    check("tail_quadratic", 11*w*w-7*w+1 == Q5())
    check("golden_tail_identity", w == 1/(4+(root5-1)/2))
    check("tail_lower", F(3,14) < w)
    check("tail_upper", w < F(13,60))
    check("actual_tail_subinterval", F(1427642,10000000) < F(1,5) < F(1,4) < F(2750005,10000000))

    A = 11*q*q+7*q*q0+q0*q0
    B = -22*P*q-7*(P*q0+P0*q)-2*q0*P0
    C = 11*P*P+7*P*P0+P0*P0
    check("quadratic_discriminant", B*B-4*A*C == 5)
    check("quadratic_primitive", gcd(gcd(A, B), C) == 1)
    check("quadratic_leading_bound", A >= 11*q*q)

    def chart(t):
        return (P+P0*t)/(q+q0*t)

    alpha = chart(w)
    conjugate = Q5(alpha.a, -alpha.b)
    check("physical_root_formula", alpha == (-B-root5)/(2*A))
    check("quadratic_vanishes", A*alpha*alpha+B*alpha+C == Q5())
    check("conjugate_separation", A*abs(alpha-conjugate) == root5)
    left_edge, right_edge = chart(F(1,5)), chart(F(1,4))
    check("physical_collar_left_constant", alpha-left_edge > F(8,875*q*q))
    check("physical_collar_right_constant", right_edge-alpha > F(8,375*q*q))
    check("left_constant_comparison", F(8,875) > F(1,110))
    check("right_constant_comparison", F(8,375) > F(1,55))
    check("uniform_norm_contradiction", F(5,17)*(root5+F(1,5)) < 1)
    check("rectangle_norm_contradiction", F(95,306)*(root5+F(9,40)) < 1)
    check("conditional_two_root_sign_budget", F(1,34)+F(1,8)+F(4375,46818) < F(1,2))
    left_coefficients = [2200*w-463, 1377*w-F(1423,5), F(977,5)*w-40]
    right_coefficients = [507-2200*w, F(1357,4)-1443*w, 50-F(843,4)*w]
    for i, coefficient in enumerate(left_coefficients):
        check(f"rectangle_left_collar_coefficient_{i}", coefficient > 0)
    for i, coefficient in enumerate(right_coefficients):
        check(f"rectangle_right_collar_coefficient_{i}", coefficient > 0)

    tested_stages = [0, 1, 2, 17, 128, 1024]
    for j in tested_stages:
        delta = F(1, 10*A*2**j)
        y, z = alpha, alpha+delta
        N = 5*A*2**j
        check(f"delta_q_bound_{j}", delta <= F(1,110*q*q))
        check(f"literal_N_{j}", 1/(2*delta) == N)
        check(f"whole_collar_{j}", left_edge < y-delta and z+delta < right_edge)
        check(f"norm_radius_{j}", 2*A*delta <= F(1,5))
        ylo, yhi = alpha-delta/20, alpha+delta/20
        zlo, zhi = alpha+19*delta/20, alpha+21*delta/20
        check(f"rectangle_gap_{j}", zlo-yhi == Q5(F(9,10)*delta) and zhi-ylo == Q5(F(11,10)*delta))
        check(f"rectangle_full_collar_{j}", left_edge < 2*ylo-zhi and 2*zhi-ylo < right_edge)
        check(f"rectangle_radius_{j}", F(9,4)*A*delta <= F(9,40))

    norm_samples = 0
    for b in range(5, 81):
        for a in range(1, b):
            if gcd(a,b) != 1 or not F(1,5) < F(a,b) < F(1,4):
                continue
            denominator = q*b+q0*a
            numerator = P*b+P0*a
            r = F(numerator, denominator)
            check(f"physical_reduction_{a}_{b}", r.denominator == denominator)
            inverse_a = q*(r.numerator-K*r.denominator)-p*r.denominator
            inverse_b = p0*r.denominator-q0*(r.numerator-K*r.denominator)
            check(f"inverse_chart_{a}_{b}", (inverse_a,inverse_b) == (a,b))
            integer_norm = A*r.numerator*r.numerator+B*r.numerator*r.denominator+C*r.denominator*r.denominator
            check(f"nonzero_integral_norm_{a}_{b}", abs(integer_norm) >= 1)
            product = A*r.denominator*r.denominator*(Q5.coerce(r)-alpha)*(Q5.coerce(r)-conjugate)
            check(f"norm_identity_{a}_{b}", product == Q5(F(integer_norm)))
            norm_samples += 1
            if norm_samples == 24:
                break
        if norm_samples == 24:
            break

    finite_pairs = check_finite_classification()
    result = {
        "scope": "independent exact-arithmetic review of geometric parent selection",
        "observation_pin": "566bfd19a52a271a6a123bdd48ae3599a54b1e2f",
        "source": str(source),
        "source_sha256": sha256(source_bytes).hexdigest(),
        "program_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "input_sha256": data["input_sha256"],
        "chart": {"stage": 2828, "previous_stage": 2827, "determinant": -1,
                  "q_bits": q.bit_length(), "q0_bits": q0.bit_length(),
                  "integer_shift_digits": len(str(K)), "A_bits": A.bit_length(),
                  "A_sha256": sha256(str(A).encode()).hexdigest()},
        "classification": {
            "denominators": "Q >= 1 and Q^2 Delta < 5/17",
            "right": "floor(Q z)+1 <= P <= min(floor(Q(z+Delta)),floor(Q y+5/(17Q))); gcd(P,Q)=1",
            "left": "max(ceil(Q(y-Delta)),ceil(Q z-5/(17Q))) <= P <= ceil(Q y)-1; gcd(P,Q)=1",
            "all_real_endpoints": True,
            "common_convergent_necessity": "Legendre applies to both endpoints; a converse still requires the original collars and height filters",
        },
        "construction": {
            "w": "(7-sqrt(5))/22 = [0;4,1,1,...]",
            "alpha": "X(w)", "A": "11q^2+7qq0+q0^2",
            "delta_j": "1/(10 A 2^j)", "y_j": "alpha", "z_j": "alpha+delta_j",
            "literal_N_j": "5 A 2^j", "j": "all integers >= 0",
            "candidate_norm_argument": "Every eligible r=P/Q has |r-alpha|<=2delta_j and Q^2|r-alpha|<=5/17. Its nonzero integral quadratic norm has absolute value at most (5/17)(sqrt(5)+1/5)<1, contradiction.",
            "all_physical_denominators_included": True,
            "open_rectangle": {
                "y": "alpha-delta_j/20 < y < alpha+delta_j/20",
                "z": "alpha+19delta_j/20 < z < alpha+21delta_j/20",
                "gap_bounds": "9delta_j/10 < z-y < 11delta_j/10",
                "height_bound": "Q^2|r-alpha| < 95/306 for every eligible r",
                "radius_bound": "|r-alpha| < 9delta_j/4",
                "norm_contradiction": "(95/306)(sqrt(5)+9/40)<1",
                "all_endpoint_pairs_have_no_parent": True,
                "whole_candidate_collars_inside_chart": True,
                "literal_N_constant_on_rectangle": False,
            },
            "root_equations_solved": False,
            "same_T0_root_selection_refuted": False,
        },
        "verification": {"arithmetic": "integer and Fraction arithmetic in Q(sqrt(5)); signs decided by integer-square comparisons",
                         "finite_classification_pairs": finite_pairs,
                         "physical_norm_samples": norm_samples,
                         "tested_j": tested_stages,
                         "assertion_count": len(checks),
                         "all_assertions_passed": all(checks.values()),
                         "Lean_verification_claimed": False},
        "conditional_sign_audit": {
            "conditions": "F=G-Phi; complete cited BBLS expansions in the chosen normalization; |G'-L|<=eps; |R(d)|<=(7pi^2/81)Q^3d^3; whole segment valid; Q>=5; Qeps<=1/16",
            "tau_plus": "Q^-2 exp(1-kappa-pi V(P,Q)+QL)",
            "tau_minus": "Q^-2 exp(1-kappa+pi V(P,Q)-QL)",
            "left_dual_phase": "Phi(bar(P)/Q-1/(Q^2 t)), obtained from reflection and periodicity",
            "eligible_right_parent_uses": "left cusp, tau_minus, a=xi-z, b=xi-y",
            "eligible_left_parent_uses": "right cusp, tau_plus, a=y-xi, b=z-xi",
            "elimination": "m(1/a-1/b)=-log(b/a)/Q+(b-a)/2-u(a)/a+u(b)/b+R(a)/a-R(b)/b",
            "budget": "Q times RHS <= -log(2)+1/34+1/8+(5/4)(7pi^2/81)(25/289)<0",
            "consequence": "m<0, conditional on every listed analytic supplier",
            "infinite_BBLS_identity_proved_by_this_checker": False,
            "positive_m_at_all_parents_claimed": False,
        },
        "assertions": checks,
    }
    destination = review_dir / "independent_result.json"
    destination.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({"result": str(destination), "assertions": len(checks),
                      "norm_samples": norm_samples, "finite_pairs": finite_pairs,
                      "all_assertions_passed": True}))


if __name__ == "__main__":
    main()
