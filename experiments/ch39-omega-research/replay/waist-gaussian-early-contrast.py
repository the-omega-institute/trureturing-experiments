"""Verify the finite prime-power factors and Gaussian contrast bounds."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpz


FACTORS = (
    ({17: 2, 487: 1, 1493873371: 1}, {307: 1, 701020794319: 1}),
    ({307: 1, 701020794319: 1}, {7: 2, 17: 2, 1531: 1, 3079: 1, 3217: 1}),
    ({7: 1, 17: 2, 223: 1, 2131: 1, 3371: 1}, {41: 1, 97: 1, 1049: 1, 778313: 1}),
    ({67: 1, 142931348201: 1}, {3: 1, 7: 1, 17: 2, 223: 1, 2131: 1, 3371: 1}),
    ({17: 2, 43: 1, 726305803: 1}, {1079417: 1, 8477633: 1}),
    ({1079417: 1, 8477633: 1}, {17: 2, 43: 1, 735999883: 1}),
    ({17: 2, 113: 1, 11928793: 1}, {3: 1, 41: 2, 47: 1, 1644221: 1}),
    ({23: 1, 71: 1, 236827337: 1}, {17: 2, 113: 1, 11928793: 1}),
)


def verify_departure_signs(origin, rays, c, s):
    ratios = set()
    for left, right in product((-1, 1), repeat=2):
        f0, f1 = c*origin+s*left*rays[0], c*origin+s*right*rays[1]
        assert Q(1, 2) < f0 < 1 and Q(1, 2) < f1 < 1
        ratios.add(f1/f0)
    assert len(ratios) == 4
    assert all(abs(a-b) > Q(1, 1250) for a, b in combinations(ratios, 2))
    ordinate = acb.zeta_zero(1).imag
    assert 14 < ordinate < 15
    phases = [acb(0, ordinate*(arb(q.numerator)/q.denominator).log()).exp() for q in ratios]
    assert all(abs(a-b) > arb(1)/100 for a, b in combinations(phases, 2))


def certify():
    ctx.prec = 128
    here = Path(__file__).parent
    exact = run_path(str(here/"waist-right-loop-correction.py"))
    cases = run_path(str(here/"waist-four-three-real.py"))["CASES"]
    add, scale, dot, cross, circle = (
        exact[name] for name in ("add", "scale", "dot", "cross", "cosine_sine")
    )
    ca, sa = circle(Q(1, 18))
    cb, sb = circle(Q(1, 21))
    cg, sg = circle(Q(11, 24))
    start, penultimate, end = (ca, 0, sa), (cb, sb, 0), (cb*cg, sb*cg, sg)
    overlap = dot(start, end)
    first_departure = (sa, 0, -ca)
    first_arrival = scale(1/sg, add(scale(cg, end), scale(-1, penultimate)))
    original_length_cosine = (ca*cb-sa*sb)*cg-(sa*cb+ca*sb)*sg
    sample_cosine, sample_sine = circle(Q(1, 128))
    prime_powers, supports, phase_bounds = [], [], []
    for case, factors in zip(cases, FACTORS, strict=True):
        first, mounting, original_three_arm, centers = case
        last = Q(1, 3) if first == Q(3, 14) else Q(3, 14)
        cp, sp = circle(first)
        cq, sq = circle(last)
        joint = scale(
            1/(1-overlap**2),
            add(add(scale(cp-overlap*cq, start), scale(cq-overlap*cp, end)),
                scale(-mounting*(overlap-original_length_cosine), cross(start, end))),
        )
        other_departure = scale(1/sp, add(joint, scale(-cp, start)))
        other_arrival = scale(1/sq, add(scale(cq, end), scale(-1, joint)))
        reflected_endpoint = add(
            scale(overlap, end),
            scale(-mounting, add(scale(dot(first_arrival, start), cross(end, other_arrival)),
                                 scale(dot(cross(end, first_arrival), start), other_arrival))),
        )
        directions = (first_departure, other_departure)
        verify_departure_signs(
            dot(reflected_endpoint, start),
            tuple(dot(reflected_endpoint, cross(start, u)) for u in directions),
            sample_cosine, sample_sine,
        )
        if not original_three_arm:
            directions = directions[::-1]
        samples = []
        for direction, center in zip(directions, centers, strict=True):
            signed_tangent = scale(-1 if center.startswith("-") else 1, cross(start, direction))
            overlap_at_sample = (dot(reflected_endpoint, start)*sample_cosine
                                 + dot(reflected_endpoint, signed_tangent)*sample_sine)
            assert Q(1, 2) < overlap_at_sample < 1
            samples.append(overlap_at_sample)
        ratio = samples[1]/samples[0]
        numerator, denominator = factors
        assert all(fmpz(prime).is_prime() for prime in (*numerator, *denominator))
        assert prod(prime**power for prime, power in numerator.items()) == ratio.numerator
        assert prod(prime**power for prime, power in denominator.items()) == ratio.denominator
        prime_powers.extend(prime**power for group in factors for prime, power in group.items())
        supports.append(len(numerator)+len(denominator))
        phase_bounds.append(Q(98, 11)*abs(samples[0]-samples[1]))
    assert max(prime_powers) == 701020794319 and max(supports) == 9
    prime_support = {prime for factors in FACTORS for group in factors for prime in group}
    assert len(prime_support) == 31
    word_lengths = [sum(power for group in factors for power in group.values())
                    for factors in FACTORS]
    assert max(word_lengths) == 10
    assert 60*sample_sine < 1 and 4*sample_sine < Q(1, 15)
    lower = min(phase_bounds)
    assert lower == Q(23395739136, 6726183492925)
    x = Q(225, 128)
    exponential_upper = sum(x**j/factorial(j) for j in range(7))+x**7/(factorial(7)*(1-x/8))
    assert exponential_upper < 6 and lower*lower/6 > Q(1, 500000)
    assert Q(4*196*7, 6*22) > 40
    assert 2**8*8**7 > 9**7 and 2**8*9**15 < 3**8*8**15
    jitter = Q(1, 4000000)
    half_tangent = Q(1, 128)
    assert 2*(half_tangent**3/3-half_tangent**5/5) > jitter
    overlap_gap = lower*Q(11, 98)
    assert overlap_gap == Q(2626052352, 6726183492925)
    calibration = arb(2).log()/(4*(arb(9)/8).log()*arb(2).sqrt())
    lower_with_jitter = overlap_gap-2*jitter
    assert calibration*arb(overlap_gap.numerator)/overlap_gap.denominator > arb("0.0004061649")
    assert (calibration*arb(lower_with_jitter.numerator)/lower_with_jitter.denominator
            > arb("0.0004056447"))
    print("Verified eight prime factorizations, the Gaussian bounds and the isolated prime window.")


if __name__ == "__main__":
    certify()
