"""Replay the scalar-family Wilson gap and the fixed-scale gauge matching."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from flint import arb, ctx, fmpq


SOURCES = {
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    "ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md":
        "65429882ec6faa4517b71b59186138f0e46561d4f76486d0c86bb3139ed6ac46",
    "ch39-fixed-crossing-wilson-two-torsion-obstruction.md":
        "bee4e768aa57d9f46c6c524abdc2605fdd757684223e55468687a91d4ab4c5b8",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    "ch39-coherent-heat-bound-full-higgs-no-positive-light-crossing.md":
        "0ad0f7597cc62e1f3b71d1cb6eacaebf272687a77dda8b753718bb70a40c99f5",
}

# Each row gives the integer hypercharge and the color and weak dimensions.
FAMILY = ((1, 3, 2), (-4, 3, 1), (2, 3, 1), (-3, 1, 2), (6, 1, 1))
COPIES = 9
MASS = 10**9
KK = 2 * 10**16
MATCHING_INPUT = 10**3


def require(condition, description):
    if not condition:
        raise RuntimeError(description)


def exact(value):
    rational = Fraction(value)
    return arb(fmpq(rational.numerator, rational.denominator))


def gauge_indices(charge, color, weak):
    index_color = Fraction(weak, 2) if color == 3 else Fraction(0)
    index_weak = Fraction(color, 2) if weak == 2 else Fraction(0)
    index_hypercharge = Fraction(color * weak * charge**2, 60)
    return index_hypercharge, index_weak, index_color


def check_fields():
    indices = [gauge_indices(*row) for row in FAMILY]
    index_sum = tuple(map(sum, zip(*indices)))
    require(index_sum == (2, 2, 2), "unequal family indices")
    moments = [color * weak * charge**2 for charge, color, weak in FAMILY]
    require(sum(moments) == 120, "charge-square multiplicity")
    half_turn_twice = (0, 0, 1, -1)
    spin_twice = (0, 0, 1, 1)
    for charge, _, _ in FAMILY:
        boundary_twice = tuple(-charge * bit for bit in half_turn_twice)
        require(
            all((anchor + charge * bit) % 2 == 0
                for anchor, bit in zip(boundary_twice, half_turn_twice)),
            "scalar at the crossing must be periodic",
        )
        fermion_parity = tuple(
            (spin + charge * bit) % 2 for spin, bit in zip(spin_twice, half_turn_twice)
        )
        require(fermion_parity == ((0, 0, 1, 1) if charge % 2 == 0 else (0, 0, 0, 0)),
                "fermion parity at the crossing")
    odd_indices = [index for (charge, _, _), index in zip(FAMILY, indices) if charge % 2]
    odd_dirac = tuple(Fraction(4, 3) * sum(column) for column in zip(*odd_indices))
    require(odd_dirac == (Fraction(8, 15), Fraction(8, 3), Fraction(4, 3)),
            "odd Dirac index sums disagree with the fixed-scale source")
    beta_scalar = tuple(COPIES * index / 3 for index in index_sum)
    require(beta_scalar == (6, 6, 6), "scalar beta must be the same on each branch")
    return sum(moments), odd_dirac, beta_scalar


def check_winding(multiplicity_moment, pi):
    require(COPIES - 8 == 1, "one massless family must survive the Dirac comparison")
    # Minimum winding norm comes from four different pairs in the five-tuple.
    shortest = exact(Fraction(4, 5))
    moment = 6 / (arb(5).sqrt() * pi**6 * shortest**4)
    gain = 2 * 6 * 8 * moment / (16 * pi**2)
    # A diameter-j shell has 20*j**3+10*j points and q_*(w) >= j**2/2.
    # Use zeta(2) < 2 and zeta(4) < 4/3 by integral comparison.
    shell_bound = 2**2 * arb(2).sqrt() * (20 * 2 + 10 * exact(Fraction(4, 3)))
    require(shell_bound < 302, "diameter sum bound")
    # (w.t)^2 <= 5*q_*(w)*|t|^2; the second heat moment has Gamma(7/2).
    gamma = 15 * pi.sqrt() / 8
    loss = (
        COPIES * exact(Fraction(5 * multiplicity_moment, 8)) * exact(Fraction(MASS, KK))
        * gamma * 302 / (arb(5).sqrt() * pi**5)
    )
    require(arb("0.00414246234") < gain < arb("0.00414246235"), "massless winding gain")
    require(loss < arb("0.00004951"), "mass loss bound")
    require(gain - loss > arb("0.0040929"), "strict full-torus gap")
    print("diameter majorant:", shell_bound.str(17))
    print("massless gain coefficient:", gain.str(17))
    print("mass loss coefficient upper bound:", loss.str(17))
    print("net coefficient lower bound:", (gain - loss).str(17))


def check_threshold(odd_dirac, beta_scalar, pi):
    # Recompute the original two-difference elimination with the source inputs.
    initial = [4 * pi / arb(g)**2 for g in ("0.467453", "0.63811", "1.0583")]
    sm_beta = (Fraction(41, 10), Fraction(-19, 6), Fraction(-7))
    b12 = exact(sm_beta[0] - sm_beta[1])
    b23 = exact(sm_beta[1] - sm_beta[2])
    odd12 = exact(odd_dirac[0] - odd_dirac[1])
    odd23 = exact(odd_dirac[1] - odd_dirac[2])
    eliminant = b23 * odd12 - b12 * odd23
    require(eliminant < 0, "degenerate or wrongly oriented crossing equation")
    d12, d23 = initial[0] - initial[1], initial[1] - initial[2]
    w_difference = 2 * pi * (b23 * d12 - b12 * d23) / eliminant
    log_scale = (2 * pi * d23 - odd23 * w_difference) / b23
    mu = MATCHING_INPUT * log_scale.exp()
    require(669943233730000 < mu < 669943233750000, "crossing energy bracket")
    # The source gives 0 <= W_even < 1e-12 at the original crossing.
    w_even = arb(0).union(arb("1e-12"))
    original = initial[2] + (
        7 * log_scale - exact(odd_dirac[2]) * w_difference - exact(Fraction(8, 3)) * w_even
    ) / (2 * pi)
    require(38 < original < 39, "source inverse coupling bracket")

    cutoff = (KK / mu)**2
    s = exact(Fraction(MASS, KK))**2
    require(800 < cutoff < 900, "source finite proper-time cutoff")
    require(MATCHING_INPUT < MASS and 0 < cutoff * s < 1, "mass or E1 regime")
    # Q[n] >= |n|_1 gives a product of four geometric sums.
    theta_limit = arb("1.025")
    require((1 + 2 / (cutoff.exp() - 1))**4 < theta_limit, "periodic theta bound")
    w_bound = theta_limit * ((mu / MASS).log() + 1 / (2 * arb(1).exp()))
    discount_bound = exact(beta_scalar[0]) * w_bound / (2 * pi)
    require(discount_bound < arb("13.3107"), "common scalar threshold discount")
    require(38 - discount_bound > arb("24.6893"), "positive common inverse coupling")
    print("crossing energy (GeV):", mu.str(20))
    print("original common inverse coupling:", original.str(14))
    print("periodic scalar exposure upper bound:", w_bound.str(17))
    print("common scalar discount upper bound:", discount_bound.str(17))
    print("new common inverse coupling exceeds:", "24.6893")


def main():
    ctx.prec = 256
    ctx.threads = 1
    directory = Path(__file__).resolve().parent
    for name, expected in SOURCES.items():
        require(sha256((directory / name).read_bytes()).hexdigest() == expected,
                f"source SHA-256 mismatch: {name}")
    print(f"source SHA-256 checks passed: {len(SOURCES)}")
    pi = arb.pi()
    moment, odd_dirac, scalar_beta = check_fields()
    print("complex gauge components per family:", sum(c * w for _, c, w in FAMILY))
    print("sum of multiplicity times squared charge:", moment)
    print("nine-family beta:", tuple(map(str, scalar_beta)))
    check_winding(moment, pi)
    check_threshold(odd_dirac, scalar_beta, pi)


if __name__ == "__main__":
    main()
