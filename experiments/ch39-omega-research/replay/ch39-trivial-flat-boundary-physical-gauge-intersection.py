"""Replay the interval bounds for the conditional charge-three crossing."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-uniform-collision-gauge-window-on-interior.md":
        "c0fb8d8266de7a706451937fea380ec3ac4065c50f611620eaadb5fdd7322255",
    "ch39-instantonic-collision-twist-spectrum.md":
        "ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f",
    "ch39-cyclic-serre-flat-double-dual-at-collision.md":
        "4b17d69e1fba34be41f76e1359110af3ea8a210112d5a5c61a496f424c58fdd5",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-six-magnetic-box-frequency.md":
        "de3cc5336eaeef2f8443e80aef6c3f33a46272d40d319ece6e26c9782579cf84",
}
MU0 = 1000
GAUGE_INPUT = ("0.467453", "0.63811", "1.0583")
SM = tuple(map(Fraction, ("41/10", "-19/6", "-7")))
UNIVERSAL_PROJECTOR = (5, 3, -8)
J_PROJECTOR = tuple(map(Fraction, ("23/6", "-111/10", "109/15")))
FIELDS = (
    ("Q", 1, 3, 2),
    ("U", -4, 3, 1),
    ("D", 2, 3, 1),
    ("L", -3, 1, 2),
    ("E", 6, 1, 1),
)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def dirac_weights(charge, color_dimension, weak_dimension):
    hypercharge_index = Fraction(charge**2 * color_dimension * weak_dimension, 60)
    weak_index = Fraction(color_dimension, 2) if weak_dimension == 2 else 0
    color_index = Fraction(weak_dimension, 2) if color_dimension == 3 else 0
    return tuple(Fraction(4, 3) * index for index in
                 (hypercharge_index, weak_index, color_index))


def check_flat_spectrum():
    sigma = (0, 0, Fraction(1, 2), Fraction(1, 2))
    e = (0, 0, 1, -1)
    twists = {
        name: tuple((spin + Fraction(charge, 2) * direction) % 1
                    for spin, direction in zip(sigma, e, strict=True))
        for name, charge, _, _ in FIELDS
    }
    assert twists["Q"] == twists["L"] == (0, 0, 0, 0)
    assert twists["U"] == twists["D"] == twists["E"] == sigma
    for shift, expected in ((twists["Q"], {0: 4, 2: 80}), (sigma, {Fraction(1, 2): 8})):
        levels = Counter()
        # For either shift, any coordinate outside [-2, 2] forces energy > 2.
        for momentum in product(range(-2, 3), repeat=4):
            components = [n + a for n, a in zip(momentum, shift, strict=True)]
            energy = dot(components, components) + sum(components)**2
            if energy <= max(expected):
                levels[energy] += 4
        assert levels == expected, levels


def proper_weight(mu, mass):
    upper = ((mass / mu)**2).expint(1)
    lower = ((mass / MU0)**2).expint(1)
    return (upper - lower) / 2


def sharp_weight(mu, mass):
    assert MU0 < mass < mu
    return (mu / mass).log()


def between(value, lower, upper):
    assert arb(lower) < value < arb(upper), (value, lower, upper)


def main():
    ctx.threads, ctx.prec = 1, 192
    for name, expected_hash in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected_hash, name
    check_flat_spectrum()
    weights = {name: dirac_weights(charge, color, weak)
               for name, charge, color, weak in FIELDS}
    light = tuple(q + l for q, l in zip(weights["Q"], weights["L"], strict=True))
    universal = tuple(map(sum, zip(*weights.values(), strict=True)))
    assert light == (Fraction(8, 15), Fraction(8, 3), Fraction(4, 3))
    assert universal == (Fraction(8, 3),) * 3
    assert dot(UNIVERSAL_PROJECTOR, light) == sum(UNIVERSAL_PROJECTOR) == 0
    assert dot(UNIVERSAL_PROJECTOR, SM) == 67
    assert dot(J_PROJECTOR, SM) == sum(J_PROJECTOR) == 0
    assert dot(J_PROJECTOR, light) == -Fraction(268, 15)

    two_pi = 2 * arb.pi()
    initial = tuple(2 * two_pi / arb(g)**2 for g in GAUGE_INPUT)
    log_star = two_pi * dot(UNIVERSAL_PROJECTOR, initial) / 67
    mu_star = MU0 * log_star.exp()
    beta = tuple(arb(str(value)) for value in SM)
    light = tuple(arb(str(value)) for value in light)
    j_0 = dot(tuple(arb(str(value)) for value in J_PROJECTOR), initial)
    target = -two_pi * j_0 / arb("268/15")
    common = tuple(a - (b * log_star + c * target) / two_pi
                   for a, b, c in zip(initial, beta, light, strict=True))
    assert 0 < target < 4 * log_star
    between(3 + log_star / arb(10).log(), "14.8260380052", "14.8260380053")
    between(mu_star, "6.6994323374e14", "6.6994323375e14")
    between(target, "14.2714702736", "14.2714702738")
    for value in common:
        between(value, "38.5285196973", "38.5285196974")

    log_radius = arb("1e-6")
    log_lo, log_hi = log_star - log_radius, log_star + log_radius
    mu_lo, mu_hi = MU0 * log_lo.exp(), MU0 * log_hi.exp()
    assert arb("1e13") < mu_lo < mu_hi < arb("1e17")
    assert 67 * log_radius / two_pi > arb("1e-5")
    gap = arb("1/4")
    time_floor = arb(128)
    trace_tail = 324 * (-(time_floor - 1) * gap).exp()
    weight_tail = trace_tail / (2 * time_floor * gap)
    epsilon = arb("1e-12")
    assert trace_tail < arb("1e-11") and weight_tail < epsilon
    assert 4 * (1 + 2 / (arb(1).exp() - 1))**4 < 324

    print("Dirac weights Q,U,D,L,E:", [tuple(map(str, row)) for row in weights.values()])
    print("flat normalized levels: trivial 0 x 4, 2 x 80; nontrivial 1/2 x 8")
    print("log10(mu/GeV):", (3 + log_star / arb(10).log()).str(15))
    print("mu (GeV):", mu_star.str(15))
    print("W_Q-W_U target:", target.str(15))
    print("limiting common alpha^-1:", common[0].str(15))
    print("per-tower heavy exposure bound:", weight_tail.str(8))
    print("per-tower heavy scale derivative bound:", trace_tail.str(8))

    cases = (
        ("proper-time", proper_weight, 14_167_000_000_000, 14_167_500_000_000),
        ("sharp", sharp_weight, 18_903_000_000_000, 18_903_200_000_000),
    )
    for name, weight, lower_mass, upper_mass in cases:
        low, high = arb(lower_mass), arb(upper_mass)
        assert (low / mu_hi)**2 / arb("3e-6") > time_floor
        low_face = 4 * weight(mu_lo, low) - target - epsilon
        high_face = 4 * weight(mu_hi, high) - target + epsilon
        assert low_face > arb("1e-6") and high_face < arb("-1e-6")
        light_low, light_high = 4 * weight(mu_lo, high), 4 * weight(mu_hi, low)
        for a, b, c in zip(initial, beta, light, strict=True):
            sm_bounds = (b * log_lo, b * log_hi)
            lower = a - (max(sm_bounds) + c * light_high + arb("8/3") * epsilon) / two_pi
            upper = a - (min(sm_bounds) + c * light_low) / two_pi
            assert arb("38.528") < lower < upper < arb("38.529")

        # The inverse color coupling increases over this entire scale interval.
        matter = tuple(4 * c + arb("8/3") * trace_tail for c in light)
        assert beta[2] + matter[2] < 0
        weak_lower = initial[1] - (light[1] * light_high + arb("8/3") * epsilon) / two_pi
        run_lower = (arb("38.528"), weak_lower, initial[2])
        assert min(run_lower) > arb("11.2")
        assert max(c / (2 * two_pi * a) for c, a in zip(matter, run_lower, strict=True)) < arb("0.04")
        assert max(matter) / (2 * two_pi * arb("38.528")) < arb("0.023")
        assert 3 / (2 * two_pi * min(run_lower)) < arb("0.022")

        root_lo, root_hi = lower_mass, upper_mass
        while root_hi - root_lo > 1:
            middle = (root_lo + root_hi) // 2
            residual = 4 * weight(mu_star, arb(middle)) - target
            if residual > 0:
                root_lo = middle
            else:
                assert residual < 0
                root_hi = middle
        print(f"{name} rectangle masses (GeV): ({lower_mass}, {upper_mass})")
        print(f"{name} signed mass-face bounds:", low_face.str(8), high_face.str(8))
        print(f"{name} limiting mass (GeV): ({root_lo}, {root_hi})")


if __name__ == "__main__":
    main()
