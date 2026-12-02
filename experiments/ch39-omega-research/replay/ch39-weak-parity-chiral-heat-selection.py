#!/usr/bin/env python3
"""Replay the center, traces, anomaly moments and charge-selection inequalities."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path


# name, color dimension, weak dimension, color triality, integer hypercharge
FIELDS = (
    ("Q", 3, 2, 1, 1),
    ("Uc", 3, 1, 2, -4),
    ("Dc", 3, 1, 2, 2),
    ("L", 1, 2, 0, -3),
    ("Ec", 1, 1, 0, 6),
)
SOURCES = {
    "ch39-local-chiral-heat-selects-charge-three.md":
        "bd9dc17468e38d51730307785b3ebfd74292e9d5db1cd0f1abc860c315048eb1",
    "ch39-fixed-scale-crossing-eight-dimensional-anomaly-completion.md":
        "6f50fe1877580ee4eeece39ebb8468d427fecbb4bbb0ea752f03a9c1987b8372",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
}


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def sector_traces():
    # Coordinates in cocharacters of the two diagonal tori and the U(1) period.
    lift = (Q(1, 3), Q(1, 3), Q(-2, 3), Q(1, 2), Q(-1, 2), Q(1, 6))
    weak_minus_u1 = (0, 0, 0, Q(1, 2), Q(-1, 2), Q(-1, 2))
    remainder = tuple(a - 3*b for a, b in zip(weak_minus_u1, lift))
    require(all(x.denominator == 1 for x in remainder), "covering torus periods")
    require(sum(remainder[:3]) == sum(remainder[3:5]) == 0, "coroot sums")
    allowed = [(r, s, q) for r, s, q in product(range(3), range(2), range(6))
               if (2*r + 3*s + q) % 6 == 0]
    require(len(allowed) == 6, "quotient character classes")
    require(all(s == q % 2 for _, s, q in allowed), "parity on full character lattice")

    traces = {1: [0, 0, 0, 0], 0: [0, 0, 0, 0]}
    moments = {1: [0, 0, 0], 0: [0, 0, 0]}
    for name, color, weak, triality, q in FIELDS:
        parity = weak - 1
        require((triality, parity, q % 6) in allowed, f"{name} quotient character")
        dim = color * weak
        indices = (dim*q*q, Q(dim*q*q, 60),
                   Q(color, 2) if weak == 2 else 0,
                   Q(weak, 2) if color == 3 else 0)
        traces[parity] = [old + value for old, value in zip(traces[parity], indices)]
        moments[parity] = [old + dim*q**degree
                           for old, degree in zip(moments[parity], (1, 3, 5))]
    require(traces == {1: [24, Q(2, 5), 2, 1], 0: [96, Q(8, 5), 0, 1]},
            "group traces per normalized generator")
    require(moments == {1: [0, -48, -480], 0: [0, 48, 4800]},
            "separate odd moments")
    require(2*(moments[1][2] + moments[0][2]) == 8640, "original 8D anomaly")
    require(2*(moments[1][2] - moments[0][2]) == -10560, "alternating 8D anomaly")
    require(3*moments[1][1] == -144, "projected three-copy 4D hypercharge anomaly")
    print("Full G6 lattice: weak parity = q mod 2. Raw odd/even q² traces: 24/96.")
    print("Per generator: odd (2/5, 2, 1), even (8/5, 0, 1).")
    print("Odd/even fifth moments: -480/4800. Original/flipped 8D trace: 8640/-10560.")
    return traces[1][1:], traces[0][1:]


def action(eta, u, v, energy, charge):
    bulk, index = Q(energy, 3), Q(charge, 2)
    return eta*energy + u*(bulk + index) + v*(bulk - index)


def check_cone(odd, even):
    plus, minus = Q(3), Q(-2)
    require((action(0, 1, 0, 3, plus), action(0, 0, 1, 3, plus)) ==
            (Q(5, 2), Q(-1, 2)), "SD chiral heat")
    require((action(0, 1, 0, 2, minus), action(0, 0, 1, 2, minus)) ==
            (Q(-1, 3), Q(5, 3)), "ASD chiral heat")
    require((action(0, 1, 4, 3, plus), action(0, 1, 4, 2, minus)) ==
            (Q(1, 2), Q(19, 3)), "normalized hypercharge actions")

    # Check the affine identities on the four coordinate rays. These identities
    # then hold everywhere by linearity.
    rays = (
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
        (0, 0, 0, 1),
    )
    lower_gaps = []
    for eta, l1, l2, l3 in rays:
        weights = (l1, l2, l3)
        u = sum(t*w for t, w in zip(odd, weights))
        v = sum(t*w for t, w in zip(even, weights))
        s_plus = action(eta, u, v, 3, plus)
        s_minus = action(eta, u, v, 2, minus)
        require(2*s_plus == 6*eta + Q(2, 5)*l1 + 10*l2 + 4*l3, "positive slope")
        require(3*s_minus == 6*eta + Q(38, 5)*l1 - 2*l2 + 4*l3, "negative slope")
        require(6*(s_minus - s_plus) == 14*l1 - 34*l2 - 4*l3 - 6*eta, "gap plane")
        upper = 14*l1 - 34*l2 - 4*l3
        lower_gaps.append((upper + Q(2, 5)*l1 + 10*l2 + 4*l3,
                           upper + Q(38, 5)*l1 - 2*l2 + 4*l3))
    require(lower_gaps == [(0, 0), (Q(72, 5), Q(108, 5)), (-24, -36), (0, 0)],
            "both projected cone width conditions")

    normalized_plus = action(0, 1, 4, 3, plus)
    normalized_minus = action(0, 1, 4, 2, minus)
    require(normalized_minus - normalized_plus == Q(35, 6), "hypercharge gap")
    require(Q(1, 5) < Q(1, 4) < Q(13, 17), "strict ratio")
    require(action(Q(-1, 6), 1, 4, 3, plus) == 0, "coercivity boundary")
    require(action(Q(35, 6), 1, 4, 3, plus) == action(Q(35, 6), 1, 4, 2, minus),
            "tie boundary")
    for weights, expected in (
        ((1, 1, 1), (Q(17, 5), Q(13, 5), -4)),
        ((1, 3, 8), (Q(72, 5), Q(48, 5), -20)),
    ):
        u = sum(t*w for t, w in zip(odd, weights))
        v = sum(t*w for t, w in zip(even, weights))
        require((u, v, action(0, u, v, 2, minus) - action(0, u, v, 3, plus)) ==
                expected, "common normalized weights")
    print("Normalized q²: S(+3)=1/2, S(-2)=19/3, gap=35/6.")
    print("Equal per-generator / dimension-summed gap at eta=0: -4 / -20.")


def check_projector():
    # A paired positive eigenvalue with sqrt(lambda)=2, D=[[0,2],[2,0]].
    def multiply(left, right):
        return tuple(tuple(sum(a*b for a, b in zip(row, column))
                           for column in zip(*right)) for row in left)

    dirac = ((0, 2), (2, 0))
    square = multiply(dirac, dirac)
    zero = ((0, 0), (0, 0))
    for parity in (-1, 1):
        pin, pout = (1-parity)//2, (1+parity)//2
        selected = ((pin, 0), (0, pout))
        complement = ((pout, 0), (0, pin))
        require(multiply(selected, selected) == selected, "idempotence")
        require(multiply(selected, complement) == zero, "orthogonality")
        require(multiply(dirac, selected) == multiply(complement, dirac), "D exchanges sectors")
        require(multiply(square, selected) == multiply(selected, square), "D² restricts")
        require(multiply(multiply(selected, dirac), selected) == zero, "compressed D is zero")

    for charge, full_kernel, expected in (
        (3, (3, 0), (24, 21)),
        (-2, (0, 2), (14, 16)),
    ):
        selected = complement = 0
        for _, color, weak, _, q in FIELDS:
            index = 1 - q % 2
            dimension = color*weak
            selected += dimension*full_kernel[index]
            complement += dimension*full_kernel[1-index]
        require((selected, complement) == expected, f"k={charge:+d} kernel partition")
    print("Kernels P and 1-P including color/weak components: +3 (24,21), -2 (14,16).")


def check_half_turn():
    changed = []
    for name, color, weak, _, q in FIELDS:
        initial, half_turn = Q(1, 2), Q(1+q, 2) % 1
        require(half_turn == (0 if weak == 2 else initial), f"{name} half-turn character")
        if half_turn != initial:
            changed.append((color*weak, q*q*color*weak))
    ordinary, weighted = map(sum, zip(*changed))
    require(Q(weighted, ordinary) == 3, "raw q² determinant ratio")
    bounds = tuple(Q(weighted, ordinary)*Q(bound) for bound in ("0.0392655", "0.03934031"))
    require(bounds == (Q("0.1177965"), Q("0.11802093")), "weighted Wilson energy bounds")
    print("At fixed +3 crossing: 0.1177965 < weighted Wilson energy gap / M_KK^4 < 0.11802093.")


def main():
    directory = Path(__file__).resolve().parent
    for name, digest in SOURCES.items():
        require(sha256((directory / name).read_bytes()).hexdigest() == digest,
                f"fixed input digest: {name}")
    check_cone(*sector_traces())
    check_projector()
    check_half_turn()


if __name__ == "__main__":
    main()
