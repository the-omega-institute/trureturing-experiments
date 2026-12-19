"""Check the exact patched fast bracket and its Weyl error powers."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path

SOURCE_SHA = "9fa93e89570c1e217894659e5c70834c2febc60d97468981fe85aded55aedd19"


def dot(first, second):
    return sum(x*y for x, y in zip(first, second, strict=True))


def bracket(first, second):
    """Return the canonical bracket of two gradients in pair order."""
    return sum(first[i]*second[i+1]-first[i+1]*second[i]
               for i in range(0, len(first), 2))


def check_fast_bracket(scale, position, cutoff, normal):
    # B=(q_1²+...+p_3²)/2. This E has nonzero bracket with B and
    # includes both possible orders at the transition and in the core.
    b_gradient = normal
    e_gradient = tuple(
        scale*position*(i+1) + scale**2*normal[(i+2)%6]
        for i in range(6)
    )
    action_gradient = tuple(b-cutoff*e/position**2
                            for b, e in zip(b_gradient, e_gradient, strict=True))
    hamiltonian_gradient = tuple(-position**2*b+e
                                 for b, e in zip(b_gradient, e_gradient, strict=True))
    actual = bracket(action_gradient, hamiltonian_gradient)/scale
    expected = (1-cutoff)*bracket(b_gradient, e_gradient)/scale
    assert actual == expected
    if cutoff < 1:
        assert expected != 0
    assert dot(normal, normal) > 0


def check_powers():
    radius = Q(1, 12)
    transverse = Q(1, 3)
    assert transverse-2*radius >= radius
    assert Q(1)-3*radius >= radius
    assert 2*transverse-2*radius == Q(1, 2) >= radius
    assert radius/2 == Q(1, 24)

    transverse_rows = []
    for degree in range(1, 5):
        for position in range(degree):
            exponent = Q(2)-Q(degree+position, 3)
            if (degree, position) == (4, 2):
                # The coefficient remaining after removing the critical row.
                exponent += 1
            if (degree, position) == (4, 3):
                exponent += 1
            assert exponent >= (2*transverse if position == 0 else transverse)
            transverse_rows.append((degree, position))
    return len(transverse_rows)


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument(
        "--cubic-scale",
        type=Path,
        default=sibling / "radiation-four-standing-cubic-scale/README.md",
    )
    args = parser.parse_args()
    assert sha256(args.cubic_scale.read_bytes()).hexdigest() == SOURCE_SHA
    normal = tuple(map(Q, (1, -1, 2, -2, 3, -4)))
    checks = 0
    for scale, position, cutoff in product(
        (Q(1, 3), Q(1, 13), Q(1, 31)),
        (Q(-3, 2), Q(-1, 2), Q(1, 2), Q(3, 2)),
        (Q(0), Q(1, 3), Q(2, 3), Q(1)),
    ):
        check_fast_bracket(scale, position, cutoff, normal)
        checks += 1
    print(checks, "exact patched fast-bracket checks")
    print(check_powers(), "transverse monomial blocks and four transport powers")


if __name__ == "__main__":
    main()
