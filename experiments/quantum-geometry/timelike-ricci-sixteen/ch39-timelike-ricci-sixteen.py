"""Rational controls for the projection cases in the Ricci lower bound."""

from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

LAB = Path(__file__).resolve().parent.parent
markings = run_path(str(LAB / "world-operator-holonomy-markings"
                           / "ch39-world-operator-holonomy-markings.py"))
rank = markings["rank"]

PARAMETERS = ((1, 0),) + tuple((1, Fraction(k, 3)) for k in range(-5, 6) if k) + ((0, 1),)


def monomials(degree, a, b):
    return tuple(a**(degree - power) * b**power for power in range(degree + 1))


def from_quartic_point(quartic):
    return quartic[1:]


def from_secant_point(quartic):
    return (quartic[0] - quartic[4], *quartic[1:4])


def projective_key(vector):
    first = next(value for value in vector if value)
    return tuple(Fraction(value, first) for value in vector)


def main():
    quartics = [monomials(4, a, b) for a, b in PARAMETERS]
    assert all(rank(points) == 4 for points in combinations(quartics, 4))

    center_images = [from_quartic_point(quartic) for quartic in quartics]
    assert center_images[0] == (0, 0, 0, 0)
    cubics = []
    for (a, b), image in zip(PARAMETERS, center_images):
        cubic = monomials(3, a, b)
        assert image == tuple(b * value for value in cubic)
        cubics.append(cubic)
    assert rank(cubics) == 4
    assert len({projective_key(cubic) for cubic in cubics}) == len(PARAMETERS)
    print(f"Center on quartic: one simple base point, {len(cubics)} distinct cubic images, rank 4.")

    secant_images = [from_secant_point(quartic) for quartic in quartics]
    assert all(any(image) for image in secant_images)
    assert rank(secant_images) == 4
    assert projective_key(secant_images[0]) == projective_key(secant_images[-1])
    assert len({projective_key(image) for image in secant_images}) == len(PARAMETERS) - 1
    for (a, b), image in zip(PARAMETERS[1:-1], secant_images[1:-1]):
        assert Fraction(image[2], image[1]) == Fraction(b, a)
    print(f"Secant center: {len(secant_images)} parameters, one double fiber, rank 4.")


if __name__ == "__main__":
    main()
