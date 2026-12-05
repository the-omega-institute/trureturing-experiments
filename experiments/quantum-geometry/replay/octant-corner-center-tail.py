"""Measure one maximally mixed direction, conditional on the positive octant.

E_t means all t frames are triple-first-corner or triple-center frames.
Certify lim t^2 P(E_t) and the conditional transverse two-qubit readout.
Run with python-flint 0.9.0.
"""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


geometry = run_path(str(Path(__file__).with_name("first-frame-qubit-minimum.py")))
children, dot, effect = (geometry[key] for key in ("children", "dot", "effect"))
ROOT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
MAX_CENTERS = 3
RUN_CUTOFF = 32


def linear(x, a, y, b):
    return tuple(x * ai + y * bi for ai, bi in zip(a, b))


def next_center(a, h, k):
    # The columns are a,b,c with h=b+c. Each corner frame adds 3a to
    # b and c. The center frame multiplies by the matrix 3*ones - I.
    return linear(2 + 18 * k, a, 3, h), linear(6 + 30 * k, a, 5, h)


def partial_sums(a, h, determinant, remaining):
    norm2 = dot(a, a)
    mass = arb(determinant) / (9 * arb.pi() * arb(norm2).sqrt()**3)
    # The limiting transverse coordinate has variance 1/(54 ||a||^2).
    # A product of two Pauli measurements along (0,1,-1)/sqrt(2)
    # has conditional mean equal to half that second moment after scaling.
    moment = mass / (108 * norm2)
    if remaining:
        for k in range(RUN_CUTOFF):
            child_a, child_h = next_center(a, h, k)
            child_mass, child_moment = partial_sums(child_a, child_h, 8 * determinant, remaining - 1)
            mass += child_mass
            moment += child_moment
    return mass, moment


def missing_mass():
    # With column sums p,q,q, s=q/p stays in [5/6,3/2].
    # For zero intervening corners the normalized planar-area ratio is
    # 8s^2/((2+6s)(3+5s)^2) <= 1/45. For k>=1 it is at most
    # (3/25)(5/6+3k)^(-3). Bound the decreasing series by a term + integral.
    def series_bound(x):
        return Fraction(3, 25) * (1 / x**3 + 1 / (6 * x**2))

    rho = Fraction(1, 32)
    assert Fraction(1, 45) + series_bound(Fraction(5, 6) + 3) < rho
    long_run = series_bound(Fraction(3 * RUN_CUTOFF))
    # Sum over excess centers, or one long run with arbitrary other runs.
    plane = rho**(MAX_CENTERS + 1) / (1 - rho) + long_run / (1 - rho)**2
    # mass / planar area = p*q^2/(9*pi*||a||^3) <= 3*sqrt(3)/(4*pi) < 1/2.
    return arb(plane.numerator) / (2 * plane.denominator)


def frame(triangle, digit):
    for _ in range(3):
        triangle = children(triangle)[digit]
    return triangle


def calibrate():
    a, b, c = ROOT
    triangle = ROOT
    for k in range(4):
        center = frame(triangle, 3)
        assert next_center(a, linear(1, b, 1, c), k) == (center[0], linear(1, center[1], 1, center[2]))
        assert abs(dot(center[0], geometry["cross"](center[1], center[2]))) == 8
        triangle = frame(triangle, 0)
    triangles = [ROOT]
    for depth in range(1, 4):
        triangles = [frame(v, digit) for v in triangles for digit in (0, 3)]
        probability = sum(effect(v)[0] for v in triangles) / (arb.pi() / 2)
        print(f"t={depth}, P(E_t)={probability}")


def main():
    ctx.prec = 144
    calibrate()
    lo, numerator = partial_sums(ROOT[0], (0, 1, 1), 1, MAX_CENTERS)
    omitted = missing_mass()
    hi = lo + omitted
    assert lo > arb("0.03819954") and hi < arb("0.03820127")
    print(f"Mixed-state survival coefficient between {lo} and {hi}")
    # All omitted words have passed a center. Already at the first center
    # a >= (2,3,3) componentwise, and subsequent centers increase it.
    print("Conditional scaled two-qubit product between",
          numerator / hi, "and", (numerator + omitted / (108 * 22)) / lo)


if __name__ == "__main__":
    main()
