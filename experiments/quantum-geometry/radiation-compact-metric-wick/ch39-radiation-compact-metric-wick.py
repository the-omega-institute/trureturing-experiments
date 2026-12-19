"""Replay characteristic metric traces and compensation at the observation vertex."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys


def verify_trace():
    deadline = Fraction(7)
    for time in (Fraction(2), Fraction(4), Fraction(6)):
        radius = deadline - time
        # Use b(t,r)=t*r^2. The angular part gives zero on v=0.
        b = time * radius**2
        time_derivative_tb = 2 * time * radius**2
        radial_derivative_tb = 2 * time**2 * radius
        product_rule = (
            -2 * (time_derivative_tb - radial_derivative_tb) + 2 * time * b / radius
        ) / time
        derivative_on_cone = 2 * time * radius**3 - 3 * time**2 * radius**2
        assert product_rule == -2 * derivative_on_cone / (time * radius)


def verify_compensation():
    deadline, time, other_time = Fraction(7), Fraction(3), Fraction(4)

    def first(s):
        return (deadline - s)**2 / s

    def cross(s, t):
        return (deadline - s) * (deadline - t) / (s * t)

    # Compensating signed shells have masses +1 and -1 for the weighted trace.
    first_errors = []
    cross_errors = []
    for step in (Fraction(1, 2), Fraction(1, 4), Fraction(1, 8)):
        vertex = deadline - step
        left_shells = ((time, 1), (vertex, -1))
        right_shells = ((other_time, 1), (vertex, -1))
        assert sum(sign for _, sign in left_shells) == 0
        assert sum(sign for _, sign in right_shells) == 0
        first_value = sum(sign * first(s) for s, sign in left_shells)
        cross_value = sum(
            sign * other_sign * cross(s, t)
            for s, sign in left_shells
            for t, other_sign in right_shells
        )
        first_errors.append(abs(first_value - first(time)))
        cross_errors.append(abs(cross_value - cross(time, other_time)))
    assert all(later < earlier / 4 for earlier, later in zip(first_errors, first_errors[1:]))
    assert all(later < earlier for earlier, later in zip(cross_errors, cross_errors[1:]))
    assert first(deadline) == cross(deadline, other_time) == cross(time, deadline) == 0


def main():
    root = Path(__file__).resolve().parent.parent
    sources = (
        ("radiation-one-point-wick-inverse", "cd690dee250866050a9c2f681dbe907cf62af5007a1b637d08157fe01625a402"),
        ("radiation-causal-weyl-observation", "00e566c3e3ec4d842896e6fd2d593f25847fdf8c4cef2badb82d28fffe3d9d0b"),
    )
    paths = [Path(arg) for arg in sys.argv[1:]] or [root / slug / "README.md" for slug, _ in sources]
    for path, (_, digest) in zip(paths, sources, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_trace()
    verify_compensation()
    print("Characteristic trace and compensated one-event readings passed")


if __name__ == "__main__":
    main()
