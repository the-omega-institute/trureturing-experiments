"""Exact reconstruction from ten marked timelike Jacobi-volume directions."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

LAB = Path(__file__).resolve().parent.parent
fan = run_path(str(LAB / "timelike-ricci-fan" / "ch39-timelike-ricci-fan.py"))
dot, invert, minkowski, norm_infinity = (fan[name] for name in
                                         ("dot", "invert", "minkowski", "norm_infinity"))
AXES = fan["AXES"]
COMPONENTS = tuple(combinations_with_replacement(range(4), 2))
RADIUS = Q(1, 2)


def observer_parameters():
    yield 0, 0, 0
    for axis in AXES:
        for sign in (1, -1):
            yield tuple(Q(sign * x, 3) for x in axis)
    for first, second in combinations(AXES, 2):
        yield tuple(Q(x + y, 3) for x, y in zip(first, second))


def frame(b):
    b = tuple(map(Q, b))
    radius_squared = dot(b, b)
    gamma = (1 + radius_squared) / (1 - radius_squared)
    spatial = tuple(2*x / (1 - radius_squared) for x in b)
    u = (gamma, *spatial)
    screen = tuple((height, *(axis[j] + height * value / (gamma + 1)
                              for j, value in enumerate(spatial)))
                   for height, axis in zip(spatial, AXES))
    assert gamma > 0 and minkowski(u, u) == -1
    assert all(minkowski(u, e) == 0 for e in screen)
    assert all(minkowski(a, b) == (i == j)
               for i, a in enumerate(screen) for j, b in enumerate(screen))
    return u, screen


def endpoints(u, e):
    v = tuple(a + RADIUS*b for a, b in zip(u, e))
    w = tuple(a - RADIUS*b for a, b in zip(u, e))
    separation = tuple(a - b for a, b in zip(v, w))
    assert v[0] > 0 and w[0] > 0
    assert minkowski(v, v) == minkowski(w, w) == -1 + RADIUS**2
    assert minkowski(separation, separation) == 4 * RADIUS**2
    return v, w


def contraction(tensor, first, second):
    return sum(tensor(i, j, k, l) * first[i] * second[j] * first[k] * second[l]
               for i, j, k, l in product(range(4), repeat=4))


def check_intervals(frames, design, inverse):
    entries = tuple(Q((-1)**i * (i + 1), i + 2) for i in range(17))
    expected = fan["ricci"](entries)
    tensor = fan["tensor"](entries, (Q(1, 7), Q(-3, 5), Q(4, 9)))
    readings = tuple(dot(row, expected) for row in design)
    assert tuple(dot(row, readings) for row in inverse) == expected

    scale = Q(1, 12)
    epsilon = Q(1, 10**12)
    worst = max(inverse, key=lambda row: sum(map(abs, row)))
    noisy = []
    pairs = set()
    for (u, screen), expected_read, weight in zip(frames, readings, worst):
        tidal = tuple(contraction(tensor, u, e) for e in screen)
        assert sum(tidal) == expected_read
        for e, curvature in zip(screen, tidal):
            v, w = endpoints(u, e)
            assert contraction(tensor, v, w) == 4 * RADIUS**2 * curvature
            pairs.add((v, w))
        sign = 1 if weight >= 0 else -1

        def estimate(h, error):
            flat = 4 * RADIUS**2 * h**2
            intervals = (
                flat - 4 * RADIUS**2 * h**4 * value / 3 + (i + 1)*h**5 + error
                for i, value in enumerate(tidal)
            )
            return 3 * sum(flat - observed for observed in intervals) / (4 * RADIUS**2 * h**4)

        assert 2*estimate(scale/2, 0) - estimate(scale, 0) == expected_read
        noisy.append(2*estimate(scale/2, -sign*epsilon) - estimate(scale, sign*epsilon))
    assert len(pairs) == 30
    error = max(abs(dot(row, noisy) - value) for row, value in zip(inverse, expected))
    assert error == norm_infinity(inverse) * 297 * epsilon / (4 * RADIUS**2 * scale**4)
    print("30 distinct spacelike pairs, exact two-scale cancellation and sharp interval-noise factor.")


def check_de_sitter():
    radius_squared = RADIUS**2
    # In unit de Sitter, cos(length) = 1 - 2 r² sinh²(h sqrt(1-r²))/(1-r²).
    cosine_quadratic = -2 * radius_squared
    cosine_quartic = -2 * radius_squared * (1 - radius_squared) / 3
    distance_quadratic = -2 * cosine_quadratic
    distance_quartic = 2 * (distance_quadratic**2 / 24 - cosine_quartic)
    assert distance_quadratic == 4 * radius_squared
    assert distance_quartic == 4 * radius_squared / 3
    # All three normalized lengths contribute half of the same quadratic correction.
    volume_coefficient = 3 * distance_quartic / (2 * distance_quadratic)
    assert volume_coefficient == Q(1, 2)  # (sinh(h)/h)^3 and -Ric(u,u)/6.
    print("Unit de Sitter gives the volume coefficient +1/2 from both instruments.")


def main():
    frames = tuple(frame(b) for b in observer_parameters())
    design = tuple(tuple((1 if i == j else 2) * u[i] * u[j] for i, j in COMPONENTS)
                   for u, _ in frames)
    determinant, inverse = invert(design)
    assert len(design) == 10
    assert determinant == Q(1793613375, 60236288)
    assert norm_infinity(inverse) == Q(41, 9)
    print(f"10 directional Ricci coefficients. Determinant {determinant}, "
          f"inverse infinity norm {norm_infinity(inverse)}.")
    check_intervals(frames, design, inverse)
    check_de_sitter()


if __name__ == "__main__":
    main()
