"""Necessary congruences for four-edge synchronization, including the Spin lift."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
from sys import argv


def exclusion(model, previous, order, mounting, prime, *, sign_branch=None, only=None):
    add, scale, dot, cross = (model[name] for name in ("add", "scale", "dot", "cross"))
    start, end, lines = model["geometry"](order, mounting, model["exact"])
    exact_frames = previous["terminal_frames"](start, end, lines, model["exact"])
    circle = [tuple(x % prime for x in pair) for pair in previous["circle_residues"](prime)]
    roots = {}
    for value in range(prime):
        roots.setdefault(value * value % prime, []).append(value)

    def reduce(vector):
        return tuple(int(value.numerator) * pow(int(value.denominator), -1, prime) % prime
                     for value in vector)

    origin, target = reduce(start), reduce(end)
    frames = [tuple(map(reduce, frame)) for frame in exact_frames]

    def multiply(left, right):
        a, u = left
        b, v = right
        return ((a * b - dot(u, v)) % prime,
                tuple(x % prime for x in add(add(scale(a, v), scale(b, u)), cross(u, v))))

    def readouts(points, axes, signs):
        # For each edge the (quaternion, complex number) pair is defined up to
        # simultaneous rational scaling. Choose the representative with unit norm mod p.
        reset = 1
        choices = []
        for x, y, axis, sign in zip(points[:-1], points[1:], axes, signs, strict=True):
            cosine = dot(x, y) % prime
            reset = reset * cosine % prime
            if cosine == prime - 1:
                axis_signs = (-1, 1) if sign is None else (sign,)
                choices.append([((0, scale(epsilon, axis)), (0, 1)) for epsilon in axis_signs])
            else:
                quat = (1 + cosine, tuple(value % prime for value in cross(x, y)))
                sines = (roots[(1 - cosine * cosine) % prime] if sign is None
                         else (sign * dot(quat[1], axis) % prime,))
                choices.append([(quat, (1 + cosine, sine)) for sine in sines])

        for edges in product(*choices):
            quat, real, imag = (1, (0, 0, 0)), 1, 0
            for edge_quat, (edge_real, edge_imag) in edges:
                quat = multiply(edge_quat, quat)
                real, imag = ((real * edge_real - imag * edge_imag) % prime,
                              (real * edge_imag + imag * edge_real) % prime)
            norm = (real * real + imag * imag) % prime
            assert norm and norm == (quat[0] * quat[0] + dot(quat[1], quat[1])) % prime
            inverse = pow(norm, -1, prime)
            yield (reset, *(value * part * inverse % prime
                            for value in (quat[0], *quat[1]) for part in (real, -imag)))

    def states(frame, rotation, chart):
        incoming, departure, direct, quarter = frame
        terminal = add(scale(rotation[0], direct), scale(rotation[1], quarter))
        normal = cross(target, terminal)
        readings = set()
        for cosine, sine in circle:
            first = add(scale(cosine, origin), scale(sine, departure))
            tangent = add(scale(-sine, origin), scale(cosine, departure))
            m = dot(tangent, target) % prime
            n = dot(tangent, terminal) % prime
            square = (m * m + n * n) % prime
            if square:
                directions = [(m * pow(q, -1, prime) % prime, n * pow(q, -1, prime) % prime)
                              for q in roots.get(square, ())]
            else:
                assert m == n == 0
                directions = circle
            for last_cosine, last_sine in directions:
                last = add(scale(last_cosine, target), scale(last_sine, terminal))
                last_tangent = add(scale(-last_sine, target), scale(last_cosine, terminal))
                middle = cross(tangent, last_tangent)
                middle_signs = (-1, 1) if chart is None else (chart[0],)
                sine_signs = (None,) * 4 if chart is None else chart[1]
                for sign in middle_signs:
                    points = (origin, first, scale(sign, middle), last, target)
                    readings.update(readouts(points, (incoming, tangent, last_tangent, normal), sine_signs))
        return readings

    charts = (None, None) if sign_branch is None else sign_branch
    if only is not None:
        index = int(only.numerator) * pow(int(only.denominator), -1, prime) % prime
        left, right = (states(frame, circle[index], chart)
                       for frame, chart in zip(frames, charts, strict=True))
        return len(left), len(right), len(left & right)

    excluded = set()
    for index, rotation in enumerate(circle):
        left, right = (states(frame, rotation, chart)
                       for frame, chart in zip(frames, charts, strict=True))
        if left.isdisjoint(right):
            excluded.add(index if index < prime else "infinity")
    if sign_branch is not None:
        return tuple(index for index in (*range(prime), "infinity") if index in excluded)
    old = set(previous["excluded_transports"](start, end, lines, prime, model["exact"],
                                             common_middle=False))
    assert old <= excluded, (order, mounting, prime, old - excluded)
    added = sorted(excluded - old, key=lambda value: (isinstance(value, str), value))
    print(f"{order}, {mounting:+d}, mod {prime}: {len(excluded)}/{prime + 1} excluded, "
          f"previous {len(old)}, additional {added}", flush=True)


def main():
    here = Path(__file__).resolve().parent
    model = run_path(str(here / "waist-four-four-equal-first-elimination.py"))
    previous = run_path(str(here / "waist-four-four-real-ratio-sieve.py"))
    if len(argv) == 1:
        signs = ((-1, (1, -1, -1, -1)), (-1, (1, -1, -1, 1)))
        wide_counts = {19: 2, 23: 7, 31: 21, 43: 14, 59: 28, 67: 18, 127: 49}
        for prime, count in wide_counts.items():
            excluded = exclusion(model, previous, Fraction(1, 3), -1, prime, sign_branch=signs)
            assert len(excluded) == count, (prime, excluded)
            print(f"real sign branch mod {prime}: {count}/{prime + 1} classes excluded {excluded}")
        for prime, expected in ((43, (48, 48, 0)), (59, (48, 42, 0)), (127, (118, 112, 0))):
            observed = exclusion(model, previous, Fraction(1, 3), -1, prime,
                                 sign_branch=signs, only=Fraction(1, 1000))
            assert observed == expected, (prime, observed)
            print(f"tau=1/1000, real sign branch mod {prime}: arm sizes {observed[:2]}, "
                  f"common readouts {observed[2]}", flush=True)
        return
    for prime, order, mounting in product(map(int, argv[1:]), (Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        assert prime % 4 == 3 and all(prime % n for n in range(2, int(prime**0.5) + 1))
        exclusion(model, previous, order, mounting, prime)


if __name__ == "__main__":
    main()
