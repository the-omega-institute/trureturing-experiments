"""Necessary congruences for rational 4+4 at a real three-factor phase ratio."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path
from sys import argv

from flint import fmpq, fmpq_mpoly_ctx


def circle_residues(prime):
    pairs = []
    for half_tangent in range(prime):
        square = half_tangent * half_tangent
        inverse = pow(1 + square, -1, prime)
        pairs.append(((1 - square) * inverse % prime, 2 * half_tangent * inverse % prime))
    return [*pairs, (-1, 0)]


def phase_numerators(cosine, sine, second_cosine, second_sine, last_cosine, last_sine, prime):
    for first_sign, second_sign, last_sign in product((-1, 1), repeat=3):
        first_imag = first_sign * sine
        second_imag = second_sign * second_sine
        last_imag = last_sign * last_sine
        real = cosine * second_cosine - first_imag * second_imag
        imag = cosine * second_imag + first_imag * second_cosine
        real, imag = real * last_cosine - imag * last_imag, real * last_imag + imag * last_cosine
        yield real % prime, imag % prime
        yield -real % prime, -imag % prime


def terminal_frames(start, end, incoming, exact):
    add, scale, dot, cross = (exact[name] for name in ("add", "scale", "dot", "cross"))
    normal = cross(start, end)
    alignment = dot(start, end)
    frames = []
    for line in incoming:
        first_direction = cross(start, line)
        direct = add(add(scale(alignment, line), cross(normal, line)),
                     scale(dot(normal, line) / (1 + alignment), normal))
        frames.append((line, first_direction, direct, cross(end, direct)))
    return frames


def excluded_transports(start, end, incoming, prime, exact, *, common_middle=True):
    add, scale, dot, cross = (exact[name] for name in ("add", "scale", "dot", "cross"))

    def reduce_vector(vector):
        return tuple(value.numerator * pow(value.denominator, -1, prime) % prime
                     for value in vector)

    frames = [tuple(map(reduce_vector, frame))
              for frame in terminal_frames(start, end, incoming, exact)]
    start, end = map(reduce_vector, (start, end))
    circle = circle_residues(prime)
    square_roots = {}
    for value in range(prime):
        square_roots.setdefault(value * value % prime, []).append(value)

    def states(frame, transport):
        line, first_direction, direct, quarter = frame
        terminal_tangent = add(scale(transport[0], direct), scale(transport[1], quarter))
        terminal_normal = cross(end, terminal_tangent)
        values = set()
        for cosine, sine in circle:
            first_point = add(scale(cosine, start), scale(sine, first_direction))
            first_tangent = add(scale(-sine, start), scale(cosine, first_direction))
            m = dot(first_tangent, end) % prime
            n = dot(first_tangent, terminal_tangent) % prime
            ell = dot(first_tangent, terminal_normal) % prime
            q_squared = (m * m + n * n) % prime
            assert (q_squared + ell * ell) % prime == 1
            if q_squared not in square_roots:
                continue
            if not common_middle and not q_squared:
                return None
            second_cosine = n * dot(line, end) - m * dot(line, terminal_tangent)
            second_sine = -n * dot(first_point, end) + m * dot(first_point, terminal_tangent)
            reset_numerator = cosine * m * (m * dot(first_point, end) +
                                            n * dot(first_point, terminal_tangent)) % prime
            for phase in phase_numerators(cosine, sine, second_cosine, second_sine, m, n, prime):
                if common_middle:
                    values.add((q_squared, reset_numerator, phase))
                    continue
                inverse = pow(q_squared, -1, prime)
                real, imag = phase
                for middle_cosine, middle_sine in product((ell, -ell), square_roots[q_squared]):
                    values.add((reset_numerator * inverse % prime,
                                (real * middle_cosine - imag * middle_sine) * inverse % prime,
                                (real * middle_sine + imag * middle_cosine) * inverse % prime))
        return values

    excluded = []
    for index, rotation in enumerate(circle):
        left, right = (states(frame, rotation) for frame in frames)
        if left is not None and right is not None and left.isdisjoint(right):
            excluded.append(index if index < prime else "infinity")
    return excluded


def eliminates_acute_angles(start, end, incoming, transport, model):
    ring = fmpq_mpoly_ctx.get(("t", "s"), "lex")
    t, s = ring.gens()
    cayley = ring.constant(fmpq(transport.numerator, transport.denominator))
    left, right = (model["arm"](start, end, line, angle, cayley)
                   for line, angle in zip(incoming, (t, s), strict=True))
    reset = model["direct"]["reset_equation"](left, right)
    reset = model["remove"](reset, (left[0], right[0], left[6], right[6]))

    for sign in (-1, 1):
        equal_cosine = left[5] * right[0] - sign * right[5] * left[0]
        resultant = reset.resultant(equal_cosine, "s")
        if not resultant:
            return False
        for factor, _ in resultant.factor()[1]:
            if factor.degrees() != (1, 0):
                continue
            coefficients = factor.to_dict()
            root = -coefficients.get((0, 0), 0) / coefficients[(1, 0)]
            if not 0 < abs(root) < 1:
                continue
            joint = reset.subs({0: root}).gcd(equal_cosine.subs({0: root}))
            if not joint:
                return False
            for second_factor, _ in joint.factor()[1]:
                if second_factor.degrees() == (0, 1):
                    coefficients = second_factor.to_dict()
                    second_root = -coefficients.get((0, 0), 0) / coefficients[(0, 1)]
                    if 0 < abs(second_root) < 1:
                        return False
    return True


def certify_exceptional_transports(start, end, incoming, model):
    dot, cross, scale, add = (model[name] for name in ("dot", "cross", "scale", "add"))
    coefficients = []
    frames = terminal_frames(start, end, incoming, model["exact"])
    for line, _, direct, quarter in frames:
        a, b = dot(line, quarter), -dot(line, direct)
        assert a and 0 < a * a + b * b == 1 - dot(line, end)**2 < 1
        coefficients.append((a, b))

    def square_root(value):
        numerator, denominator = isqrt(value.numerator), isqrt(value.denominator)
        if numerator * numerator == value.numerator and denominator * denominator == value.denominator:
            return Q(numerator, denominator)

    left, right = coefficients
    opposite = tuple(x + y for x, y in zip(left, right, strict=True))
    for a, b in (*coefficients, opposite):
        assert a and square_root(a * a + b * b) is None
    a, b = (x - y for x, y in zip(left, right, strict=True))
    radical = square_root(a * a + b * b)
    assert a and radical
    exceptional = ((b + radical) / a, (b - radical) / a)
    _, _, direct, quarter = frames[0]
    exchange_axis = add(start, scale(-1, end))
    reflected = add(incoming[1], scale(-2 * dot(incoming[1], exchange_axis) /
                                       dot(exchange_axis, exchange_axis), exchange_axis))
    for tau in exceptional:
        denominator = 1 + tau * tau
        terminal = add(scale((1 - tau * tau) / denominator, direct),
                       scale(2 * tau / denominator, quarter))
        assert abs(dot(terminal, cross(end, reflected))) == 1
        assert eliminates_acute_angles(start, end, incoming, tau, model), tau
    return exceptional


def transport_height_scan(start, end, incoming, exclusions, bound, model):
    transports = {
        Q(numerator, denominator)
        for numerator in range(-bound, bound + 1)
        for denominator in range(1, bound + 1)
    }
    survivors = []
    for value in sorted(transports):
        for prime, banned in exclusions.items():
            residue = "infinity"
            if value.denominator % prime:
                residue = value.numerator * pow(value.denominator, -1, prime) % prime
            if residue in banned:
                break
        else:
            survivors.append(value)
    unresolved = [value for value in survivors
                  if not eliminates_acute_angles(start, end, incoming, value, model)]
    return len(transports), len(survivors), unresolved


if __name__ == "__main__":
    model = run_path(str(Path(__file__).with_name("waist-four-four-equal-first-elimination.py")))
    exact = model["exact"]
    bound = int(argv[1]) if len(argv) > 1 else 128
    for original_first, mounting in product((Q(3, 14), Q(1, 3)), (-1, 1)):
        start, end, incoming = model["geometry"](original_first, mounting, exact)
        exclusions = {}
        for prime in (19, 23, 31, 43, 67):
            excluded = excluded_transports(start, end, incoming, prime, exact)
            exclusions[prime] = set(excluded)
            print(f"{original_first}, {mounting:+d}, mod {prime}: "
                  f"{len(excluded)}/{prime+1} excluded {excluded}")
        for prime in (19, 23, 31, 43, 59):
            general = excluded_transports(start, end, incoming, prime, exact, common_middle=False)
            if general:
                print(f"{original_first}, {mounting:+d}, arbitrary phase ratio mod {prime}: "
                      f"excluded {general}")
        if bound:
            total, survivors, unresolved = transport_height_scan(
                start, end, incoming, exclusions, bound, model)
            if bound == 128:
                expected = {(Q(3,14),-1): 822, (Q(3,14),1): 434,
                            (Q(1,3),-1): 618, (Q(1,3),1): 186}
                assert total == 20087 and survivors == expected[(original_first,mounting)]
                assert not unresolved, (original_first,mounting,unresolved)
            print(f"{original_first}, {mounting:+d}, transport height {bound}: {total} tested, "
                  f"{survivors} required exact elimination, unresolved {unresolved}", flush=True)
        exceptional = certify_exceptional_transports(start, end, incoming, model)
        print(f"{original_first}, {mounting:+d}, all exceptional transports "
              f"eliminated {tuple(map(str, exceptional))}", flush=True)
