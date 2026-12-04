"""Find and verify a nonsingular p-adic fixed-transport synchronization."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


def certify_real_signs(model, frames, start, end, tau):
    """Check signs throughout the previously certified real solution box."""
    ctx.prec = 128
    add, scale, dot, cross = (model[name] for name in ("add", "scale", "dot", "cross"))
    cosine, sine = model["exact"]["cosine_sine"](tau)

    def interval_vector(vector):
        return tuple(arb(x.numerator) / x.denominator for x in vector)

    def sign(value):
        assert not value.contains(0)
        return 1 if value > 0 else -1

    origin, target = map(interval_vector, (start, end))
    centers = "-1.1032560440343217", "-1.2977189773814153"
    for center, (incoming, departure, direct, quarter) in zip(centers, frames, strict=True):
        terminal = interval_vector(add(scale(cosine, direct), scale(sine, quarter)))
        incoming, departure = map(interval_vector, (incoming, departure))
        # Same decimal centers as waist-four-four-real.py. Enlarge the radius
        # to cover the rounded centers and radius used by its Arb contraction.
        angle = arb(center, "1.0001e-8")
        c, s = angle.cos(), angle.sin()
        first = add(scale(c, origin), scale(s, departure))
        tangent = add(scale(-s, origin), scale(c, departure))
        m, n = dot(tangent, target), dot(tangent, terminal)
        q = sign(m) * (m*m + n*n).sqrt()
        last = add(scale(m/q, target), scale(n/q, terminal))
        last_tangent = add(scale(-n/q, target), scale(m/q, terminal))
        middle = cross(tangent, last_tangent)
        middle_sign = sign(dot(first, middle))
        middle = scale(middle_sign, middle)
        points = origin, first, middle, last, target
        axes = incoming, tangent, last_tangent, cross(target, terminal)
        yield middle_sign, tuple(sign(dot(cross(x, y), axis))
                                 for x, y, axis in zip(points[:-1], points[1:], axes, strict=True))


def arm_reader(model, frame, start, end, tau, prime, precision):
    add, scale, dot, cross = (model[name] for name in ("add", "scale", "dot", "cross"))
    modulus = prime**precision

    def scalar(value):
        return value.numerator * pow(value.denominator, -1, modulus) % modulus

    def vector(values):
        return tuple(scalar(value) for value in values)

    def circle(value):
        inverse = pow(1 + value * value, -1, modulus)
        return (1 - value * value) * inverse % modulus, 2 * value * inverse % modulus

    def linear(cosine, sine, first, second):
        return tuple(value % modulus for value in add(scale(cosine, first), scale(sine, second)))

    def quat_product(left, right):
        a, u = left
        b, v = right
        return ((a*b - dot(u, v)) % modulus,
                tuple(value % modulus
                      for value in add(add(scale(a, v), scale(b, u)), cross(u, v))))

    incoming, departure, direct, quarter = map(vector, frame)
    origin, target = map(vector, (start, end))
    terminal = linear(*circle(scalar(tau)), direct, quarter)
    normal = cross(target, terminal)

    def geometry(control):
        c, s = circle(control)
        first = linear(c, s, origin, departure)
        tangent = linear(-s, c, origin, departure)
        m = dot(tangent, target) % modulus
        n = dot(tangent, terminal) % modulus
        return first, tangent, m, n, (m*m + n*n) % modulus

    def read(control, q_residue, middle_sign, signs):
        first, tangent, m, n, squared = geometry(control)
        if not q_residue or (squared - q_residue*q_residue) % prime:
            return
        q = q_residue
        if precision == 2:
            q += prime * ((squared - q*q)//prime * pow(2*q, -1, prime) % prime)
        assert (q*q - squared) % modulus == 0
        inverse = pow(q, -1, modulus)
        last = linear(m*inverse, n*inverse, target, terminal)
        last_tangent = linear(-n*inverse, m*inverse, target, terminal)
        middle = scale(middle_sign, cross(tangent, last_tangent))
        points = origin, first, middle, last, target
        axes = incoming, tangent, last_tangent, normal
        reset, real, imag = 1, 1, 0
        spin = 1, (0, 0, 0)
        for x, y, axis, sign in zip(points[:-1], points[1:], axes, signs, strict=True):
            cosine = dot(x, y) % modulus
            if cosine % prime in (0, 1, prime - 1):
                return
            direction = tuple(value % modulus for value in cross(x, y))
            sine = sign * dot(direction, axis) % modulus
            assert (cosine*cosine + sine*sine - 1) % modulus == 0
            reset = reset * cosine % modulus
            scalar_part = 1 + cosine
            real, imag = ((real * scalar_part - imag * sine) % modulus,
                          (real * sine + imag * scalar_part) % modulus)
            spin = quat_product((scalar_part, direction), spin)
        spin_scalar, spin_vector = spin
        norm = (real*real + imag*imag) % modulus
        assert norm % prime and (spin_scalar**2 + dot(spin_vector, spin_vector) - norm) % modulus == 0
        conjugate = spin_scalar, scale(-1, spin_vector)
        transported_start = quat_product(quat_product(spin, (0, origin)), conjugate)[1]
        assert transported_start == tuple(norm * value % modulus for value in target)
        transported = quat_product(quat_product(spin, (0, incoming)), conjugate)[1]
        direction_sign = dot(transported, terminal) * pow(norm, -1, modulus) % modulus
        assert direction_sign in (1, modulus - 1)
        assert transported == tuple(direction_sign * norm * value % modulus for value in terminal)
        if direction_sign != 1:
            return
        normalized = tuple(value * component * pow(norm, -1, modulus) % modulus
                           for value in (spin_scalar, *spin_vector) for component in (real, -imag))
        return reset, real, imag, normalized

    return read


def witness(prime):
    here = Path(__file__).resolve().parent
    model = run_path(str(here/"waist-four-four-equal-first-elimination.py"))
    previous = run_path(str(here/"waist-four-four-real-ratio-sieve.py"))
    start, end, lines = model["geometry"](Q(1, 3), -1, model["exact"])
    frames = previous["terminal_frames"](start, end, lines, model["exact"])
    tau = Q(1, 1000)
    real_signs = tuple(certify_real_signs(model, frames, start, end, tau))
    assert real_signs == ((-1, (1, -1, -1, -1)), (-1, (1, -1, -1, 1)))
    readings = [[arm_reader(model, frame, start, end, tau, prime, precision) for frame in frames]
                for precision in (1, 2)]
    patterns = list(product(range(1, prime), (-1, 1), product((-1, 1), repeat=4)))

    def matching_states(read, required_signs):
        states = {}
        for angle, pattern in product(range(prime), patterns):
            if required_signs is not None and pattern[1:] != required_signs:
                continue
            state = read(angle, *pattern)
            if state is not None:
                states.setdefault((state[0], state[-1]), []).append((angle, *pattern))
        return states

    first, second = (matching_states(read, signs) for read, signs in zip(readings[0], real_signs, strict=True))
    for key in sorted(first.keys() & second.keys()):
        for left, right in product(first[key], second[key]):
            t, s = left[0], right[0]

            def equations(t, s):
                first_arm = readings[1][0](t, *left[1:])
                second_arm = readings[1][1](s, *right[1:])
                left_reset, left_real, left_imag, _ = first_arm
                right_reset, right_real, right_imag, _ = second_arm
                return ((left_reset - right_reset) % prime**2,
                        (left_imag*right_real - left_real*right_imag) % prime**2)

            origin, along_t, along_s = equations(t, s), equations(t + prime, s), equations(t, s + prime)
            assert all(value % prime == 0 for data in (origin, along_t, along_s) for value in data)
            dt = tuple((change - base)//prime % prime for change, base in zip(along_t, origin, strict=True))
            ds = tuple((change - base)//prime % prime for change, base in zip(along_s, origin, strict=True))
            determinant = (dt[0]*ds[1] - dt[1]*ds[0]) % prime
            if determinant:
                lifts = [(x, y) for x, y in product(range(prime), repeat=2)
                         if equations(t + prime*x, s + prime*y) == (0, 0)]
                assert len(lifts) == 1
                x, y = lifts[0]
                lifted = (t + prime*x, s + prime*y)
                signed = [read(value, *pattern[1:])[-1]
                          for read, value, pattern in zip(readings[1], lifted, (left, right), strict=True)]
                assert signed[0] == signed[1]
                return left, right, dt, ds, determinant, lifted


if __name__ == "__main__":
    expected = {
        23: ((18, 9, -1, (1, -1, -1, -1)), (10, 11, -1, (1, -1, -1, 1)),
             (19, 9), (1, 21), 22, (340, 470)),
        31: ((20, 20, -1, (1, -1, -1, -1)), (21, 27, -1, (1, -1, -1, 1)),
             (15, 30), (20, 6), 17, (702, 548)),
    }
    for prime, certificate in expected.items():
        result = witness(prime)
        assert result == certificate, (prime, result)
        print(prime, result, flush=True)
