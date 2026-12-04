"""Exact local sieve for fixed 3+6 reset, length phase, and signed Spin."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, prod
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
EXACT = run_path(str(HERE / "waist-independent-return.py"))
GEOMETRY = run_path(str(HERE / "waist-four-four-direct-scan.py"))["geometry"]
CASES = run_path(str(HERE / "waist-three-five-fixed-scan.py"))["CASES"]
CIRCLE = run_path(str(HERE / "waist-four-four-real-ratio-sieve.py"))["circle_residues"]
ADD, SCALE, DOT, CROSS = (EXACT[key] for key in ("add", "scale", "dot", "cross"))
SIGNS = (-1, 1)
INERT_PRIMES = (3, 7, 11, 19, 23, 31, 43, 47)
DEFAULT_MODULI = (8, *INERT_PRIMES)


def sine(cosine):
    square = 1 - cosine * cosine
    root = Q(isqrt(square.numerator), isqrt(square.denominator))
    assert root * root == square and root > 0
    return root


def dyadic_circle(modulus):
    """Reduce Pythagorean points through both primitive Cayley charts."""
    residues = set()
    chart = [(n, 1) for n in range(2 * modulus)]
    chart.extend((1, d) for d in range(0, 2 * modulus, 2))
    for n, d in chart:
        square_sum = d*d + n*n
        common = 2 if square_sum % 2 == 0 else 1
        inverse = pow(square_sum // common, -1, modulus)
        residues.add(((d*d-n*n) // common * inverse % modulus,
                      (2*n*d) // common * inverse % modulus))
    return sorted(residues)


def counts(start, end, incoming, target_path, target_cosines, modulus, *, fixed_chart_q=None):
    dyadic = modulus > 2 and (modulus & (modulus - 1)) == 0
    assert dyadic or (modulus % 4 == 3 and all(
        modulus % d for d in range(3, isqrt(modulus)+1, 2)
    ))

    def reduce(value):
        return value.numerator * pow(value.denominator, -1, modulus) % modulus

    def vector(values):
        return tuple(map(reduce, values))

    def complex_mul(left, right):
        a, b = left
        c, d = right
        return (a * c - b * d) % modulus, (a * d + b * c) % modulus

    def phase(edges):
        value = (1, 0)
        for cosine, signed_sine in edges:
            value = complex_mul(value, (cosine, signed_sine))
        return value

    def quaternion_mul(left, right):
        a, *u = left
        b, *v = right
        return (a * b - DOT(u, v),
                *ADD(ADD(SCALE(a, v), SCALE(b, u)), CROSS(u, v)))

    def joint_numerator(edges, axes):
        real, imag = (1, 0, 0, 0), (0, 0, 0, 0)
        for (cosine, signed_sine), axis in zip(edges, axes, strict=True):
            factor_real = (1 + cosine, *SCALE(signed_sine, axis))
            factor_imag = (-signed_sine, *SCALE(cosine - 1, axis))
            real, imag = (
                tuple(x % modulus for x in ADD(quaternion_mul(factor_real, real),
                                               SCALE(-1, quaternion_mul(factor_imag, imag)))),
                tuple(x % modulus for x in ADD(quaternion_mul(factor_real, imag),
                                               quaternion_mul(factor_imag, real))),
            )
        return (*real, *imag)

    target_sines = tuple(map(sine, target_cosines))
    target_edges = tuple((reduce(c), reduce(s))
                         for c, s in zip(target_cosines, target_sines, strict=True))
    target_axes = tuple(vector(SCALE(1 / s, CROSS(x, y))) for s, x, y in
                        zip(target_sines, target_path[:-1], target_path[1:], strict=True))
    target_reset = reduce(prod(target_cosines))
    target_phase = phase(target_edges)
    target_joint = tuple(8 * x % modulus for x in joint_numerator(target_edges, target_axes))
    terminal_tangent = EXACT["transport"](target_path, incoming)
    a, d, u, p = map(vector, (start, end, incoming, terminal_tangent))
    terminal_normal = CROSS(d, p)
    departure = CROSS(a, u)
    controls = (dyadic_circle(modulus) if dyadic else
                [(c % modulus, s) for c, s in CIRCLE(modulus)])
    projections = defaultdict(list)
    for (ell, q), (M, N) in product(controls, repeat=2):
        projections[q*M % modulus, q*N % modulus, ell].append((q, M, N))

    vertex_signs = tuple(product(SIGNS, repeat=2)) if fixed_chart_q is None else ((-1, 1),)
    sine_signs = tuple(product(SIGNS, repeat=5)) if fixed_chart_q is None else ((-1, 1, -1, 1, 1),)
    reset_pairs, phase_pairs, joint_pairs = set(), set(), set()
    for outer_first, outer_last in product(controls, repeat=2):
        ca, sa = outer_first
        cb, sb = outer_last
        outer_pair = outer_first, outer_last
        y = ADD(SCALE(ca, a), SCALE(sa, departure))
        t = ADD(SCALE(-sa, a), SCALE(ca, departure))
        middle_departure = CROSS(y, t)
        w = ADD(SCALE(cb, d), SCALE(-sb, p))
        last_middle_axis = CROSS(w, terminal_normal)
        for cc, sc in controls:
            v = ADD(SCALE(cc, y), SCALE(sc, middle_departure))
            tangent = ADD(SCALE(-sc, y), SCALE(cc, middle_departure))
            m = DOT(tangent, w) % modulus
            n = DOT(tangent, terminal_normal) % modulus
            ell = DOT(tangent, last_middle_axis) % modulus
            for q, M, N in projections.get((m, n, ell), ()):
                f = ADD(SCALE(M, w), SCALE(N, terminal_normal))
                if (ca * cb * cc * M * DOT(v, f) - target_reset) % modulus:
                    continue
                reset_pairs.add(outer_pair)
                z = CROSS(tangent, ADD(SCALE(-N, w), SCALE(M, terminal_normal)))
                vz, tz = DOT(v, z) % modulus, DOT(t, z) % modulus
                for ez, ef in vertex_signs:
                    cosines = ca, cc, ez * vz, -ez * ef * ell, ef * M, cb
                    for ha, hc, hz, hf, hb in sine_signs:
                        sines = ha * sa, hc * sc, hz * ez * tz, q, -hf * ef * N, hb * sb
                        edges = tuple(zip(cosines, sines, strict=True))
                        if phase(edges) != target_phase:
                            continue
                        phase_pairs.add(outer_pair)
                        axes = (
                            SCALE(-ha, u), SCALE(-hc, t), SCALE(hz, CROSS(v, t)),
                            SCALE(ez * ef, CROSS(z, tangent)),
                            SCALE(hf, last_middle_axis), SCALE(hb, terminal_normal),
                        )
                        if joint_numerator(edges, axes) == target_joint:
                            joint_pairs.add(outer_pair)
                            if fixed_chart_q is not None:
                                fixed_chart_q.add(q)
    return tuple(map(len, (reset_pairs, phase_pairs, joint_pairs)))


def check_noncancellation_at_49():
    """Check a noncollision class of the variable short-first target."""
    modulus = 49
    start, end, (three, one) = GEOMETRY(Q(3, 14), -1, EXACT["core"])
    path, cosines = EXACT["return_path"](start, end, one, Q(615, 748), -1, Q(4, 5))
    terminal = EXACT["transport"](path, three)

    def residue(value):
        return value.numerator * pow(value.denominator, -1, modulus) % modulus

    a, d, u, p = (tuple(map(residue, point)) for point in (start, end, three, terminal))
    reset = residue(prod(cosines))
    assert (a, d, u, p, reset) == ((12, 0, 47), (21, 0, 48), (47, 0, 37), (1, 42, 21), 28)
    ca, sa = 30, 40
    cb, sb = 35, 48
    departure = CROSS(a, u)
    y = ADD(SCALE(ca, a), SCALE(sa, departure))
    t = ADD(SCALE(-sa, a), SCALE(ca, departure))
    b = CROSS(y, t)
    w = ADD(SCALE(cb, d), SCALE(-sb, p))
    h = CROSS(d, p)
    for sign in SIGNS:
        assert any((x-sign*z) % 7 for x, z in zip(w, y, strict=True))
        assert any((x-sign*z) % 7 for x, z in zip(h, t, strict=True))
    circle = [(x, z) for x, z in product(range(modulus), repeat=2)
              if (x*x+z*z-1) % modulus == 0]
    assert len(circle) == 56 and (ca, sa) in circle and (cb, sb) in circle
    directions = defaultdict(list)
    for (ell, q), (M, N) in product(circle, repeat=2):
        directions[q*M % modulus, q*N % modulus, ell].append((M, N))
    examined = 0
    for c, s in circle:
        v = ADD(SCALE(c, y), SCALE(s, b))
        tangent = ADD(SCALE(-s, y), SCALE(c, b))
        key = tuple(DOT(tangent, direction) % modulus for direction in (w, h, CROSS(w, h)))
        for M, N in directions.get(key, ()):
            f = ADD(SCALE(M, w), SCALE(N, h))
            examined += 1
            assert (ca*cb*c*M*DOT(v, f)-reset) % modulus
    assert examined
    print(f"Noncollision class modulo 49: all {examined} compatible directions fail reset.")


def main():
    moduli = tuple(map(int, sys.argv[1:])) or DEFAULT_MODULI
    expected_mod8 = {(c, s) for c, s in product(range(8), repeat=2)
                     if (c*c+s*s-1) % 16 == 0}
    assert set(dyadic_circle(8)) == expected_mod8
    sizes = tuple(len(dyadic_circle(m)) if m % 2 == 0 else m+1 for m in moduli)
    coprime = all(gcd(a, b) == 1 for a, b in combinations(moduli, 2))
    for order, mounting, angle, sign, end_cosine in CASES:
        start, end, (three, one) = GEOMETRY(order, mounting, EXACT["core"])
        for original, outgoing, incoming, first, orientation, cosine in (
            (True, three, one, Q(35, 86), 1, Q(2784, 3145)),
            (False, one, three, angle, sign, end_cosine),
        ):
            path, cosines = EXACT["return_path"](start, end, outgoing, first,
                                                 orientation, cosine)
            assert prod(cosines) > Q(1, 64)
            observed = tuple(counts(start, end, incoming, path, cosines, modulus)
                             for modulus in moduli)
            fractions = tuple(Q(readings[2], size**2)
                              for size, readings in zip(sizes, observed, strict=True))
            if coprime:
                fraction = prod(fractions)
                if moduli == INERT_PRIMES:
                    assert fraction < Q(53, 100000)
                if moduli == DEFAULT_MODULI:
                    expected = 64 if original else 16
                    assert observed[0] == (expected, expected, expected)
                    assert fraction < Q(14, 100000)
                result = f"joint CRT fraction {fraction}"
            else:
                result = "joint fractions " + ", ".join(map(str, fractions))
            print(f"{order}, {mounting:+d}, original={original}: {observed}; {result}",
                  flush=True)
    check_noncancellation_at_49()
    start, end, (three, one) = GEOMETRY(Q(3,14), -1, EXACT["core"])
    path, cosines = EXACT["return_path"](start, end, one, Q(615,748), -1, Q(4,5))
    terminal = EXACT["transport"](path, three)
    normal = CROSS(end, terminal)
    departure = CROSS(start, three)
    assert DOT(start, normal) < -Q(1,4) and DOT(departure, normal) > Q(1,4)
    assert DOT(three, normal) < -Q(1,4) and prod(cosines) > Q(1,64)
    print("The fixed signed chart has the exact real overlap bounds for the fifth-edge sign obstruction.")
    for prime, expected in (
        (31, {2, 4, 10, 13, 18, 20, 21, 24, 27, 29}),
        (43, {2, 3, 7, 8, 9, 13, 17, 18, 20, 25, 26, 30, 34, 35, 36, 40, 41}),
    ):
        if prime not in moduli:
            continue
        observed = set()
        counts(start, end, three, path, cosines, prime, fixed_chart_q=observed)
        assert observed == expected
        print(f"Fixed signed chart at {prime}: allowed middle sine residues {sorted(observed)}.", flush=True)


if __name__ == "__main__":
    main()
