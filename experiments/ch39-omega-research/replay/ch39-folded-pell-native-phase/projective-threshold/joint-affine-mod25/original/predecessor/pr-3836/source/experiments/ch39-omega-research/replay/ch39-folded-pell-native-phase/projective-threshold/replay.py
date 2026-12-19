"""Replay the fixed Pell threshold and its four-prime restriction."""

from collections import Counter, deque
from fractions import Fraction
from hashlib import sha256
from itertools import product, zip_longest
import json
from math import gcd, isqrt, prod
from pathlib import Path


AXES = range(4)
SEED = (2, 1, 1, -2)
BELL = ((1, 1, 1, -1), (1, -1, -1, -1), (1, -1, -1, -1), (-1, -1, -1, 1))
PRIMES = (5, 13, 29, 31)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def matmul(left, right):
    columns = tuple(zip(*right))
    return tuple(tuple(dot(row, col) for col in columns) for row in left)


def trace(matrix):
    return sum(matrix[i][i] for i in AXES)


def outer(vector):
    return tuple(tuple(a * b for b in vector) for a in vector)


def quaternion(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g,
            a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)


def doubled_gates():
    rotors = tuple((1, *signs) for signs in product((1, -1), repeat=3))
    basis = tuple(tuple(int(i == j) for i in AXES) for j in AXES)
    for left, (s, i, j, k) in product(rotors, repeat=2):
        columns = []
        for unit in basis:
            r, x, y, z = quaternion(quaternion(left, unit), (s, -i, -j, -k))
            throat = (x, r, -z, y)
            assert all(entry % 2 == 0 for entry in throat)
            columns.append(tuple(entry // 2 for entry in throat))
        gate = tuple(zip(*columns))
        assert matmul(tuple(columns), gate) == tuple(
            tuple(4 * entry for entry in row) for row in basis
        )
        yield gate


def trim(coefficients):
    while len(coefficients) > 1 and coefficients[-1] == 0:
        coefficients.pop()
    return tuple(coefficients)


def add(*polynomials):
    return trim([sum(terms) for terms in zip_longest(*polynomials, fillvalue=0)])


def scale(poly, factor):
    return tuple(factor * coefficient for coefficient in poly) if factor else (0,)


def multiply(left, right):
    coefficients = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            coefficients[i + j] += a * b
    return trim(coefficients)


def evaluate(poly, c):
    value = 0
    for coefficient in reversed(poly):
        value = c * value + coefficient
    return value


def polynomial_step(state, gate):
    conjugate = tuple(
        tuple(
            add(*(scale(state[k][l], gate[i][k] * gate[j][l])
                  for k, l in product(AXES, repeat=2)))
            for j in AXES
        ) for i in AXES
    )
    pinch = tuple(tuple(entry if i == j else (0, *entry)
                        for j, entry in enumerate(row)) for i, row in enumerate(conjugate))
    return tuple(tuple(add(*(multiply(pinch[i][k], pinch[k][j]) for k in AXES))
                       for j in AXES) for i in AXES)


def square_step(state, gate, diagonal, off_diagonal):
    conjugate = matmul(matmul(gate, state), tuple(zip(*gate)))
    pinch = tuple(tuple(entry * (diagonal if i == j else off_diagonal)
                        for j, entry in enumerate(row)) for i, row in enumerate(conjugate))
    return matmul(pinch, pinch)


def closure(initial, successors):
    seen = set(initial)
    pending = deque(seen)
    while pending:
        for state in successors(pending.popleft()):
            if state not in seen:
                seen.add(state)
                pending.append(state)
    return seen


def squaring_orbit(start, prime):
    orbit = []
    residue = start % prime
    while residue not in orbit:
        orbit.append(residue)
        residue = residue**2 % prime
    return orbit


def prime_replay(prime, first, gates):
    row_squares = [tuple(tuple(x*x for x in row) for row in gate) for gate in gates]

    def successors(diagonal):
        return (tuple(dot(row, diagonal)**2 % prime for row in gate) for gate in row_squares)

    reachable = closure((tuple(x % prime for x in row) for row in first), successors)
    reader = tuple(BELL[i][i] for i in AXES)
    traces = {sum(row) % prime for row in reachable}
    thresholds = {(25 * dot(reader, row)**2 - 196 * sum(row)**2) % prime for row in reachable}
    assert 0 not in traces and 0 not in thresholds
    orbits = {str(start): squaring_orbit(start, prime) for start in (16, 81)}
    assert 196 * 171 % prime
    assert all((r + 1) * (9*r + 19) * (19*r + 9) % prime
               for orbit in orbits.values() for r in orbit)

    # The recurrence is homogeneous, so these are exactly the trace-one classes.
    classes = {tuple(x * pow(sum(row) % prime, -1, prime) % prime for x in row)
               for row in reachable}
    return (
        {"squaring_orbits": orbits, "nonempty_projective_states": len(classes),
         "transitions_verified": 64 * (1 + len(classes))},
        {"squaring_orbits": orbits, "raw_nonempty_states": len(reachable),
         "transitions_including_seed": 64 * (1 + len(reachable)),
         "trace_residues": sorted(traces), "threshold_polynomial_residues": sorted(thresholds)},
    )


def polynomial_replay(word, retentions, gates, native_gates):
    state = tuple(tuple((x,) for x in row) for row in outer(SEED))
    prefixes = []
    for address in word:
        state = polynomial_step(state, gates[address])
        prefixes.append(state)
    t = add(*(state[i][i] for i in AXES))
    n = add(*(scale(state[i][j], BELL[j][i]) for i, j in product(AXES, repeat=2)))
    signed = add(scale(n, 5), scale(t, -14)), add(scale(n, 5), scale(t, 14))
    threshold = multiply(*signed)
    assert threshold == add(scale(multiply(n, n), 25), scale(multiply(t, t), -196))
    if word:
        degree = 2**(len(word) + 1) - 2
        assert max(len(factor) - 1 for factor in signed) <= degree
        assert (len(t) - 1) % 2 == 0 and threshold[0] < 0
        bound = 10**(2**len(word)) * 16**(2**len(word) - 1)
        assert all(sum(x*x for x in factor) <= 1184 * bound**2 for factor in signed)
        assert sum(abs(x) for x in threshold) <= 9536 * 2**(24 * 2**len(word) - 20)
    else:
        assert (t, n, threshold) == ((10,), (28,), (0,))
    for c in retentions:
        physical = tuple(tuple(Fraction(x, 10) for x in row) for row in outer(SEED))
        for address, prefix in zip(word, prefixes):
            squared = square_step(physical, native_gates[address], 1, c)
            normalizer = trace(squared)
            evaluated = tuple(tuple(evaluate(poly, c) for poly in row) for row in prefix)
            evaluated_trace = trace(evaluated)
            assert normalizer > 0 and evaluated_trace > 0
            physical = tuple(tuple(x / normalizer for x in row) for row in squared)
            assert physical == tuple(tuple(x / evaluated_trace for x in row) for row in evaluated)
        score = trace(matmul(physical, BELL))
        assert score * evaluate(t, c) == evaluate(n, c)
        assert evaluate(threshold, c) == (25 * score**2 - 196) * evaluate(t, c)**2
    return signed, threshold


def rational_roots(poly):
    constant, linear, quadratic = (poly + (0, 0))[:3]
    if not quadratic:
        assert linear or constant
        return {Fraction(-constant, linear)} if linear else set()
    discriminant = linear**2 - 4 * quadratic * constant
    if discriminant < 0 or isqrt(discriminant)**2 != discriminant:
        return set()
    root = isqrt(discriminant)
    return {Fraction(-linear + sign * root, 2 * quadratic) for sign in (-1, 1)}


def main():
    if not __debug__:
        raise SystemExit("Run this replay with assertions enabled.")
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    gates = tuple(doubled_gates())
    gate_bytes = json.dumps(gates, separators=(",", ":")).encode()
    assert sha256(gate_bytes).hexdigest() == evidence.pop("address_ordered_doubled_gates_sha256")
    originals = {}
    for label, record in evidence.items():
        original = record["original"]
        assert sha256((json.dumps(original, indent=2) + "\n").encode()).hexdigest() == record["sha256"]
        originals[label] = original
    root = originals["root_polynomial"]
    algebraic = originals["r575_polynomial"]
    prior = originals["r575_four_primes"]
    audit = originals["r576_four_primes"]
    assert root["source_commit"] == algebraic["pin"] == prior["source_commit"] == audit["source_commit"]
    source_hashes = root["source_hashes"]
    assert source_hashes == prior["source_hashes"]
    assert all(source_hashes[f"{name}.lean"] == digest for name, digest in audit["source_sha256"].items())
    assert algebraic["source_sha256"] == root["source_hashes"]["SheetBeat/Klein64NineMatrixSquare.lean"]
    assert tuple(map(tuple, algebraic["reader"])) == tuple(map(tuple, audit["reader"])) == BELL
    assert tuple(audit["seed_vector"]) == SEED
    assert len(gates) == audit["gates_compared_address_by_address"] == 64
    monomial = sum(all(sorted(map(abs, row)) == [0, 0, 0, 2] for row in gate)
                   for gate in gates)
    hadamard = sum(all(abs(x) == 1 for row in gate for x in row) for gate in gates)
    assert (monomial, hadamard) == (algebraic["monomial_gates"], algebraic["hadamard_gates"]) == (32, 32)
    vectors = [tuple(dot(row, SEED) for row in gate) for gate in gates]
    signatures = Counter(",".join(map(str, sorted(map(abs, v)))) for v in vectors)
    assert signatures == prior["first_gate_absolute_signatures"] == audit["first_gate_absolute_signatures"]
    assert prod(PRIMES) == audit["prime_product"] == 58435
    first = [tuple(x**4 for x in v) for v in vectors]
    for prime in PRIMES:
        projective, raw = prime_replay(prime, first, gates)
        assert projective == prior["prime_certificates"][str(prime)]
        assert raw == audit["checks"][str(prime)]

    native_gates = tuple(tuple(tuple(Fraction(x, 2) for x in row) for row in gate) for gate in gates)
    single = [(g,) for g in range(64)]
    root_words = [()] + single + list(product((0, 2, 4, 11), repeat=2))
    root_words += [(0, 10, 2), (2, 2, 2), (4, 0, 12), (11, 16, 11), (0, 11, 16),
                   (63, 42, 31), (1, 2, 3), (4, 6, 8)]
    audit_words = single + [(0, 11), (11, 0), (2, 50, 1)]
    algebraic_words = single + list(product((0, 2, 4, 11, 16, 26), repeat=2))
    algebraic_words += [(0, 10, 2), (11, 16, 11), (63, 42, 31)]
    root_points = tuple(map(Fraction, ("0", "1/10", "9/10", "1")))
    assert list(map(str, root_points)) == root["retentions"]
    audit_points = (Fraction(0), Fraction(1), Fraction(163, 187), *(Fraction(1, p) for p in PRIMES))
    algebraic_points = tuple(map(Fraction, ("0", "1/10", "1/2", "9/10", "1")))
    assert {"words": len(audit_words), "retentions": list(map(str, audit_points))} == audit[
        "exact_rational_state_comparisons"
    ]
    assert len(algebraic_words) == algebraic["sample_words"] == 103
    assert len(algebraic_words) * len(algebraic_points) == algebraic["score_comparisons"]
    samples = {}
    for words, points in ((root_words, root_points), (audit_words, audit_points),
                          (algebraic_words, algebraic_points)):
        for word in words:
            samples.setdefault(word, set()).update(points)
    outputs = {word: polynomial_replay(word, sorted(points), gates, native_gates)
               for word, points in samples.items()}
    depths = {}
    for word in root_words:
        threshold = outputs[word][1]
        depth = depths.setdefault(str(len(word)), dict(count=0, max_degree=0, equality_at_full_retention=0))
        depth["count"] += 1
        depth["max_degree"] = max(depth["max_degree"], len(threshold) - 1)
        depth["equality_at_full_retention"] += sum(threshold) == 0
    assert depths == root["depth"] and len(root_words) == root["words"] == 89

    endpoints, interior = [], []
    for address in range(len(gates)):
        signed, threshold = outputs[(address,)]
        derivative = tuple(i * coefficient for i, coefficient in enumerate(threshold) if i)
        if not sum(threshold):
            endpoints.append({"address": address, "derivative": sum(derivative)})
        for c in sorted(rational_roots(signed[0]) | rational_roots(signed[1])):
            if 0 < c < 1:
                assert evaluate(threshold, c) == 0 and evaluate(derivative, c) != 0
                assert gcd(c.numerator, prod(PRIMES)) == 1
                interior.append({"address": address, "multiplicity": 1, "retention": str(c)})
    assert endpoints == algebraic["depth1_full_retention_hits"]
    assert interior == algebraic["depth1_rational_interior_hits"]
    print("Pell threshold replay matched the original polynomial and four-prime evidence.")


if __name__ == "__main__":
    main()
