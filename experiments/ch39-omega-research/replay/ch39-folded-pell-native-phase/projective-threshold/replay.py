"""Replay the fixed Pell threshold and its arithmetic restrictions."""

from collections import Counter, deque
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product, zip_longest
import json
from math import gcd, isqrt, prod
from pathlib import Path


AXES = range(4)
SEED = (2, 1, 1, -2)
BELL = ((1, 1, 1, -1), (1, -1, -1, -1), (1, -1, -1, -1), (-1, -1, -1, 1))
PRIMES = (5, 13, 29, 31)
PHASE_MODEL_SHA256 = "1e1b64fafb081f4f6103dc4b7107d801987ef81877e1703ca4e1f0e618636ad5"
QUADRATIC_INPUTS_SHA256 = "d2bf7d25bddf8584d0357246ec57d20db348d998c9be6eafae5ff011c282371f"
HEIGHT_CAP = 10**16
VALUATION_CAPS = {3: 2, 7: 1, 19: 1}
COEFFICIENT_BASIS = (
    (-1096110447654234, -1446890528507977, 1900490579439453),
    (1474193728450505, -2313421647819805, 906423883545704),
    (5524361914556662, -1970660612514873, -2048576063861592),
)
QUADRATIC_PRIMES = (5, 31, 79, 239, 419, 773, 4831, 6911, 9835393,
                    329146109, 692951621, 1321457251, 153671991206141)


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


def polynomial_step(state, gate, retention=(0, 1), terms=None):
    conjugate = tuple(
        tuple(
            add(*(scale(state[k][l], gate[i][k] * gate[j][l])
                  for k, l in product(AXES, repeat=2)))
            for j in AXES
        ) for i in AXES
    )
    pinch = tuple(tuple(entry if i == j else multiply(entry, retention)
                        for j, entry in enumerate(row)) for i, row in enumerate(conjugate))
    return tuple(tuple(add(*(multiply(pinch[i][k], pinch[k][j]) for k in AXES))[:terms]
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
    seen = set()
    residue = start % prime
    while residue not in seen:
        orbit.append(residue)
        seen.add(residue)
        residue = residue**2 % prime
    return orbit


def prime_replay(prime, first, row_squares):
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


def row_key(matrix):
    return frozenset(min(row, tuple(-entry for entry in row)) for row in matrix)


def endpoint_coefficients(word, sign, central, gates):
    # The integer projective recurrence in eta = 1 - c, truncated after eta^2.
    state = tuple(tuple((x,) for x in row) for row in outer(SEED))
    for address in word:
        state = polynomial_step(state, gates[address], retention=(1, -1), terms=3)
    t = add(*(state[i][i] for i in AXES))
    n = add(*(scale(state[i][j], BELL[j][i]) for i, j in product(AXES, repeat=2)))
    n = (*scale(n, sign), 0, 0)
    t = (*t, 0, 0)
    coeffs = []
    for degree in range(3):
        residual = n[degree] - sum(coeffs[j] * t[degree - j] for j in range(degree))
        coeffs.append(Fraction(residual, t[0]))

    depth = len(word)
    imbalance = depth - 3 * central
    factor = 160**(2**depth - 1)
    assert t[0] == 10 * factor
    assert coeffs[0] == Fraction(14, 5)
    assert coeffs[1] == Fraction(12, 125) * imbalance
    assert 5 * n[0] == 14 * t[0]
    if imbalance:
        assert 5 * n[1] - 14 * t[1] == 24 * (factor // 5) * imbalance
    else:
        quadratic = 300 * central - 3871
        assert coeffs[2] == Fraction(quadratic, 6250)
        assert 5 * n[1] == 14 * t[1]
        assert 5 * n[2] - 14 * t[2] == (factor // 125) * quadratic != 0
    return list(map(str, coeffs))


def load_phase_model(gates):
    path = Path(__file__).resolve().parents[1] / "phase-envelope" / "model.json"
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == PHASE_MODEL_SHA256
    model = json.loads(raw)
    assert tuple(model["seed_vector"]) == SEED
    assert tuple(map(tuple, model["bell"])) == BELL
    assert tuple(tuple(map(tuple, gate)) for gate in model["gates_twice"]) == gates
    return model


def endpoint_replay(gates, model, source_commit, source_hashes):
    frames = tuple(tuple(map(tuple, frame)) for frame in model["frames_twice"])
    rows = {row_key(tuple(zip(*frame))): row for row, frame in enumerate(frames)}
    assert len(rows) == 3

    # Products are encoded as 2U, with the 64 successors in address order.
    identity = frames[0]
    edges = {}

    def successors(current):
        matrices = tuple(matmul(gate, current) for gate in gates)
        assert all(x % 2 == 0 for matrix in matrices for row in matrix for x in row)
        edges[current] = tuple(tuple(tuple(x // 2 for x in row) for row in matrix)
                               for matrix in matrices)
        return edges[current]

    products = closure((identity,), successors)
    assert len(products) == 576
    row_by_product = {matrix: rows[row_key(matrix)] for matrix in products}
    endpoint_rows, matching, rays, numerators = Counter(), {}, set(), set()
    for matrix in products:
        doubled_ray = tuple(dot(row, SEED) for row in matrix)
        assert all(x % 2 == 0 for x in doubled_ray)
        ray = tuple(x // 2 for x in doubled_ray)
        assert dot(ray, ray) == 10
        rays.add(ray)
        numerator = sum(x * dot(row, ray) for x, row in zip(ray, BELL))
        numerators.add(numerator)
        if abs(numerator) == 28:
            sign = numerator // 28
            row = row_by_product[matrix]
            assert row in (0, 1)
            assert matmul(matmul(tuple(zip(*matrix)), BELL), matrix) == tuple(
                tuple(4 * sign * x for x in row) for row in BELL
            )
            endpoint_rows[sign, row] += 1
            matching[matrix] = sign
    assert len(rays) == 144
    assert numerators == {-28, -18, -16, -14, -4, -2, 0, 2, 4, 14, 16, 18, 28}
    assert {abs(n - 28*s) for n in numerators for s in (-1, 1) if n != 28*s} == {
        56, 46, 44, 42, 32, 30, 28, 26, 24, 14, 12, 10
    }
    assert endpoint_rows == {(sign, row): 4 for sign in (-1, 1) for row in (0, 1)}

    # Keep the original first BFS representative of each context.
    initial = (identity, 0, 0, -1)
    seen = {initial}
    pending = deque([(*initial, ())])
    examples = {}
    cases = Counter()
    while pending:
        current, depth, central, row, word = pending.popleft()
        if depth and current in matching:
            sign = matching[current]
            key = depth, central, row, sign
            if key not in examples:
                examples[key] = {"word": list(word),
                                 "coefficients": endpoint_coefficients(word, sign, central, gates)}
            cases["balanced_side" if depth == 3 * central else "unbalanced"] += 1
        if depth == 6:
            continue
        for address, successor in enumerate(edges[current]):
            next_row = row_by_product[successor]
            key = successor, depth + 1, central + (next_row == 2), next_row
            if key not in seen:
                seen.add(key)
                pending.append((*key, word + (address,)))

    return {
        "source_commit": source_commit, "source_hashes": source_hashes,
        "states": len(seen), "product_orbit": len(products),
        "matching_endpoint_rows": [[sign, row, count]
                                   for (sign, row), count in sorted(endpoint_rows.items())],
        "matching_by_case": dict(cases),
        "samples": [dict(depth=d, central=m, terminal_row=row, sign=s, **sample)
                    for (d, m, row, s), sample in sorted(examples.items())],
    }


def columns_of_adjugate(rows):
    def cross(left, right):
        x, y, z = left
        u, v, w = right
        return y*w - z*v, z*u - x*w, x*v - y*u

    a, b, c = rows
    return cross(b, c), cross(c, a), cross(a, b)


def has_quadratic_root(coefficients, lower, upper):
    a, b, d = coefficients
    discriminant = b*b - 4*a*d
    if discriminant <= 0 or isqrt(discriminant)**2 == discriminant:
        return False
    left, right = (evaluate((d, b, a), x) for x in (lower, upper))
    return left*right < 0 or (left > 0 and right > 0 and lower < Fraction(-b, 2*a) < upper)


def enumerate_quadratics(lower, upper):
    midpoint = (lower + upper) / 2
    scale = round(1 / (upper - lower))
    r2, r1 = round(scale * midpoint**2), round(scale * midpoint)
    rows = tuple((a, b, r2*a + r1*b + scale*d) for a, b, d in COEFFICIENT_BASIS)
    coefficient_adjugate = columns_of_adjugate(COEFFICIENT_BASIS)
    assert abs(dot(COEFFICIENT_BASIS[0], coefficient_adjugate[0])) == 1
    adjugate = columns_of_adjugate(rows)
    determinant = abs(dot(rows[0], adjugate[0]))
    assert determinant == scale
    third_bound = 1 + scale * (upper - lower) * (upper + midpoint + 1) / 2
    bounds = tuple(int(HEIGHT_CAP * (abs(x) + abs(y) + third_bound*abs(z)) / determinant)
                   for x, y, z in adjugate)

    candidates = []
    for coordinates in product(*(range(-bound, bound + 1) for bound in bounds)):
        coefficients = tuple(dot(coordinates, column) for column in zip(*COEFFICIENT_BASIS))
        a, b, d = coefficients
        height = max(a, abs(b), abs(d))
        if (a > 0 and height <= HEIGHT_CAP and gcd(gcd(a, b), d) == 1
                and has_quadratic_root(coefficients, lower, upper)):
            candidates.append((height, coefficients, coordinates))
    return bounds, sorted(candidates)


def trial_prime(prime):
    return prime >= 2 and all(prime % k for k in range(2, isqrt(prime) + 1))


def check_excluding_prime(prime):
    assert prime % 2 and prime not in VALUATION_CAPS
    if prime == 153671991206141:
        factor = 9838155647
        assert trial_prime(factor) and factor**2 > prime and (prime - 1) % factor == 0
        assert pow(2, prime - 1, prime) == 1
        assert gcd(pow(2, (prime - 1)//factor, prime) - 1, prime) == 1
    else:
        assert trial_prime(prime)

    target = -19 * pow(9, -1, prime) % prime
    starts = (16, 81)
    if prime == 153671991206141:
        assert prime % 8 != 1 and (prime - 1) % 5 == 0
        exponent = (prime - 1)//5
        assert pow(target, exponent, prime) == 1
        assert all(pow(base, exponent, prime) != 1 for base in starts)
        return "projection to order five"
    if prime == 9835393:
        assert (prime - 1) % 256 == 128
        for base, exponent in zip(starts, (1229424, 409808)):
            assert pow(base, 128, prime) != 1
            assert pow(base, exponent, prime) == 1 and pow(target, exponent, prime) != 1
        return "subgroup membership"
    if prime % 8 != 1 and pow(target, (prime - 1)//gcd(4, prime - 1), prime) != 1:
        return "fourth powers"

    forbidden = {prime - 1, target, pow(target, -1, prime)}
    assert all(forbidden.isdisjoint(squaring_orbit(start, prime)) for start in starts)
    return "full squaring orbits"


def valuation(value, prime):
    assert value
    count = 0
    while value % prime == 0:
        value //= prime
        count += 1
    return count


def check_valuation_caps(first, actions, signs):
    receipts = {}
    for prime, bound in VALUATION_CAPS.items():
        modulus = prime**(bound + 1)

        def project(state):
            assert sum(state) % prime
            unit = next(x for x in state if x % prime)
            inverse = pow(unit, -1, modulus)
            return tuple(x * inverse % modulus for x in state)

        def successors(state):
            return (project(tuple(dot(row, state)**2 % modulus for row in action))
                    for action in actions)

        seen = closure((project(state) for state in first), successors)
        maxima = [max(valuation((5*dot(signs, state) + sign*14*sum(state)) % modulus, prime)
                      for state in seen) for sign in (-1, 1)]
        assert maxima == [bound, bound]
        receipts[prime] = {"modulus": modulus, "states": len(seen), "signed_maxima": maxima}
    return receipts


def quadratic_replay(vectors, first, gates, row_squares, source_commit, source_hashes):
    directory = Path(__file__).resolve().parent
    raw_inputs = (directory / "quadratic-inputs.json").read_bytes()
    assert sha256(raw_inputs).hexdigest() == QUADRATIC_INPUTS_SHA256
    inputs = json.loads(raw_inputs)
    bands = inputs["band_receipt_extracts"]
    earlier, later = bands["r576"], bands["r577"]
    assert earlier["retention_c_closed"] == later["retention_c_closed"]
    assert earlier["eta_closed"] == later["eta_closed"]
    lower, upper = map(Fraction, earlier["retention_c_closed"])
    assert 0 < lower < upper < 1
    assert (1 - upper, 1 - lower) == tuple(map(Fraction, earlier["eta_closed"]))

    assert source_commit == "33b070763fe518b562f133e8d4abe9b2ea54f734"
    lean_names = ("Klein64NineMatrixSquare", "PellLaboratoryTransport", "PellLaboratoryBellGap")
    lean_hashes = {name: source_hashes[f"SheetBeat/{name}.lean"] for name in lean_names}

    signs = tuple(BELL[i][i] for i in AXES)
    assert signs == (1, -1, -1, 1)
    pairs = set(combinations(AXES, 2))
    same = {pair for pair in pairs if signs[pair[0]] == signs[pair[1]]}
    split = pairs - same
    dense = {tuple(i for i in AXES if abs(v[i]) == 4) for v in vectors if all(v)}
    sparse = {tuple(i for i in AXES if v[i]) for v in vectors if not all(v)}
    assert dense == pairs and sparse == same
    permutations = {tuple(next(i for i in AXES if row[i]) for row in gate)
                    for gate in gates if any(abs(x) == 2 for x in gate[0])}
    assert len(permutations) == 8
    for placements, expected in ((same, split), (split, pairs), (pairs, pairs)):
        assert {tuple(i for i in AXES if perm[i] in pair)
                for perm in permutations for pair in placements} == expected

    off_diagonal = tuple(tuple(BELL[i][j] if i != j else 0 for j in AXES) for i in AXES)
    square = matmul(off_diagonal, off_diagonal)
    fourth = matmul(square, square)
    assert trace(square) == 12
    assert all(fourth[i][j] - 6*square[i][j] + 5*(i == j) == 0 for i, j in product(AXES, repeat=2))
    conjugate_limit = Fraction(7, 25)
    assert 3 * conjugate_limit**2 < 1 and 5 < Fraction(9, 4)**2
    bound = (6*conjugate_limit + Fraction(9, 4)*3*conjugate_limit**2) / (1 + 3*conjugate_limit**2)
    assert bound == Fraction(5523, 3088) < Fraction(9, 5)

    valuations = check_valuation_caps(first, set(row_squares), signs)
    primes = {p: check_excluding_prime(p) for p in QUADRATIC_PRIMES}
    bounds, candidates = enumerate_quadratics(lower, upper)
    assert len(candidates) == 20
    result = []
    for height, coefficients, coordinates in candidates:
        a, b, d = coefficients
        exclusions = [{"prime": p, "constant_valuation": valuation(d, p)}
                      for p, cap in VALUATION_CAPS.items() if d % p**(cap + 1) == 0]
        excluding_primes = [p for p in primes if d % p == 0]
        conjugate = (Fraction(-b, a) - upper, Fraction(-b, a) - lower)
        conjugate_excluded = -conjugate_limit <= conjugate[0] <= conjugate[1] <= conjugate_limit
        assert exclusions or excluding_primes or conjugate_excluded, coefficients
        result.append({"height": height, "coefficients": coefficients, "basis_coordinates": coordinates,
                       "valuation_exclusions": exclusions, "uniform_excluding_primes": excluding_primes,
                       "conjugate_excluded": conjugate_excluded})
    certificate = {"retention_closed": [str(lower), str(upper)], "height_cap_inclusive": HEIGHT_CAP,
                   "basis_coordinates_absolute_bounds": bounds, "pinned_model_sha256": PHASE_MODEL_SHA256,
                   "pinned_lean_sources_sha256": lean_hashes, "signed_valuation_closures": valuations,
                   "uniform_prime_checks": primes, "candidates": result}
    expected = (directory / "quadratic-certificate.json").read_bytes()
    assert sha256(expected).hexdigest() == inputs["r578_original"]["certificate"]["sha256"]
    assert (json.dumps(certificate, indent=2) + "\n").encode("utf-8") == expected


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
    row_squares = [tuple(tuple(x*x for x in row) for row in gate) for gate in gates]
    for prime in PRIMES:
        projective, raw = prime_replay(prime, first, row_squares)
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
    model = load_phase_model(gates)
    matched = endpoint_replay(gates, model, root["source_commit"], source_hashes)
    assert matched == originals["root_endpoint_congruences"]
    replay_bytes = (json.dumps(matched, indent=2, sort_keys=True) + "\n").encode()
    assert sha256(replay_bytes).hexdigest() == evidence["root_endpoint_congruences"]["sha256"]
    print("Endpoint replay matched all 576 products and the original depth-six Taylor evidence.")
    quadratic_replay(vectors, first, gates, row_squares, root["source_commit"], source_hashes)
    print("Quadratic replay matched the original R578 certificate byte for byte for all 20 candidates.")


if __name__ == "__main__":
    main()
