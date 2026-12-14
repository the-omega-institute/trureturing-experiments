"""Replay the fixed Pell threshold and its arithmetic restrictions."""

from collections import Counter, deque
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product, zip_longest
import json
from math import gcd, isqrt, prod
from pathlib import Path
from runpy import run_path


AXES = range(4)
SEED = (2, 1, 1, -2)
BELL = ((1, 1, 1, -1), (1, -1, -1, -1), (1, -1, -1, -1), (-1, -1, -1, 1))
PRIMES = (5, 13, 29, 31)
PHASE_MODEL_SHA256 = "1e1b64fafb081f4f6103dc4b7107d801987ef81877e1703ca4e1f0e618636ad5"
QUADRATIC_INPUTS_SHA256 = "d2bf7d25bddf8584d0357246ec57d20db348d998c9be6eafae5ff011c282371f"
ENDPOINT_LENGTH_INPUTS_SHA256 = "fdf2ab0bb86a82edba674911bd02efb36e3e2299934fc5635de1ecdc55c0a716"
DEGREE_DROP_INPUTS_SHA256 = "2c244118cf2e805843342053fc3f249bad74344a6ecfda78a8e05a7e61441626"
CAPPED_EXCLUSION_INPUTS_SHA256 = "16c7b1121bc3e94c56c2dcf0845d016946bf57dc06744ac02595462602f473e5"
LARGER_CAP_INPUTS_SHA256 = "de1d6b70c02380d8594075ec011fc4da8300361807eccdbb53fc970944a99ab7"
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

    receipt = {
        "source_commit": source_commit, "source_hashes": source_hashes,
        "states": len(seen), "product_orbit": len(products),
        "matching_endpoint_rows": [[sign, row, count]
                                   for (sign, row), count in sorted(endpoint_rows.items())],
        "matching_by_case": dict(cases),
        "samples": [dict(depth=d, central=m, terminal_row=row, sign=s, **sample)
                    for (d, m, row, s), sample in sorted(examples.items())],
    }
    return receipt, sorted(numerators)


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


def enumerate_quadratics(lower, upper, height_cap):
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
    bounds = tuple(int(height_cap * (abs(x) + abs(y) + third_bound*abs(z)) / determinant)
                   for x, y, z in adjugate)

    candidates = []
    for coordinates in product(*(range(-bound, bound + 1) for bound in bounds)):
        coefficients = tuple(dot(coordinates, column) for column in zip(*COEFFICIENT_BASIS))
        a, b, d = coefficients
        height = max(a, abs(b), abs(d))
        if (a > 0 and height <= height_cap and gcd(gcd(a, b), d) == 1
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
    bounds, candidates = enumerate_quadratics(lower, upper, HEIGHT_CAP)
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
    return inputs, json.loads(expected)


def enumerate_rationals(lower, upper, parents, denominator_cap):
    (left_num, left_den), (right_num, right_den) = parents
    assert left_den > 0 and right_den > 0
    assert right_num * left_den - left_num * right_den == 1
    assert Fraction(left_num, left_den) < lower < upper < Fraction(right_num, right_den)
    candidates = []
    for i in range(1, (denominator_cap - right_den) // left_den + 1):
        for j in range(1, (denominator_cap - i * left_den) // right_den + 1):
            if gcd(i, j) != 1:
                continue
            a, b = i * left_num + j * right_num, i * left_den + j * right_den
            if lower <= Fraction(a, b) <= upper:
                candidates.append((b, a, (i, j)))
    return sorted(candidates)


def small_excluding_primes(cap):
    for prime in range(3, cap + 1, 2):
        if prime in VALUATION_CAPS or not trial_prime(prime):
            continue
        target = -19 * pow(9, -1, prime) % prime
        forbidden = {prime - 1, target, pow(target, -1, prime)}
        # The sparse first shape has one Bell sign on its support. A split
        # can first occur after squaring its ratio 81 at the second gate.
        if (81 % prime != prime - 1
                and forbidden.isdisjoint(squaring_orbit(16, prime))
                and forbidden.isdisjoint(squaring_orbit(81**2, prime))):
            yield prime


def check_rational_prime_witnesses(records, certificates, small_primes):
    proven = set(small_primes)

    def prove_prime(prime):
        if prime in proven:
            return
        factors = certificates.get(str(prime))
        if factors is None:
            assert trial_prime(prime)
        else:
            part = prod(q**power for q, power in factors)
            assert part**2 > prime and (prime - 1) % part == 0
            assert pow(2, prime - 1, prime) == 1
            for q, power in factors:
                assert 2 <= q < prime and power > 0
                prove_prime(q)
                assert gcd(pow(2, (prime - 1) // q, prime) - 1, prime) == 1
        proven.add(prime)

    bases = (16, 81)
    for text, witness in records.items():
        prime = int(text)
        prove_prime(prime)
        assert prime not in (2, 3, 7, 19)
        target = -19 * pow(9, -1, prime) % prime
        if witness["method"] == "complete squaring orbits":
            forbidden = {prime - 1, target, pow(target, -1, prime)}
            assert all(forbidden.isdisjoint(squaring_orbit(base, prime)) for base in bases)
            continue

        even_part = (prime - 1) & -(prime - 1)
        assert even_part == witness["trace_exponent"]
        assert [pow(base, even_part, prime) for base in bases] == witness["trace_base_powers"]
        assert 1 not in witness["trace_base_powers"]
        if witness["method"] == "subgroup membership":
            exponent = witness["exponent"]
            assert all(pow(base, exponent, prime) == 1 for base in bases)
            assert pow(target, exponent, prime) == witness["target_power"] != 1
        else:
            assert witness["method"] == "projection to a subgroup of prime order"
            order = witness["projected_order"]
            exponent = witness["projection_exponent"]
            power = witness["subgroup_exponent"]
            prove_prime(order)
            assert prime - 1 == 2 * order * exponent and pow(2, power, order) == 1
            logs = witness["target_logs_in_projected_bases"]
            assert len(logs) == len(bases)
            for base, log in zip(bases, logs):
                projected = pow(base, exponent, prime)
                assert projected != 1 and pow(projected, order, prime) == 1
                assert pow(projected, log, prime) == pow(target, exponent, prime)
                assert all(pow(sign * log, power, order) != 1 for sign in (-1, 1))
    return set(map(int, records))


def coprime_to_ten_part(value):
    return abs(value) // (2**valuation(value, 2) * 5**valuation(value, 5))


def endpoint_lengths(at_one, mismatch_parts):
    modulus = coprime_to_ten_part(at_one)
    imbalance = modulus // gcd(modulus, 3)
    nonmatching = 1 if any(part % modulus == 0 for part in mismatch_parts) else None
    simple = min(imbalance, (imbalance + 3) // 2)
    balanced = None
    if modulus % 3:
        least_row_count = 3871 * pow(300, -1, modulus) % modulus or modulus
        balanced = 3 * least_row_count
        assert (300 * least_row_count - 3871) % modulus == 0
    return {"minimal_polynomial_at_one": at_one, "modulus": modulus,
            "imbalance_divisor": imbalance, "nonmatching_minimum": nonmatching,
            "simple_minimum": simple, "double_minimum": balanced,
            "minimum": min(n for n in (nonmatching, simple, balanced) if n is not None)}


def summarize_lengths(rows, independent):
    survivors = [row for row in rows if "lengths" in row]
    assert all(row["lengths"]["nonmatching_minimum"] is None for row in survivors)
    minima = {}
    for key in ("minimum", "nonmatching_minimum", "simple_minimum", "double_minimum"):
        eligible = (row for row in survivors if row["lengths"][key] is not None)
        minima[key] = min(eligible, key=lambda row: row["lengths"][key], default=None)
    assert independent["minima"]["nonmatching"] is None
    assert independent["all_rows_match_r579"]
    assert (len(rows), len(survivors), minima["minimum"]["lengths"]["minimum"]) == (
        independent["candidate_count"], independent["survivors"], independent["overall_minimum"]
    )
    for branch in ("simple", "double"):
        key = branch + "_minimum"
        row = minima[key]
        lengths = row["lengths"]
        n = lengths[key]
        if branch == "simple":
            m = 0 if n == lengths["imbalance_divisor"] else n - 1
            coefficient, denominator_power = 24 * (n - 3*m), 1
        else:
            assert n % 3 == 0
            m = n // 3
            coefficient, denominator_power = 300*m - 3871, 3
        assert 0 <= m <= n - 1 and coefficient % lengths["modulus"] == 0
        at_one = lengths["minimal_polynomial_at_one"]
        v2, v5 = valuation(at_one, 2), valuation(at_one, 5)
        # A lower bound on 2**n - 1 suffices for the discarded 2- and 5-powers.
        k = (1 << min(n, 10)) - 1
        assert v2 <= 5*k + valuation(coefficient, 2)
        assert v5 <= k + valuation(coefficient, 5) - denominator_power
        witness = {"length": n, "row_2_count": m, "v2_at_one": v2, "v5_at_one": v5}
        assert row == independent["minima"][branch]["row"]
        assert witness == independent["minima"][branch]["full_endpoint_divisibility"]
    return {"candidate_count": len(rows), "arithmetic_survivors": len(survivors),
            "minimizers": minima, "rows": rows}


def endpoint_length_replay(matched, numerators, quadratic_inputs, quadratic, *, include_context=False):
    directory = Path(__file__).resolve().parent
    raw_inputs = (directory / "endpoint-length-inputs.json").read_bytes()
    assert sha256(raw_inputs).hexdigest() == ENDPOINT_LENGTH_INPUTS_SHA256
    inputs = json.loads(raw_inputs)
    original = inputs["r579_original"]
    approval = inputs["r580_independent_approval"]
    expected = (directory / "endpoint-length-r579.json").read_bytes()
    review_bytes = (directory / "endpoint-length-r580.json").read_bytes()
    assert sha256(expected).hexdigest() == original["receipt"]["sha256"]
    assert sha256(review_bytes).hexdigest() == approval["receipt"]["sha256"]
    assert approval["verdict"] == "approve"
    review = json.loads(review_bytes)
    rational_inputs = inputs["r577_rational"]
    rational = rational_inputs["extract"]
    r577, r578 = (inputs["band_receipt_extracts"][round_] for round_ in ("r577", "r578"))
    band = r578["retention_c_closed"]
    assert band == r577["retention_c_closed"] == rational["retention_closed"]
    assert band == quadratic["retention_closed"] == review["retention_closed"]
    earlier = quadratic_inputs["band_receipt_extracts"]["r577"]
    assert band == earlier["retention_c_closed"] and r577["sha256"] == earlier["sha256"]
    assert r578["eta_closed"] == r577["eta_closed"] == earlier["eta_closed"]
    lower, upper = map(Fraction, band)
    assert 0 < lower < upper < 1
    assert (1 - upper, 1 - lower) == tuple(map(Fraction, r578["eta_closed"]))
    assert matched["source_commit"] == rational["source_commit"] == review["source_commit"]
    endpoints = review["endpoints"]
    assert numerators == endpoints["numerators"]
    assert matched["matching_endpoint_rows"] == endpoints["matching_rows"]
    assert matched["product_orbit"] == endpoints["products"]
    assert matched["states"] == endpoints["contexts"]
    assert len(matched["samples"]) == endpoints["taylor_samples_reproduced"]
    assert matched["matching_by_case"] == endpoints["matching_by_case"]
    mismatch = {tuple(sorted({coprime_to_ten_part(value - 28*sign) for value in numerators
                              if value != 28*sign})) for sign in (-1, 1)}
    mismatch_parts = review["mismatch_coprime_to_ten_parts"]
    assert mismatch == {tuple(mismatch_parts)}

    prime_audit = inputs["r577_small_prime_audit"]
    small = list(small_excluding_primes(prime_audit["maximum_prime"]))
    assert len(small) == prime_audit["excluding_primes_count"] == review["small_excluding_prime_count"]
    encoded = json.dumps(small, separators=(",", ":")).encode("ascii")
    assert sha256(encoded).hexdigest() == prime_audit["sorted_excluding_primes_compact_json_sha256"]
    rational_primes = check_rational_prime_witnesses(
        rational["prime_checks"], rational_inputs["pocklington_base_two_certificates"], small
    )
    # The preceding replay recomputed the quadratic prime and valuation checks.
    pool = sorted(set(small) | rational_primes | set(map(int, quadratic["uniform_prime_checks"])))
    assert len(pool) == review["uniform_prime_pool_size"]
    assert quadratic["signed_valuation_closures"] == review["signed_constant_term_valuations"]

    def constant_exclusion(value):
        for prime, cap in VALUATION_CAPS.items():
            if value % prime**(cap + 1) == 0:
                return {"prime": prime, "valuation_above": cap}
        divisor = next((prime for prime in pool if value % prime == 0), None)
        return {} if divisor is None else {"uniform_excluding_prime": divisor}

    old_cap = rational["excluded_denominator_upper_inclusive"]
    denominator_cap = 2 * old_cap
    pairs = enumerate_rationals(lower, upper, rational["farey_parents"], denominator_cap)
    old_rows = rational["excluded_fractions"]
    assert [(b, a, list(pair)) for b, a, pair in pairs if b <= old_cap] == [
        (row["denominator"], row["numerator"], row["parent_coefficients"]) for row in old_rows
    ]
    old_exclusions = {row["denominator"]: row["excluding_prime"] for row in old_rows}
    rational_rows = []
    for b, a, pair in pairs:
        row = {"numerator": a, "denominator": b, "parent_coefficients": list(pair)}
        if b in old_exclusions:
            prime = old_exclusions[b]
            assert a % prime == 0 and prime in rational_primes
            row["uniform_excluding_prime"] = prime
        else:
            row.update(constant_exclusion(a) or {"lengths": endpoint_lengths(b - a, mismatch_parts)})
        rational_rows.append(row)

    old_height = quadratic["height_cap_inclusive"]
    height_cap = 2 * old_height
    bounds, candidates = enumerate_quadratics(lower, upper, height_cap)
    assert list(bounds) == review["quadratic_coordinate_bounds"]
    assert [list(coeffs) for height, coeffs, _ in candidates if height <= old_height] == [
        row["coefficients"] for row in quadratic["candidates"]
    ]
    quadratic_rows = []
    limit = Fraction(7, 25)
    for height, coeffs, coordinates in candidates:
        a, b, d = coeffs
        row = {"height": height, "coefficients": list(coeffs), "basis_coordinates": list(coordinates)}
        conjugate_low, conjugate_high = Fraction(-b, a) - upper, Fraction(-b, a) - lower
        conjugate_excluded = -limit <= conjugate_low <= conjugate_high <= limit
        assert conjugate_excluded == has_quadratic_root(coeffs, -limit, limit)
        if conjugate_excluded:
            row["conjugate_excluded"] = True
        exclusion = constant_exclusion(d)
        row.update(exclusion)
        if not exclusion and not conjugate_excluded:
            assert height > old_height
            row["lengths"] = endpoint_lengths(a + b + d, mismatch_parts)
        quadratic_rows.append(row)

    assert denominator_cap == review["rational"]["denominator_cap"]
    assert height_cap == review["quadratic"]["height_cap"]
    receipt = {
        "source_commit": matched["source_commit"],
        "retention_closed": band,
        "original_sha256": original["original_sha256"],
        "rooted_baseline_under_inherited_hypotheses": r578["conditional_next_possible_nonempty_depth"],
        "endpoint_numerators": numerators,
        "nonmatching_modulus_divides_one_of": mismatch_parts,
        "uniform_prime_pool_size": len(pool),
        "rational": {"old_denominator_cap": old_cap, "denominator_cap": denominator_cap,
                     **summarize_lengths(rational_rows, review["rational"])},
        "quadratic": {"old_height_cap": old_height, "height_cap": height_cap,
                      "coordinate_bounds": bounds, **summarize_lengths(quadratic_rows, review["quadratic"])},
    }
    assert (json.dumps(receipt, indent=2) + "\n").encode("utf-8") == expected
    return (receipt, pool, rational["farey_parents"]) if include_context else receipt


def small_factorization(value):
    assert value > 0
    factors = {}
    divisor = 2
    while divisor * divisor <= value:
        if value % divisor == 0:
            exponent = valuation(value, divisor)
            factors[divisor] = exponent
            value //= divisor**exponent
        divisor += 1
    if value > 1:
        factors[value] = 1
    return factors


def leading_matrix_quotient(gates, archive):
    seed = outer(SEED)
    states = [seed]
    indices = {seed: 0}
    words = [()]
    contents = set()
    first_contents = set()
    drops = 0
    layers = Counter()
    # Insertion order gives breadth-first state IDs and the first shortest word.
    for state_id, state in enumerate(states):
        assert state_id < len(archive["states"])
        transitions = []
        for address, gate in enumerate(gates):
            image = square_step(state, gate, 0, 1)
            content = 0
            for row in image:
                for entry in row:
                    content = gcd(content, entry)
            if not content:
                drops += 1
                transitions.append(None)
                continue
            target = tuple(tuple(entry // content for entry in row) for row in image)
            if target not in indices:
                indices[target] = len(states)
                states.append(target)
                words.append(words[state_id] + (address,))
            assert indices[target] != 0
            contents.add(content)
            if state_id == 0:
                first_contents.add(content)
            transitions.append([indices[target], content])
        assert archive["states"][state_id] == {
            "primitive_matrix": [entry for row in state for entry in row],
            "shortest_word": list(words[state_id]),
            "transitions_by_gate": transitions,
        }
        layers[len(words[state_id])] += 1
    assert len(states) == len(archive["states"]) == 100
    assert drops == archive["zero_edges"] == 896
    assert dict(layers) == {0: 1, 1: 26, 2: 45, 3: 24, 4: 4}
    assert {str(n): count for n, count in layers.items()} == archive["state_layers_from_seed"]

    edge_factors = {content: small_factorization(content) for content in contents}
    assert json.loads(json.dumps(edge_factors)) == archive["edge_content_factorizations"]
    edge_primes = {prime for factors in edge_factors.values() for prime in factors}
    assert edge_primes == {2, 3, 5}
    for key, values in (("edge_valuation_maxima", contents),
                        ("first_edge_valuation_maxima", first_contents)):
        assert {str(p): max(edge_factors[e].get(p, 0) for e in values)
                for p in edge_primes} == archive[key]

    terminal = {1: set(), -1: set()}
    max_score = Fraction(0)
    for state in states[1:]:
        total = trace(state)
        assert total > 0
        numerator = trace(matmul(BELL, state))
        max_score = max(max_score, abs(Fraction(numerator, total)))
        for sign, values in terminal.items():
            values.add(abs(5*numerator - 14*sign*total))
    assert max_score == Fraction(5, 3)
    assert str(max_score) == archive["maximum_limit_absolute_score"]
    assert {str(sign): sorted(values) for sign, values in terminal.items()} == (
        archive["signed_abs_terminal_values"]
    )
    terminal_factors = {}
    for sign, values in terminal.items():
        assert len(values) == 41 and min(values) > 0
        powers = {}
        # The lcm valuations are the maxima over the individual values.
        for value in values:
            for prime, exponent in small_factorization(value).items():
                powers[prime] = max(powers.get(prime, 0), exponent)
        terminal_factors[sign] = powers
    assert json.loads(json.dumps(terminal_factors)) == archive["terminal_lcm_factorizations"]
    assert terminal_factors[1] == terminal_factors[-1]
    outside_edge_primes = set(terminal_factors[1]) - edge_primes
    assert len(outside_edge_primes) == 36
    assert all(terminal_factors[1][p] == 1 for p in outside_edge_primes)
    allowed = sorted(edge_primes | outside_edge_primes)
    assert allowed == archive["allowed_primes"]
    return allowed, edge_primes, terminal_factors[1]


def leading_obstruction(leading, allowed, edge_primes, terminal_powers):
    residue = leading
    assert residue > 0
    for prime in allowed:
        exponent = valuation(residue, prime)
        if prime not in edge_primes and exponent > terminal_powers[prime]:
            return {"repeated_terminal_prime": prime, "valuation": exponent}
        residue //= prime**exponent
    return {} if residue == 1 else {"factor_outside_allowed_primes": residue}


def degree_drop_replay(gates, source_hashes, lengths, *, include_context=False):
    directory = Path(__file__).resolve().parent
    raw_inputs = (directory / "degree-drop-inputs.json").read_bytes()
    assert sha256(raw_inputs).hexdigest() == DEGREE_DROP_INPUTS_SHA256
    manifest = json.loads(raw_inputs)
    assert manifest["r581_leading_review"]["verdict"] == "approve"
    assert manifest["mandatory_degree_drop_review"]["verdict"] == "approve"

    def load_receipt(key):
        record = manifest[key]["receipt"]
        raw = (directory / record["portable_file"]).read_bytes()
        assert sha256(raw).hexdigest() == record["sha256"]
        return raw

    original = json.loads(load_receipt("r580_leading"))
    original_inputs = original["inputs"]
    band = lengths["retention_closed"]
    pin = lengths["source_commit"]
    assert original_inputs["formalization_commit"] == pin
    assert original_inputs["inherited_retention_band"] == band
    assert original_inputs["alphabet_size"] == len(gates) == 64
    assert tuple(original_inputs["seed"]) == SEED
    assert tuple(map(tuple, original_inputs["reader"])) == BELL
    assert set(map(Fraction, original_inputs["signed_thresholds"])) == {Fraction(14, 5), Fraction(-14, 5)}
    assert all(source_hashes[f"SheetBeat/{name}.lean"] == digest
               for name, digest in original_inputs["pinned_source_sha256"].items())
    transcribed = original_inputs["r578_envelope_band_transcription"]
    assert transcribed[0] == band[0]
    assert Fraction(transcribed[1]) == 1000 * Fraction(band[1])

    quotient = original["leading_matrix_closure"]
    allowed, edge_primes, terminal_powers = leading_matrix_quotient(gates, quotient)
    leading_hash = manifest["r580_leading"]["receipt"]["sha256"]
    length_hash = sha256((directory / "endpoint-length-r579.json").read_bytes()).hexdigest()
    length_review_hash = sha256((directory / "endpoint-length-r580.json").read_bytes()).hexdigest()
    independent = json.loads(load_receipt("mandatory_degree_drop_review"))
    assert independent["source_commit"] == pin and independent["retention_closed"] == band
    assert independent["input_sha256"] == {
        "leading": leading_hash, "length": length_hash, "length_independent": length_review_hash,
        "root": manifest["mandatory_degree_drop"]["receipt"]["sha256"],
    }
    assert independent["leading"] == {
        "allowed_primes": allowed,
        "drop_transitions": quotient["zero_edges"],
        "gates_per_state": len(gates),
        "states": len(quotient["states"]),
        "terminal_lcm_factors_for_either_sign": {str(p): e for p, e in terminal_powers.items()},
    }

    records = {}
    for family, cap_key, metadata in (
        ("rational", "denominator_cap", {"numerator", "denominator", "parent_coefficients"}),
        ("quadratic", "height_cap", {"coefficients", "height", "basis_coordinates"}),
    ):
        table = lengths[family]
        exclusions = Counter()
        prior_counts = Counter(" ".join(sorted(row.keys() - metadata)) for row in table["rows"])
        rows = []
        for row in table["rows"]:
            if "lengths" not in row:
                continue
            assert row["lengths"]["nonmatching_minimum"] is None
            if family == "rational":
                identity = [row["numerator"], row["denominator"]]
                leading = identity[1]
            else:
                identity = row["coefficients"]
                leading = identity[0]
            obstruction = leading_obstruction(leading, allowed, edge_primes, terminal_powers)
            exclusions.update(obstruction.keys() & {"repeated_terminal_prime", "factor_outside_allowed_primes"})
            rows.append({"candidate": identity, "leading_coefficient": leading, "obstruction": obstruction})
        remaining = sum(not row["obstruction"] for row in rows)
        assert remaining == 0 and len(rows) == table["arithmetic_survivors"]
        assert independent["candidates"][family] == {
            "cap": table[cap_key],
            "prior_row_counts": dict(prior_counts),
            "leading_obstructions": dict(exclusions),
            "remaining": remaining,
            "minimum_length_if_hit": table["minimizers"]["minimum"]["lengths"]["minimum"],
        }
        records[family] = {
            "survivors_of_prior_filters": len(rows),
            "survivors_after_leading_filter": remaining,
            "rows": rows,
        }
    combined = {
        "inputs": {"leading": leading_hash, "length": length_hash},
        "allowed_primes": allowed,
        "retention_closed": band,
        "records": records,
    }
    assert (json.dumps(combined, indent=2) + "\n").encode("utf-8") == load_receipt("mandatory_degree_drop")
    if include_context:
        return combined, quotient, (allowed, edge_primes, terminal_powers)
    return combined, quotient


def doubled_cap_shell(lengths, parents, prime_pool, expected, fingerprint):
    band = lengths["retention_closed"]
    assert band == expected["retention_closed"]
    lower, upper = map(Fraction, band)

    def survives_constant(value):
        return (all(value % prime**(cap + 1) for prime, cap in VALUATION_CAPS.items())
                and all(value % prime for prime in prime_pool))

    old_rational = lengths["rational"]
    old_quadratic = lengths["quadratic"]
    denominator = old_rational["denominator_cap"]
    height = old_quadratic["height_cap"]
    assert expected["families"]["rational"]["caps"] == [denominator, 2 * denominator]
    assert expected["families"]["quadratic"]["caps"] == [height, 2 * height]

    rationals = enumerate_rationals(lower, upper, parents, 2 * denominator)
    bounds, quadratics = enumerate_quadratics(lower, upper, 2 * height)
    assert list(bounds) == expected["quadratic_coordinate_bounds"]
    limit = Fraction(7, 25)
    limit_band = (-limit, limit)
    rational_polys = [[b, -a] for b, a, _ in rationals]
    quadratic_polys = [list(poly) for _, poly, _ in quadratics]

    def survives_conjugate(poly):
        a, b, _ = poly
        root_sum = Fraction(-b, a)
        conjugate_excluded = -limit <= root_sum - upper <= root_sum - lower <= limit
        assert conjugate_excluded == has_quadratic_root(poly, *limit_band)
        return not conjugate_excluded

    rational_survivors = [poly for poly in rational_polys if survives_constant(poly[-1])]
    quadratic_survivors = [poly for poly in quadratic_polys
                           if survives_conjugate(poly) and survives_constant(poly[-1])]
    shell = []
    for family, all_rows, survivors, old_rows, old_survivors, cap, measure in (
        ("rational", rational_polys, rational_survivors,
         [[row["denominator"], -row["numerator"]] for row in old_rational["rows"]],
         [[row["denominator"], -row["numerator"]] for row in old_rational["rows"] if "lengths" in row],
         denominator, lambda poly: poly[0]),
        ("quadratic", quadratic_polys, quadratic_survivors,
         [row["coefficients"] for row in old_quadratic["rows"]],
         [row["coefficients"] for row in old_quadratic["rows"] if "lengths" in row],
         height, lambda poly: max(map(abs, poly))),
    ):
        reference = expected["families"][family]
        assert [poly for poly in all_rows if measure(poly) <= cap] == old_rows
        assert [poly for poly in survivors if measure(poly) <= cap] == old_survivors
        assert [len(old_rows), len(all_rows)] == reference["enumerated"]
        assert [len(old_survivors), len(survivors)] == reference["arithmetic_survivors"]
        assert fingerprint(all_rows) == reference["all_polynomials_sha256"]
        assert fingerprint(survivors) == reference["survivors_sha256"]
        shell.extend(poly for poly in survivors if measure(poly) > cap)
    return shell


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
    check_dyadic = run_path(str(Path(__file__).with_name("dyadic.py")))["verify_dyadic"]
    dyadic = check_dyadic(gates, model, root["source_commit"], source_hashes)
    cases = [case for family in dyadic["closures"] for case in family["cases"]]
    print(f"Dyadic threshold replay closed {len(cases)} residue graphs "
          f"with {sum(case['edges'] for case in cases):,} labelled edges.")
    matched, numerators = endpoint_replay(gates, model, root["source_commit"], source_hashes)
    assert matched == originals["root_endpoint_congruences"]
    replay_bytes = (json.dumps(matched, indent=2, sort_keys=True) + "\n").encode()
    assert sha256(replay_bytes).hexdigest() == evidence["root_endpoint_congruences"]["sha256"]
    print("Endpoint replay matched all 576 products and the original depth-six Taylor evidence.")
    quadratic_inputs, quadratic = quadratic_replay(
        vectors, first, gates, row_squares, root["source_commit"], source_hashes
    )
    print("Quadratic replay matched the original R578 certificate byte for byte for all 20 candidates.")
    lengths, prime_pool, parents = endpoint_length_replay(
        matched, numerators, quadratic_inputs, quadratic, include_context=True
    )
    print("Endpoint length replay matched all 265 original R579 rows and the R580 branch minima.")
    degree_drop, quotient, leading = degree_drop_replay(
        gates, source_hashes, lengths, include_context=True
    )
    print("Degree-drop replay matched all 6,400 leading transitions and excluded all 66 no-drop candidates.")
    capped = run_path(str(Path(__file__).with_name("capped_exclusion.py")))
    candidates, graphs, states, context = capped["check_capped_exclusion"](
        model, degree_drop, quotient, CAPPED_EXCLUSION_INPUTS_SHA256, include_context=True
    )
    print(f"Capped exclusion replay covered all {candidates} candidates using {graphs} prime graphs "
          f"({states:,} states), squaring-orbit certificates and raw modulo-9 closures.")

    larger = run_path(str(Path(__file__).with_name("larger_cap.py")))
    inputs = larger["read_checked"]({"file": "larger-cap-inputs.json", "sha256": LARGER_CAP_INPUTS_SHA256})
    assert inputs["source_commit"] == root["source_commit"]
    shell = doubled_cap_shell(lengths, parents, prime_pool, inputs, larger["fingerprint"])
    assert all(leading_obstruction(poly[0], *leading) for poly in shell)
    larger["check_larger_cap"](model, shell, inputs, capped, context)


if __name__ == "__main__":
    main()
