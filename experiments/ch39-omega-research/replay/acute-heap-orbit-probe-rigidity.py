"""Exact probe rigidity and acute orientation counterexamples for the 64 native gates."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_mpoly_ctx

model = run_path(str(Path(__file__).with_name("acute-heap-orbit-recovery.py")))
apply, compose, inverse, dot, det, mul, bar, gates = (
    model[name] for name in ("apply", "compose", "inverse", "dot", "det", "mul", "bar", "gates")
)
registered = model["probe"]
registered_norm = dot(registered, registered)
indices = {gate: i for i, gate in enumerate(gates)}


def data(points):
    p, u, v, r = points
    return (dot(p, u), dot(u, v), dot(v, r), dot(p, v), dot(u, r)), det(points)


def trace(start, word, normalize_factor):
    points = [start]
    for i in word:
        left, right = gates[i]
        acted = mul(mul(left, points[-1]), bar(right))
        points.append(tuple(normalize_factor(value) for value in acted))
    return points


# Gate matrices applied to 4*x have coefficients bounded by 4. Thus each
# coefficient of a difference of Gram quadratics is at most 2*4*16**2,
# and each coefficient of a difference of volumes at most 2*24*16**4.
# The evaluation x=(1,M,M**5,M**25) keeps the monomials of fixed degree
# at distinct exponents. All difference coefficients have magnitude <M,
# so divisibility by M, successively, makes evaluation a zero test.
base = 2**24
assert 2*24*16**4 < base
encoded = (4, 4*base, 4*base**5, 4*base**25)
structural_counts = Counter()
registered_collision_counts = Counter()
volume_types_on_accidental_pairs = Counter()

for terminal_index, terminal in enumerate(gates):
    endpoint = apply(terminal, encoded)
    registered_end = apply(terminal, registered)
    polynomial_classes = defaultdict(list)
    registered_classes = defaultdict(list)
    second_gates = sorted({compose(inverse(g), terminal) for g in gates})
    for second in second_gates:
        v = apply(second, encoded)
        rv = apply(second, registered)
        last = indices[compose(terminal, inverse(second))]
        for first in gates:
            middle = compose(second, inverse(first))
            if middle not in indices:
                continue
            u = apply(first, encoded)
            ru = apply(first, registered)
            key, volume = data((encoded, u, v, endpoint))
            nearby, local_volume = data((registered, ru, rv, registered_end))
            word = (indices[first], indices[middle], last)
            polynomial_classes[key].append((word, volume))
            registered_classes[nearby].append((key, volume, local_volume))

    left, right = terminal
    companion = indices[(left, bar(right))]
    companion_inverse = indices[(bar(left), right)]
    expected_pairs = set()
    for slot in range(3):
        word = [companion, companion_inverse]
        word.insert(slot, terminal_index)
        exchanged = [companion_inverse, companion]
        exchanged.insert(slot, terminal_index)
        expected_pairs.add(frozenset((tuple(word), tuple(exchanged))))

    structural_counts.update(map(len, polynomial_classes.values()))
    actual_pairs = set()
    for rows in polynomial_classes.values():
        assert len(rows) in (1, 2)
        if len(rows) == 2:
            assert all(volume == 0 for _, volume in rows)
            actual_pairs.add(frozenset(word for word, _ in rows))
    assert actual_pairs == expected_pairs

    # Check all words at the registered probe, including those on the
    # boundary of the acute domain. Their collision pairs have identical
    # volume polynomials, not merely equal volumes at this probe.
    for local_key, rows in registered_classes.items():
        if len(rows) == 1:
            continue
        assert len(rows) == 2
        (key_a, volume_a, local_a), (key_b, volume_b, local_b) = rows
        assert volume_a == volume_b and local_a == local_b == 0
        acute = all(0 < value < registered_norm for value in local_key[:3])
        structural = key_a == key_b
        registered_collision_counts[acute, structural] += 1
        if not structural:
            volume_types_on_accidental_pairs[volume_a == 0] += 1

assert structural_counts == {1: 77952, 2: 192}
assert registered_collision_counts == {(False, True): 120, (True, True): 72, (True, False): 24}
assert volume_types_on_accidental_pairs == {True: 16, False: 8}

# Along q(t)=(1+t,2,4,17), a registered accidental pair separates.
# Compare the two quartic polynomials outright using the same zero test.
words = ((13, 15, 50), (50, 9, 13))
first, second = (data(trace(encoded, word, lambda n: n // 4)) for word in words)
assert first[1] == second[1] != 0
for t in (0, 1, -1):
    q = (4*(1+t), 8, 16, 68)
    first, second = (data(trace(q, word, lambda n: n // 4))[0] for word in words)
    expected = 16*t*(23+t)
    assert tuple(y-x for x, y in zip(first, second)) == (0, 0, 0, expected, -expected)

# Derive the overlap and opposite signed volumes on an explicit acute
# counterexample family. Calculations here are exact polynomials in t.
polys = fmpq_mpoly_ctx.get(("t",), "lex")
(t,) = polys.gens()
counter_words = ((2, 21, 41), (2, 37, 25))
first_trace, second_trace = (trace((t, t, polys.constant(0), polys.constant(1)), word,
                                   lambda n: n*fmpq(1, 4)) for word in counter_words)
assert first_trace[-1] == second_trace[-1]
key_a, volume_a = data(first_trace)
key_b, volume_b = data(second_trace)
expected = tuple((1 + coefficient*t)*fmpq(1, 2) for coefficient in (4, -2, 2))
assert key_a[:3] == expected and key_b == key_a
assert all(value == 0 for value in key_a[3:])
assert volume_a == (2*t-1)*(1+2*t*t)*fmpq(1, 2)
assert volume_b == -volume_a

# A second witness also keeps the endpoint chord acute and every
# coordinate of the initial probe positive.
positive_words = ((2, 49, 11), (2, 31, 37))
positive_traces = [trace((2, 2, 2, 2), word, lambda n: n // 4) for word in positive_words]
assert positive_traces[0][-1] == positive_traces[1][-1]
assert dot(*[positive_traces[0][j] for j in (0, 3)]) == 8
assert [data(points) for points in positive_traces] == [((8,8,8,8,0), -128), ((8,8,8,8,0), 128)]
print("All 78,336 native three-gate words certified. Exactly three universal pairs per terminal.")
print("All collisions at the registered probe have identical signed-volume polynomials.")
print("The registered acute domain has 24 accidental pairs; their split forces conditioning loss.")
print("An explicit acute rational one-parameter family has equal Gram data and opposite volume.")
