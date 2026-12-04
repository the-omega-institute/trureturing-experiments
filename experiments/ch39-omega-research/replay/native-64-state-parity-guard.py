from collections import Counter
from itertools import product
from math import gcd, isqrt


def hamilton(a, b):
    w, x, y, z = a
    p, q, r, s = b
    return (w*p-x*q-y*r-z*s, w*q+x*p+y*s-z*r,
            w*r-x*s+y*p+z*q, w*s+x*r-y*q+z*p)


def conjugate(a):
    return (a[0], -a[1], -a[2], -a[3])


basis = [tuple(int(i == j) for i in range(4)) for j in range(4)]
axial = [tuple(2*sign*entry for entry in e)
         for e, sign in product(basis, (-1, 1))]
half_units = list(product((-1, 1), repeat=4))
units = axial + half_units
letters = [unit for unit in half_units if unit[0] == 1]
residues = list(product(range(4), repeat=4))


def guard_type(left, right):
    columns = [hamilton(hamilton(left, e), conjugate(right)) for e in basis]
    full = all(entry % 4 == 0 for column in columns for entry in column)
    for state in residues:
        numerator = [sum(col[j]*value for col,value in zip(columns,state))
                     for j in range(4)]
        even = sum(state) % 2 == 0
        enabled = all(entry % 4 == 0 for entry in numerator)
        assert enabled == (full or even)
        if enabled:
            assert sum(entry//4 for entry in numerator) % 2 == sum(state) % 2
    return 'full' if full else 'even'


def count_guards(pairs):
    return Counter(guard_type(a,b) for a,b in pairs)

def lattice_coordinates(q):
    assert sum(q) % 2 == 0
    return (*q[:3], sum(q) // 2)


def lattice_matrices():
    lattice_basis = [(1, 0, 0, -1), (0, 1, 0, -1), (0, 0, 1, -1), (0, 0, 0, 2)]
    for left, right in product(letters, repeat=2):
        columns = []
        for vector in lattice_basis:
            numerator = hamilton(hamilton(left, vector), conjugate(right))
            assert all(entry % 4 == 0 for entry in numerator)
            columns.append(lattice_coordinates(tuple(entry // 4 for entry in numerator)))
        yield tuple(zip(*columns))


def address_count(matrices, modulus, state):
    signed = {
        tuple(sum(x * y for x, y in zip(row, state)) % modulus for row in matrix)
        for matrix in matrices
    }
    unsigned = {min(value, tuple(-x % modulus for x in value)) for value in signed}
    return len(signed), len(unsigned)


ORDERED_ADDRESSES = (
    51, 41, 45, 62, 7, 19, 11, 30, 42, 12, 32, 28, 6, 27, 29, 24,
    36, 59, 58, 31, 5, 20, 50, 18, 34, 35, 55, 54, 33, 10, 39, 23,
    15, 37, 56, 9, 43, 44, 26, 48, 40, 46, 61, 21, 22, 0, 4, 13,
    2, 3, 8, 25, 47, 63, 16, 52, 49, 60, 1, 14, 57, 53, 17, 38,
)


def projective_residue(q, modulus):
    residue = tuple(entry % modulus for entry in lattice_coordinates(q))
    return min(residue, tuple(-entry % modulus for entry in residue))


def verify_cycle():
    seed = (0, 1, 1, 4)
    state = seed
    one = (2, 0, 0, 0)
    left_product = right_product = one
    seen_guards = set()
    assert sorted(ORDERED_ADDRESSES) == list(range(64))
    for address in ORDERED_ADDRESSES:
        guard = projective_residue(state, 6)
        assert guard not in seen_guards
        seen_guards.add(guard)
        left, right = letters[address // 8], letters[address % 8]
        numerator = hamilton(hamilton(left, state), conjugate(right))
        assert all(entry % 4 == 0 for entry in numerator)
        state = tuple(entry // 4 for entry in numerator)
        left_product = tuple(entry // 2 for entry in hamilton(left, left_product))
        right_product = tuple(entry // 2 for entry in hamilton(right, right_product))
    assert state == seed
    minus_one = (-2, 0, 0, 0)
    assert left_product == right_product and left_product in (one, minus_one)
    print('A modulo-six projective guard cycle uses every address and returns exactly.')


def control_primes(count):
    values = []
    candidate = 5
    while len(values) < count:
        if all(candidate % divisor for divisor in range(2, isqrt(candidate) + 1)):
            values.append(candidate)
        candidate += 2
    return values


def first_enabled(rules, state):
    for index, (source, destination, multiplier, side) in enumerate(rules):
        product = (hamilton(multiplier, state) if side == 'left'
                   else hamilton(state, multiplier))
        numerator = tuple(destination * entry for entry in product)
        denominator = 2 * source
        if all(entry % denominator == 0 for entry in numerator):
            yield index, tuple(entry // denominator for entry in numerator)


def verify_tagged_scan(tags, scan_order, require_unique):
    chronological_rules = []
    for j, address in enumerate(ORDERED_ADDRESSES):
        left = letters[address // 8]
        right = conjugate(letters[address % 8])
        chronological_rules.append((tags[2 * j], tags[2 * j + 1], left, 'left'))
        chronological_rules.append((tags[2 * j + 1], tags[(2 * j + 2) % len(tags)], right, 'right'))
    rules = [chronological_rules[index] for index in scan_order]
    seed = (0, 1, 1, 4)
    payload = seed
    initial = tuple(tags[0] * entry for entry in seed)
    state = initial
    seen = set()
    maximum_coordinate = 0
    for source_stage, (_, destination, multiplier, side) in enumerate(chronological_rules):
        assert state not in seen
        seen.add(state)
        maximum_coordinate = max(maximum_coordinate, *(abs(entry) for entry in state))
        product = (hamilton(multiplier, payload) if side == 'left'
                   else hamilton(payload, multiplier))
        assert all(entry % 2 == 0 for entry in product)
        payload = tuple(entry // 2 for entry in product)
        expected = tuple(destination * entry for entry in payload)
        enabled = list(first_enabled(rules, state))
        assert enabled[0] == (scan_order.index(source_stage), expected)
        if require_unique:
            assert len(enabled) == 1
        state = enabled[0][1]
    assert payload == seed and state == initial and len(seen) == 128
    return maximum_coordinate


if __name__ == '__main__':
    alphabet = count_guards(product(letters, repeat=2))
    carrier = count_guards((a,b) for a,b in product(units, repeat=2)
                           if a > tuple(-entry for entry in a))
    one = axial[1]
    chiral = count_guards([(one,u) for u in letters] + [(u,one) for u in letters])
    assert alphabet == {'full': 32, 'even': 32}, alphabet
    assert carrier == {'full': 96, 'even': 192}, carrier
    assert chiral == {'even': 16}, chiral
    print('All modulo-four residues checked.')
    print(dict(alphabet), dict(carrier), dict(chiral))

    matrices = list(lattice_matrices())
    maxima = []
    for modulus in range(1, 7):
        sizes = [address_count(matrices, modulus, state)
                 for state in product(range(modulus), repeat=4)]
        maxima.append((max(x for x, _ in sizes), max(y for _, y in sizes)))
    assert maxima == [(1, 1), (12, 12), (31, 16), (54, 48), (54, 48), (64, 64)], maxima
    assert address_count(matrices, 6, lattice_coordinates((0, 1, 1, 4))) == (64, 64)
    print('Signed and sign-identified maxima for modulus one through six:', maxima)

    verify_cycle()
    distinct_tags = control_primes(128)
    verify_tagged_scan(distinct_tags, list(reversed(range(128))), require_unique=True)
    power_tags = [prime**exponent for exponent in range(1, 65) for prime in (3, 5)]
    descending_by_side = list(reversed(range(0, 128, 2))) + list(reversed(range(1, 128, 2)))
    verify_tagged_scan(power_tags, descending_by_side, require_unique=False)
    print('Both exact first-enabled chiral FRACTRAN scans have period 128.')

    high_exponents = (63, 66, 70, 75, 81, 88)
    optimal_tags = [tag for i, a in enumerate(high_exponents, 1)
                    for tag in (3**a, 3**i, 5**i)]
    optimal_tags.extend(tag for i in range(7, 61) for tag in (3**i, 5**i))
    optimal_tags.extend((3**61, 1))
    thresholds = [source // gcd(source, destination)
                  for source, destination in zip(optimal_tags, optimal_tags[1:] + optimal_tags[:1])]
    optimal_order = sorted(range(len(thresholds)), key=lambda i: thresholds[i], reverse=True)
    assert max(optimal_tags) == 3**88 and 5**60 < 3**88 < 5**61
    assert verify_tagged_scan(optimal_tags, optimal_order, require_unique=False) == 3**89
    print('The minimum pure-prime state height is 3**89, which has 142 bits.')

    mixed_tags = []
    three_offset = 0
    mixed_five_exponents = {1: 0, 2: 0, 3: 0}
    mixed_groups = (1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 2, 3, 3, 2, 3, 2)
    for i in range(1, 56):
        mixed_three_exponent = mixed_groups[i-1] if i <= len(mixed_groups) else 0
        three_offset += mixed_three_exponent
        mixed_tags.append(3**(i + three_offset))
        if mixed_three_exponent:
            mixed_five_exponents[mixed_three_exponent] += i + 1
            mixed_tags.append(3**mixed_three_exponent * 5**mixed_five_exponents[mixed_three_exponent])
        mixed_tags.append(5**i)
    mixed_tags.extend((3**(56 + three_offset), 1))

    def threshold_priority(threshold):
        three_exponent = 0
        while threshold % 3 == 0:
            three_exponent += 1
            threshold //= 3
        return three_exponent > 0 and threshold > 1, three_exponent, threshold

    mixed_thresholds = [source // gcd(source, destination)
                        for source, destination in zip(mixed_tags, mixed_tags[1:] + mixed_tags[:1])]
    mixed_order = sorted(range(len(mixed_thresholds)),
                         key=lambda i: threshold_priority(mixed_thresholds[i]), reverse=True)
    assert len(mixed_tags) == len(set(mixed_tags)) == 128
    assert max(mixed_tags) == 3**82
    assert 3**83 < 3 * 5**56
    assert verify_tagged_scan(mixed_tags, mixed_order, require_unique=False) == 3**83
    print('The mixed-prime cycle has maximum coordinate 3**83, which has 132 bits.')
