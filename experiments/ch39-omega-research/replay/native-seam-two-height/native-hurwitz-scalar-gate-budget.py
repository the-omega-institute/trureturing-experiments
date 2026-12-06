"""Exact scalar query budgets for the 64 bilateral gates on Hurwitz preparations."""

from collections import Counter, defaultdict
from functools import cache
from fractions import Fraction
from itertools import combinations, product
from math import comb


def multiply(a, b):
    w, x, y, z = a
    s, i, j, k = b
    return (w*s-x*i-y*j-z*k, w*i+x*s+y*k-z*j,
            w*j-x*k+y*s+z*i, w*k+x*j-y*i+z*s)


def conjugate(q):
    w, x, y, z = q
    return w, -x, -y, -z


def gate_pairs():
    vertices = tuple((1, *triple) for triple in product((-1, 1), repeat=3))
    return tuple(product(vertices, repeat=2))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def native_core():
    axes = [tuple(2*int(i == j) for i in range(4)) for j in range(4)]
    return axes + [(1, *triple) for triple in product((-1, 1), repeat=3)]


def signatures(core, gates):
    outputs = [[multiply(multiply(a, q), conjugate(b)) for a, b in gates] for q in core]
    readings = {}
    for input_index, ref_index in product(range(12), repeat=2):
        ref = core[ref_index]
        vals = []
        for output in outputs[input_index]:
            overlap = dot(ref, output)
            # Actual input/reference have denominator 2 and the gate factors
            # contribute another denominator 4. Store four times fidelity.
            assert abs(overlap) in (0, 8, 16)
            vals.append(overlap*overlap//64)
        readings[input_index, ref_index] = tuple(vals)
    return readings


def check_rational_witnesses():
    gates = gate_pairs()
    p, first, reference = (1, 2, 3, 11), (1, 2, 4, 8), (6, 7, 10, 10)
    self_reads, split_reads, other_reads = [], [], []
    for a, b in gates:
        out = multiply(multiply(a, p), conjugate(b))
        self_reads.append(abs(dot(p, out)))
        split_reads.append(Fraction(out[0]**2+out[1]**2, 16*dot(p, p)))
        other = multiply(multiply(a, first), conjugate(b))
        other_reads.append(Fraction(dot(reference, other)**2, 16*dot(reference, reference)*dot(first, first)))
    assert len(set(self_reads)) == 32
    assert all(self_reads[g] == self_reads[63-g] for g in range(32))
    assert min(abs(split_reads[g]-split_reads[63-g]) for g in range(32)) == Fraction(1, 45)
    ordered = sorted(other_reads)
    assert min(b-a for a, b in zip(ordered, ordered[1:])) == Fraction(1, 6460)
    assert abs(other_reads[19]-other_reads[46]) == Fraction(1, 6460)


def minimum_weight(number, bits):
    total = 0
    for weight in range(bits+1):
        count = min(number, comb(bits, weight))
        number -= count
        total += weight*count
    assert number == 0
    return total


def adaptive_search(query_masks, grades):
    @cache
    def possible(state, depth):
        count = state.bit_count()
        if count <= 1:
            return True
        # A state in one grade has at most two outcomes on any query.
        branching = 2 if any(state & grade == state for grade in grades) else 3
        if count > branching**depth:
            return False
        partitions = set()
        for masks in query_masks:
            children = tuple(sorted((state & mask for mask in masks if state & mask),
                                    key=lambda part: (-part.bit_count(), part)))
            if len(children) > 1:
                partitions.add(children)
        order = lambda parts: (tuple(part.bit_count() for part in parts), parts)
        return any(all(possible(part, depth-1) for part in children)
                   for children in sorted(partitions, key=order))

    return possible


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def zero_grade_has_no_eight_nonzero_signatures(readings):
    # The reference/input coordinate change in the proof lets us fix (0, 0).
    initial = readings[0, 0]
    eligible = [i for i, value in enumerate(initial) if value != 1]
    tests = [row for row in readings.values() if all(row[i] != 1 for i in eligible)]
    assert tests[0] == initial and len(eligible) == 32 and len(tests) == 48
    memberships = [sum(1 << j for j, row in enumerate(tests) if row[i] == 4)
                   for i in eligible]
    clauses = set(memberships) | {a ^ b for a, b in combinations(memberships, 2)}
    assert 0 not in clauses
    # After fixing the first query, keep only the unsatisfied hit requirements.
    clauses = sorted(clause for clause in clauses if not clause & 1)
    coverage = {1 << j: sum(1 << k for k, clause in enumerate(clauses) if clause >> j & 1)
                for j in range(1, len(tests))}
    visits = 0

    def can_hit(remaining, available, budget):
        nonlocal visits
        visits += 1
        if not remaining:
            return True
        if not budget or not available:
            return False
        best_cover = max((remaining & coverage[bit]).bit_count() for bit in bits(available))
        if remaining.bit_count() > budget*best_cover:
            return False
        options = available
        for bit in bits(remaining):
            options_here = clauses[bit.bit_length()-1] & available
            if not options_here:
                return False
            if options_here.bit_count() < options.bit_count():
                options = options_here
                if options.bit_count() == 1:
                    break
        candidates = sorted(bits(options), key=lambda bit: (-(coverage[bit] & remaining).bit_count(), bit))
        for option in candidates:
            # This branch chooses the first selected query of the current clause.
            available ^= option
            if can_hit(remaining & ~coverage[option], available, budget-1):
                return True
        return False

    assert len(clauses) == 280
    assert not can_hit((1 << len(clauses))-1, (1 << len(tests))-2, 7)
    return visits


def check_noisy_adaptive(readings, optimum):
    # In the middle error regime the only dependable answer is equality.
    grades = defaultdict(dict)
    for query, row in readings.items():
        grade = sum(1 << i for i, value in enumerate(row) if value != 1)
        grades[grade][query] = sum(1 << i for i, value in enumerate(row) if value == 4)
    remaining_budget = optimum-12
    largest_suffix = 0
    excluded_suffixes = Counter()
    for index, grade in enumerate(sorted(grades, key=int.bit_count, reverse=True)):
        tests = grades[grade]
        yes_masks = set(tests.values())
        possible = adaptive_search([(grade ^ mask, mask) for mask in yes_masks], (grade,))
        assert grade.bit_count()//2 > 2**remaining_budget
        # Eleven consecutive non-equalities leave some grade tested at most
        # three times. Two tests leave too many; here check all triples.
        suffixes = {grade & ~(a | b | c) for a, b, c in combinations(yes_masks, 3)}
        for suffix in suffixes:
            if suffix.bit_count() <= 2**remaining_budget:
                assert not possible(suffix, remaining_budget)
                excluded_suffixes[suffix.bit_count()] += 1

        # Use one fixed input and all four references in the eligible coset.
        buckets = [mask for (input_index, _), mask in tests.items() if input_index == 0]
        assert len(buckets) == 4 and sum(buckets) == grade
        assert all(mask.bit_count() == grade.bit_count()//4 for mask in buckets)
        assert all(not (a & b) for a, b in combinations(buckets, 2))
        tail_budget = max(next(d for d in range(grade.bit_count()) if possible(mask, d))
                          for mask in buckets)
        time_through_bucket = 4*index + (3 if index == 2 else 4)
        largest_suffix = max(largest_suffix, time_through_bucket+tail_budget)
    assert excluded_suffixes and largest_suffix == optimum
    print(f"PASS binary adaptive optimum {optimum}, residual subsets {dict(sorted(excluded_suffixes.items()))}")


def check_bounded_fixed_64(readings, fixed):
    assert minimum_weight(17, 6) == 26 > 6*4  # Include the zero string.
    visits = zero_grade_has_no_eight_nonzero_signatures(readings)
    binary = [tuple(readings[q][gate] == 4 for q in fixed) for gate in range(64)]
    zero_labels = [gate for gate, values in enumerate(binary) if not any(values)]
    assert len(set(binary)) == 62 and len(zero_labels) == 3
    extras = next((a, b) for a, b in combinations(readings, 2)
                  if len({(readings[a][i] == 4, readings[b][i] == 4) for i in zero_labels}) == 3)
    extended = (*fixed, *extras)
    assert len({tuple(readings[q][gate] == 4 for q in extended) for gate in range(64)}) == 64
    print(f"PASS binary 64-gate optimum 22 with extra settings {extras}; {visits} lower-bound states")


def main():
    check_rational_witnesses()
    readings = signatures(native_core(), gate_pairs())
    all_gates = (1 << 64)-1
    query_masks = {}
    grades = defaultdict(set)
    for query, row in readings.items():
        masks = tuple(sum(1 << gate for gate, value in enumerate(row) if value == reply)
                      for reply in (0, 1, 4))
        query_masks.setdefault(masks, query)
        zero, outside, one = masks
        grades[zero | one].add(one)
        assert outside == all_gates ^ (zero | one)
    assert len(query_masks) == 72 and len(grades) == 3
    assert sorted(mask.bit_count() for mask in grades) == [16, 16, 32]
    a, b, c = grades
    assert a | b | c == all_gates and not (a & b or a & c or b & c)
    for eligible, yes_masks in grades.items():
        n = eligible.bit_count()
        assert len(yes_masks) == (48 if n == 32 else 12)
        assert all(mask.bit_count() == n//4 for mask in yes_masks)

    # With fewer bits pad to the claimed bound using repeated queries.
    assert minimum_weight(32, 7) == 58 > 7*8
    assert minimum_weight(16, 5) == 25 > 5*4
    fixed = ((9, 7), (9, 10), (10, 7), (10, 9), (10, 10), (11, 6), (11, 8), (11, 11),
             (4, 6), (4, 8), (4, 11), (5, 1), (5, 2), (5, 3),
             (4, 1), (4, 2), (4, 3), (5, 7), (5, 9), (5, 10))
    assert len({tuple(readings[q][gate] for q in fixed) for gate in range(64)}) == 64

    possible = adaptive_search(query_masks, grades)

    assert not possible(all_gates, 7)
    assert possible(all_gates, 8)

    def select_query(state, depth):
        for masks, query in query_masks.items():
            children = tuple(state & mask for mask in masks)
            if state not in children and all(possible(child, depth-1) for child in children):
                return query, masks
        raise AssertionError((state, depth))

    depths = Counter()
    for gate in range(64):
        state, depth = all_gates, 8
        while state.bit_count() > 1:
            assert depth > 0
            query, masks = select_query(state, depth)
            reply_index = (0, 1, 4).index(readings[query][gate])
            state &= masks[reply_index]
            depth -= 1
        assert state == 1 << gate
        depths[8-depth] += 1
    assert max(depths) == 8 and sum(depths.values()) == 64
    print("PASS 144 native probe settings, 72 partitions, 64 gates")
    print("Fixed optimum 20, adaptive optimum 8")
    print("Rational witness gaps 1/45 and 1/6460")
    print(f"Adaptive depths {dict(sorted(depths.items()))}")
    check_bounded_fixed_64(readings, fixed)
    check_noisy_adaptive(readings, 14)


def check_all_actions():
    core = native_core()
    readings = signatures(core, tuple(product(core, repeat=2)))
    grades = defaultdict(dict)
    for query, row in readings.items():
        eligible = sum(1 << label for label, value in enumerate(row) if value != 1)
        yes = sum(1 << label for label, value in enumerate(row) if value == 4)
        assert eligible.bit_count() == 48 and yes.bit_count() == 12
        grades[eligible][query] = yes
    a, b, c = grades
    assert a | b | c == (1 << 144)-1 and not (a & b or a & c or b & c)
    assert all(len(tests) == len(set(tests.values())) == 48 for tests in grades.values())
    assert minimum_weight(48, 8) == 97 > 8*12

    def projective_index(numerator):
        return next(i for i, point in enumerate(core)
                    if numerator in (tuple(2*x for x in point), tuple(-2*x for x in point)))

    base_fixed = ((9, 7), (9, 9), (9, 10), (10, 7), (10, 9), (10, 10),
                  (11, 6), (11, 8), (11, 11))
    rotor = core[4]
    fixed = []
    for _ in range(3):
        fixed.extend(base_fixed)
        base_fixed = tuple((p, projective_index(multiply(rotor, core[r]))) for p, r in base_fixed)
    assert len(fixed) == len(set(fixed)) == 27
    assert len({tuple(readings[q][label] for q in fixed) for label in range(144)}) == 144
    assert len({tuple(readings[q][label] == 4 for q in fixed) for label in range(144)}) == 144

    for grade, tests in grades.items():
        possible = adaptive_search([(grade ^ yes, yes) for yes in tests.values()], (grade,))
        assert not possible(grade, 7)
        assert possible(grade, 8)
    print("PASS 144 projective actions: fixed optimum 27, adaptive optimum 10, binary fixed optimum 27")
    check_noisy_adaptive(readings, 16)


if __name__ == "__main__":
    main()
    check_all_actions()
