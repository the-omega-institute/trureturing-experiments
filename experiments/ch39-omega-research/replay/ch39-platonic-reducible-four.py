"""Exact character replay for reducible platonic qubit and four-cell carriers."""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import product


ZERO = (0, 0)
ONE = (1, 0)


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def scale(value, scalar):
    return value[0] * scalar, value[1] * scalar


def multiply(left, right, radicand):
    a, b = left
    c, d = right
    return a * c + radicand * b * d, a * d + b * c


def quaternion_product(left, right, radicand):
    indices = ((0, 1, 2, 3), (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0))
    signs = ((1, -1, -1, -1), (1, 1, 1, -1), (1, -1, 1, 1), (1, 1, -1, 1))
    return tuple(
        sum_field(
            scale(multiply(left[j], right[k], radicand), sign)
            for j, (k, sign) in enumerate(zip(row, sign_row))
        )
        for row, sign_row in zip(indices, signs)
    )


def sum_field(values):
    total = ZERO
    for value in values:
        total = add(total, value)
    return total


def rational_quaternion(*coordinates):
    return tuple((value, 0) for value in coordinates)


IDENTITY = rational_quaternion(1, 0, 0, 0)
HALF_TURN = rational_quaternion(0, 1, 0, 0)
THIRD_TURN = rational_quaternion(*([F(1, 2)] * 4))


def binary_group(name, radicand):
    quarter = ((0, F(1, 2)), ZERO, ZERO, (0, F(1, 2)))
    fifth = ((F(1, 4), F(1, 4)), (F(-1, 4), F(1, 4)), (F(1, 2), 0), ZERO)
    generators = {
        "A4": (HALF_TURN, THIRD_TURN),
        "S4": (HALF_TURN, THIRD_TURN, quarter),
        "A5": (HALF_TURN, THIRD_TURN, fifth),
    }[name]
    order = {"A4": 24, "S4": 48, "A5": 120}[name]
    modulus, increments = {
        "A4": (3, (0, 1)),
        "S4": (2, (0, 0, 1)),
        "A5": (1, (0, 0, 0)),
    }[name]
    seen = {IDENTITY: 0}
    pending = [IDENTITY]
    for left in pending:
        for right, increment in zip(generators, increments):
            value = quaternion_product(left, right, radicand)
            phase = (seen[left] + increment) % modulus
            if value in seen:
                assert seen[value] == phase, (name, "character relation")
            else:
                seen[value] = phase
                pending.append(value)
                assert len(seen) <= order, (name, "binary closure")
    assert len(seen) == order
    for value, phase in seen.items():
        assert seen[tuple(scale(entry, -1) for entry in value)] == phase
        assert sum_field(multiply(entry, entry, radicand) for entry in value) == ONE
    verify_rotations(name, radicand, seen)
    return seen


def verify_rotations(name, radicand, group):
    if name == "A4":
        vertices = {((x, 0), (y, 0), (x * y, 0)) for x, y in product((-1, 1), repeat=2)}
    elif name == "S4":
        vertices = {
            tuple((sign if coordinate == axis else 0, 0) for coordinate in range(3))
            for axis, sign in product(range(3), (-1, 1))
        }
    else:
        vertices = set()
        for a, b in product((-1, 1), repeat=2):
            vertex = (ZERO, (a, 0), (F(b, 2), F(b, 2)))
            vertices.update(vertex[i:] + vertex[:i] for i in range(3))

    ordered_vertices = sorted(vertices)
    actions = set()
    traces = Counter()
    for quaternion in group:
        inverse = (quaternion[0],) + tuple(scale(entry, -1) for entry in quaternion[1:])
        images = []
        for vertex in ordered_vertices:
            left = quaternion_product(quaternion, (ZERO,) + vertex, radicand)
            image = quaternion_product(left, inverse, radicand)
            assert image[0] == ZERO and image[1:] in vertices
            images.append(image[1:])
        actions.add(tuple(images))
        trace = scale(quaternion[0], 2)
        traces[add(multiply(trace, trace, radicand), (-1, 0))] += 1
    assert len(actions) * 2 == len(group)
    expected = {
        "A4": {(3, 0): 1, (-1, 0): 3, ZERO: 8},
        "S4": {(3, 0): 1, (-1, 0): 9, ZERO: 8, ONE: 6},
        "A5": {(3, 0): 1, (-1, 0): 15, ZERO: 20, (F(1, 2), F(1, 2)): 12,
               (F(1, 2), F(-1, 2)): 12},
    }[name]
    assert traces == Counter({trace: 2 * count for trace, count in expected.items()})


# Columns are pointwise traces before multiplication by a phase. A term
# consists of such a column and a column of exponents of a primitive root.
# A direct sum is a tuple of terms.
class CharacterTable:
    def __init__(self, radicand, modulus, points):
        self.radicand = radicand
        self.modulus = modulus
        self.points = tuple(points)
        self.no_phase = (0,) * len(self.points)

    def real(self, values):
        return ((tuple(values), self.no_phase),)

    def phase(self, exponents):
        values = (ONE,) * len(self.points)
        return ((values, tuple(exponents)),)

    def product(self, left, right):
        return tuple(
            (
                tuple(multiply(a, b, self.radicand) for a, b in zip(left_trace, right_trace)),
                tuple(a + b for a, b in zip(left_phase, right_phase)),
            )
            for left_trace, left_phase in left
            for right_trace, right_phase in right
        )

    def reduce(self, coefficients):
        # Bases of Q[z]/Phi_m(z) in degree at most one, for m=2,3,4.
        if self.modulus == 2:
            a, b = coefficients
            return add(a, scale(b, -1)), ZERO
        if self.modulus == 3:
            a, b, c = coefficients
            return add(a, scale(c, -1)), add(b, scale(c, -1))
        a, b, c, d = coefficients
        return add(a, scale(c, -1)), add(b, scale(d, -1))

    def value(self, character, index):
        coefficients = [ZERO] * self.modulus
        for trace, phase in character:
            power = phase[index] % self.modulus
            coefficients[power] = add(coefficients[power], trace[index])
        return self.reduce(coefficients)

    def point_norm(self, character, index):
        coefficients = [ZERO] * self.modulus
        for left_trace, left_phase in character:
            for right_trace, right_phase in character:
                power = (left_phase[index] - right_phase[index]) % self.modulus
                value = multiply(left_trace[index], right_trace[index], self.radicand)
                coefficients[power] = add(coefficients[power], value)
        return self.reduce(coefficients)

    def inner(self, left, right):
        coefficients = [ZERO] * self.modulus
        for left_trace, left_phase in left:
            for right_trace, right_phase in right:
                for a, b, m, n in zip(left_trace, right_trace, left_phase, right_phase):
                    power = (m - n) % self.modulus
                    coefficients[power] = add(coefficients[power], multiply(a, b, self.radicand))
        total, imaginary = self.reduce(coefficients)
        norm, remainder = divmod(total[0], len(self.points))
        assert total[1] == 0 and imaginary == ZERO and remainder == 0
        return int(norm)


class Witnesses:
    def __init__(self, name):
        self.name = name
        self.radicand = 5 if name == "A5" else 2
        self.group = binary_group(name, self.radicand)
        self.order = len(self.group) // 2
        self.rows = []

    def check(self, label, cell, joint, expected, *, phase_order=2, independent=None,
              spectator_order=1, expected_kernel=1):
        # Binary Q8 is the independent doublet factor. Its defining trace
        # is 2 at +1, -2 at -1, and zero at the six pure quaternions.
        independent_traces = {
            None: (1,),
            "Q8": (2, -2, 0, 0, 0, 0, 0, 0),
            "A4": (3, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0),
        }[independent]
        points = tuple(product(self.group, independent_traces, range(spectator_order)))
        table = CharacterTable(self.radicand, phase_order, points)
        times = table.product
        x = [scale(quaternion[0], 2) for quaternion, _, _ in points]
        t = [add(multiply(trace, trace, self.radicand), (-1, 0)) for trace in x]
        one = table.real(ONE for _ in points)
        v = table.real(x)
        triplet = table.real(t)
        cube = table.real(
            multiply(trace, add(rotation_trace, (-1, 0)), self.radicand)
            for trace, rotation_trace in zip(x, t)
        )
        w = table.real((trace, 0) for _, trace, _ in points)
        outer = table.real((a, -b) for a, b in t)
        phase = table.phase(index for _, _, index in points)
        descended = table.phase(self.group[q] for q, _, _ in points)
        phase_squared = times(phase, phase)
        names = {
            "1": one, "V": v, "T": triplet, "S": cube, "W": w, "U": w, "outer": outer,
            "Vprime": table.real((a, -b) for a, b in x),
            "c": phase, "c2": phase_squared, "c3": times(phase_squared, phase),
            "d": descended, "d2": times(descended, descended),
        }

        def character(label):
            value = one
            for factor in label.split("*"):
                value = times(value, names[factor])
            return value

        cell_blocks = tuple(map(character, cell))
        assert all(table.inner(block, block) == 1 for block in cell_blocks)
        assert table.inner(v, v) == table.inner(triplet, triplet) == 1

        cell_sum = sum(cell_blocks, ())
        joint_sum = times(v, cell_sum)
        constituents = tuple(map(character, joint))
        assert all(table.inner(term, term) == 1 for term in constituents)
        constituent_sum = sum(constituents, ())
        for index in range(len(points)):
            assert table.value(joint_sum, index) == table.value(constituent_sum, index), label

        remaining = list(range(len(constituents)))
        blocks = []
        while remaining:
            first, *rest = remaining
            equal = [index for index in rest if table.inner(constituents[first], constituents[index]) == 1]
            remaining = [index for index in rest if index not in equal]
            # The identity is the first point in the product.
            degree, radical = table.value(constituents[first], 0)
            assert radical == ZERO and degree[1] == 0
            multiplicity = len(equal) + 1
            blocks.append((multiplicity, int(degree[0]) * multiplicity))
        assert sorted(blocks) == sorted(expected), (self.name, label, blocks)
        assert table.inner(joint_sum, joint_sum) == sum(size * size for size, _ in blocks)
        assert sum(rank for _, rank in blocks) == 8

        scalar = ((16, 0), ZERO)
        cell_kernel = 0
        joint_kernel = 0
        for index, (quaternion, _, _) in enumerate(points):
            if table.point_norm(cell_sum, index) == scalar:
                cell_kernel += 1
                if quaternion[0] in (ONE, (-1, 0)):
                    joint_kernel += 1
        order, remainder = divmod(len(points), joint_kernel)
        assert remainder == 0 and order == self.order * expected_kernel
        cell_order, remainder = divmod(len(points), cell_kernel)
        assert remainder == 0
        self.rows.append({
            "qubit": self.name,
            "witness": label,
            "joint_projective_order": order,
            "cell_projective_order": cell_order,
            "qubit_kernel_order": expected_kernel,
            "matrix_size_and_support_rank": sorted(blocks),
            "commutant_dimension": sum(size * size for size, _ in blocks),
        })

    def pairs(self):
        self.check("22 same graph", ("V", "V"), ("1", "T", "1", "T"), [(2, 2), (2, 6)])
        self.check("22 graph with independent relative sign", ("V", "V*c"),
                   ("1", "T", "c", "T*c"), [(1, 1), (1, 1), (1, 3), (1, 3)],
                   spectator_order=2, expected_kernel=2)
        if self.name == "A4":
            self.check("22 graph with descended cubic twist", ("V", "V*d"),
                       ("1", "T", "d", "T*d"), [(1, 1), (1, 1), (2, 6)], phase_order=3)
        if self.name == "S4":
            self.check("22 graph with descended sign", ("V", "V*d"),
                       ("1", "T", "d", "T*d"), [(1, 1), (1, 1), (1, 3), (1, 3)])
        if self.name == "A5":
            self.check("22 matched and opposite-angle icosahedral doublets", ("V", "Vprime"),
                       ("1", "T", "V*Vprime"), [(1, 1), (1, 3), (1, 4)])
            self.check("22 repeated opposite-angle icosahedral doublet", ("Vprime", "Vprime"),
                       ("V*Vprime", "V*Vprime"), [(2, 8)])
        self.check("22 one graph and one independent doublet", ("V", "W"),
                   ("1", "T", "V*W"), [(1, 1), (1, 3), (1, 4)],
                   independent="Q8", expected_kernel=8)
        self.check("22 independent repeated doublet", ("W", "W"),
                   ("V*W", "V*W"), [(2, 8)], independent="Q8", expected_kernel=4)
        self.check("22 independent doublets with relative sign", ("W", "W*c"),
                   ("V*W", "V*W*c"), [(1, 4), (1, 4)], independent="Q8",
                   spectator_order=2, expected_kernel=8)

    def pair_and_lines(self):
        self.check("211 graph quotient with equal lines", ("V", "1", "1"),
                   ("1", "T", "V", "V"), [(1, 1), (1, 3), (2, 4)], expected_kernel=2)
        self.check("211 graph quotient with independent line sign", ("V", "1", "c"),
                   ("1", "T", "V", "V*c"), [(1, 1), (1, 2), (1, 2), (1, 3)],
                   spectator_order=2, expected_kernel=4)
        if self.name != "A5":
            self.check("211 graph quotient with descended line twist", ("V", "1", "d"),
                       ("1", "T", "V", "V*d"), [(1, 1), (1, 2), (1, 2), (1, 3)],
                       phase_order=3 if self.name == "A4" else 2, expected_kernel=2)
        self.check("211 independent doublet with equal lines", ("W", "1", "1"),
                   ("V*W", "V", "V"), [(1, 4), (2, 4)], independent="Q8", expected_kernel=8)
        self.check("211 independent doublet with distinct lines", ("W", "1", "c"),
                   ("V*W", "V", "V*c"), [(1, 2), (1, 2), (1, 4)], independent="Q8",
                   spectator_order=2, expected_kernel=16)
        if self.name == "A5":
            self.check("211 opposite-angle icosahedral doublet with equal lines",
                       ("Vprime", "1", "1"), ("V*Vprime", "V", "V"),
                       [(1, 4), (2, 4)], expected_kernel=2)

    def lines(self):
        for blocks, phases, order in (
            ((4,), ("1", "1", "1", "1"), 1),
            ((3, 1), ("1", "1", "1", "c"), 2),
            ((2, 2), ("1", "1", "c", "c"), 2),
            ((2, 1, 1), ("1", "1", "c", "c2"), 3),
            ((1, 1, 1, 1), ("1", "c", "c2", "c3"), 4),
        ):
            self.check(
                "1111 line multiplicities " + "+".join(map(str, blocks)),
                phases, tuple("V*" + phase for phase in phases),
                [(size, 2 * size) for size in blocks],
                phase_order=max(2, order), spectator_order=order, expected_kernel=order,
            )

    def triplet_and_line(self):
        if self.name == "A4":
            self.check("31 matched triplet", ("T", "1"), ("V", "V*d", "V*d2", "V"),
                       [(2, 4), (1, 2), (1, 2)], phase_order=3)
            self.check("31 matched triplet with independent cubic twist", ("T*c", "1"),
                       ("V*c", "V*d*c", "V*d2*c", "V"),
                       [(1, 2)] * 4, phase_order=3, spectator_order=3, expected_kernel=3)
        else:
            self.check("31 matched triplet", ("T", "1"), ("V", "S", "V"),
                       [(2, 4), (1, 4)])
            self.check("31 matched triplet with independent relative sign", ("T*c", "1"),
                       ("V*c", "S*c", "V"), [(1, 2), (1, 2), (1, 4)],
                       spectator_order=2, expected_kernel=2)
        if self.name == "A5":
            self.check("31 outer triplet", ("outer", "1"), ("V*outer", "V"),
                       [(1, 6), (1, 2)])
        self.check("31 independent triplet", ("U", "1"), ("V*U", "V"),
                   [(1, 6), (1, 2)], independent="A4", expected_kernel=12)


def main():
    rows = []
    for name in ("A4", "S4", "A5"):
        replay = Witnesses(name)
        replay.pairs()
        replay.pair_and_lines()
        replay.lines()
        replay.triplet_and_line()
        rows.extend(replay.rows)
    assert len(rows) == 59
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
