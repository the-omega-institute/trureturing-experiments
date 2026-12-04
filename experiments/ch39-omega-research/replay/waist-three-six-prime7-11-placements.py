"""Compare transport, phase and the signed joint invariant at primes 7 and 11."""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path


SEVEN = {
    (1,), (2,), (3,), (4,), (5,), (6,),
    (1, 2), (1, 4), (2, 3), (3, 4), (3, 6), (4, 5), (5, 6),
    (1, 2, 3), (1, 2, 5), (2, 3, 4), (2, 5, 6), (3, 4, 5), (4, 5, 6),
}
ELEVEN = {(position,) for position in range(1, 7)}


def check_prime(prime, valuation, expected, geometry, core):
    turn = core["TURN"]
    quaternion_product = core["quaternion_product"]
    identity_joint = core["IDENTITY_JOINT"]
    inverse_two = pow(2, -1, prime)

    def reduce(value, modulus=prime):
        return value.numerator * pow(value.denominator, -1, modulus) % modulus

    def matrix_product(left, right, modulus=prime):
        return tuple(sum(left[row+k]*right[3*k+col] for k in range(3)) % modulus
                     for row in (0, 3, 6) for col in range(3))

    def phase_product(left, right, modulus=prime):
        a, b = left
        c, d = right
        return (a*c-b*d) % modulus, (a*d+b*c) % modulus

    def normal(frame):
        return tuple(frame[row+2] for row in (0, 3, 6))

    def transform_vector(frame, vector):
        return tuple(sum(frame[row+k]*vector[k] for k in range(3)) % prime for row in (0, 3, 6))

    @lru_cache(maxsize=8192)
    def joint_product(left, right):
        rr = quaternion_product(left[0], right[0])
        ii = quaternion_product(left[1], right[1])
        ri = quaternion_product(left[0], right[1])
        ir = quaternion_product(left[1], right[0])
        return tuple((a-b) % prime for a, b in zip(rr, ii)), tuple((a+b) % prime for a, b in zip(ri, ir))

    @lru_cache(maxsize=512)
    def factor(cosine, sine, axis, sign):
        real = ((inverse_two*(1+cosine)) % prime, *(inverse_two*sine*x % prime for x in axis))
        imag = ((-inverse_two*sign*sine) % prime, *(inverse_two*sign*(cosine-1)*x % prime for x in axis))
        return real, imag

    @lru_cache(maxsize=8192)
    def transform(frame, joint):
        return tuple((q[0], *transform_vector(frame, q[1:])) for q in joint)

    def rank(columns):
        basis = {}
        for column in columns:
            reduced = tuple(value % prime for value in column)
            for pivot, vector in sorted(basis.items()):
                multiplier = reduced[pivot]
                reduced = tuple((x-multiplier*y) % prime for x, y in zip(reduced, vector))
            pivot = next((index for index, value in enumerate(reduced) if value), None)
            if pivot is not None:
                inverse = pow(reduced[pivot], -1, prime)
                basis[pivot] = tuple(value*inverse % prime for value in reduced)
        return len(basis)

    def solutions(columns, residual):
        rows = [list(row) + [value] for row, value in zip(zip(*columns, strict=True), residual, strict=True)]
        pivots = []
        for index in range(6):
            row = len(pivots)
            pivot = next((j for j in range(row, len(rows)) if rows[j][index] % prime), None)
            if pivot is None:
                continue
            rows[row], rows[pivot] = rows[pivot], rows[row]
            inverse = pow(rows[row][index], -1, prime)
            rows[row] = [entry*inverse % prime for entry in rows[row]]
            for other in range(len(rows)):
                if other != row:
                    multiplier = rows[other][index]
                    rows[other] = [(a-multiplier*b) % prime for a, b in zip(rows[other], rows[row])]
            pivots.append(index)
        if any(not any(row[:-1]) and row[-1] % prime for row in rows):
            return
        free = [index for index in range(6) if index not in pivots]
        for values in product(range(prime), repeat=len(free)):
            result = [0]*6
            for index, value in zip(free, values, strict=True):
                result[index] = value
            for row, pivot in zip(rows, pivots):
                result[pivot] = (row[-1]-sum(row[index]*result[index] for index in free)) % prime
            yield result

    circle = []
    lifted_circle = {}
    for numerator, denominator in [*((value, 1) for value in range(prime)), (1, 0)]:
        square = numerator**2 + denominator**2
        rational_cosine = Fraction(denominator**2 - numerator**2, square)
        rational_sine = Fraction(2*numerator*denominator, square)
        cosine, sine = reduce(rational_cosine), reduce(rational_sine)
        lifted_circle[cosine, sine] = reduce(rational_cosine, prime**2), reduce(rational_sine, prime**2)
        rotation = (cosine, -sine % prime, 0, sine, cosine, 0, 0, 0, 1)
        circle.append((rotation, matrix_product(rotation, turn), cosine, sine))

    def half_words(final_turn):
        table = defaultdict(lambda: defaultdict(set))
        for first, second, third in product(circle, repeat=3):
            edges = first, second, third
            zero_positions = tuple(index for index, edge in enumerate(edges) if edge[2] == 0)
            if len(zero_positions) > valuation:
                continue
            prefix = matrix_product(first[1], second[1])
            frame = matrix_product(prefix, third[1] if final_turn else third[0])
            normals = (0, 0, 1), normal(first[1]), normal(prefix)
            for signs in product((-1, 1), repeat=3):
                phase, joint = (1, 0), identity_joint
                for edge, axis, sign in zip(edges, normals, signs, strict=True):
                    cosine, sine = edge[2:]
                    phase = phase_product(phase, (cosine, sign*sine))
                    joint = joint_product(factor(cosine, sine, axis, sign), joint)
                points = tuple(edge[2:] for edge in edges)
                table[frame][phase].add((zero_positions, joint, normals, signs, points))
        return table

    def lift_triple(points, positions, columns, signs, frame_target, phase_target, reset_unit):
        modulus = prime**2
        edges = tuple(lifted_circle[point] for point in points)
        frame, phase = (1, 0, 0, 0, 1, 0, 0, 0, 1), (1, 0)
        for index, ((cosine, sine), sign) in enumerate(zip(edges, signs, strict=True)):
            rotation = (cosine, -sine, 0, sine, cosine, 0, 0, 0, 1)
            frame = matrix_product(frame, rotation, modulus)
            if index < 5:
                frame = matrix_product(frame, turn, modulus)
            phase = phase_product(phase, (cosine, sign*sine), modulus)
        defect = matrix_product(frame_target, core["transpose"](frame), modulus)
        phase_defect = phase_product(phase_target, (phase[0], -phase[1]), modulus)
        residual = tuple(defect[index]//prime for index in (7, 2, 3)) + (phase_defect[1]//prime,)
        for digits in solutions(columns, residual):
            coefficients = [(cosine-prime*sine*digit) % modulus if index in positions else cosine
                            for index, ((cosine, sine), digit) in enumerate(zip(edges, digits, strict=True), 1)]
            units = [cosine//prime % prime if index in positions else cosine % prime
                     for index, cosine in enumerate(coefficients, 1)]
            if prod(units) % prime != reset_unit:
                continue
            reset_row = (-sine*pow(unit, -1, prime)*reset_unit if index in positions else 0
                         for index, ((_, sine), unit) in enumerate(zip(edges, units, strict=True), 1))
            if rank(column + (entry,) for column, entry in zip(columns, reset_row, strict=True)) == 5:
                return True
        return False

    left, right = half_words(True), half_words(False)
    for target in (4, 6):
        model, path, cosines, incoming, outgoing, _, _ = geometry(target)
        dot, cross = model["dot"], model["cross"]
        start, finish = path[0], path[-1]
        initial = start, cross(start, incoming), tuple(-x for x in incoming)
        last_tangent = tuple(-x for x in outgoing)
        final = finish, last_tangent, cross(finish, last_tangent)
        target_frame = tuple(reduce(dot(x, y)) for x in initial for y in final)
        target_frame_high = tuple(reduce(dot(x, y), prime**2) for x in initial for y in final)
        reset = prod(cosines)
        assert reset.denominator % prime
        assert reset.numerator % prime**valuation == 0
        assert reset.numerator % prime**(valuation+1) != 0
        target_phase, target_phase_high, target_joint = (1, 0), (1, 0), identity_joint
        for x, y, cosine in zip(path[:-1], path[1:], cosines, strict=True):
            square = 1-cosine*cosine
            sine = Fraction(isqrt(square.numerator), isqrt(square.denominator))
            assert sine*sine == square
            axis = tuple(reduce(dot(cross(x, y), basis) / sine) for basis in initial)
            target_phase = phase_product(target_phase, (reduce(cosine), reduce(sine)))
            target_phase_high = phase_product(target_phase_high, (reduce(cosine, prime**2), reduce(sine, prime**2)), prime**2)
            target_joint = joint_product(factor(reduce(cosine), reduce(sine), axis, 1), target_joint)

        compatible = set()
        full_rank = set()
        triple_lifts = set()
        for frame, phases in left.items():
            complement = right.get(matrix_product(core["transpose"](frame), target_frame), {})
            for (real, imag), choices in phases.items():
                needed = phase_product((real, -imag), target_phase)
                pairs = product(choices, complement.get(needed, ()))
                for first, second in pairs:
                    prefix, left_joint, left_axes, left_signs, left_points = first
                    suffix, right_joint, right_axes, right_signs, right_points = second
                    positions = tuple(index+1 for index in prefix) + tuple(index+4 for index in suffix)
                    if not 1 <= len(positions) <= valuation:
                        continue
                    if joint_product(transform(frame, right_joint), left_joint) != target_joint:
                        continue
                    compatible.add(positions)
                    axes = left_axes + tuple(transform_vector(frame, axis) for axis in right_axes)
                    signs = left_signs + right_signs
                    columns = tuple(axis + (sign,) for axis, sign in zip(axes, signs, strict=True))
                    if len(positions) <= 2 and positions not in full_rank:
                        if rank(column for index, column in enumerate(columns, 1) if index not in positions) == 4:
                            full_rank.add(positions)
                    if len(positions) == 3 and positions not in triple_lifts:
                        reset_unit = (reset.numerator//prime**3)*pow(reset.denominator, -1, prime) % prime
                        if lift_triple(left_points+right_points, positions, columns, signs,
                                       target_frame_high, target_phase_high, reset_unit):
                            triple_lifts.add(positions)
        assert compatible == expected
        print(f"Target {target} at {prime}: {len(compatible)} divisibility patterns survive.")
        if valuation == 1:
            assert full_rank == expected
            print(f"Target {target} at {prime}: {len(full_rank)} positions give full-rank lifts.")
        else:
            assert full_rank == {positions for positions in expected if len(positions) <= 2}
            assert triple_lifts == {positions for positions in expected if len(positions) == 3}
            print(f"Target {target} at {prime}: {len(full_rank)} patterns have rank four away from all nonunit edges.")
            print(f"Target {target} at {prime}: all {len(triple_lifts)} triple patterns give full-rank lifts.")


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    geometry = run_path(str(root / "waist-three-six-all-clock-sectors.py"))["target_geometry"]
    core = run_path(str(root / "waist-three-six-mod27-allocations.py"))
    check_prime(7, 3, SEVEN, geometry, core)
    check_prime(11, 1, ELEVEN, geometry, core)
