"""Check the exact reflected baseline and first-order contradiction at zero cubic middle."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Rational

source = run_path(str(Path(__file__).with_name("native-waist-middle-collapse-pencil.py")))
rotations, I, z, D = (source[k] for k in ("ROTATIONS", "I", "GEN", "D"))
poly = source["pp"]


def verify_slopes(triple, metric, inverse_metric, seed, factor):
    H, K, R = (rotations[i] for i in triple)
    x, y, w, q = seed, H*seed, K*H*seed, R*seed
    a, c, p, k = y-x, w-y, q-x, w-q
    d = a+c
    middle_direction = inverse_metric*a.cross(c)
    pivot = next(i for i in range(3) if not poly(seed[i]).rem(factor).is_zero)
    free = [i for i in range(3) if i != pivot]

    for first_slot in (True, False):
        def constraint_derivatives(e, delta):
            start, first_end, final = e, H*e, K*(H*e+delta)
            compare_mid = R*e if first_slot else R*(e+H.T*delta)
            da, dc = first_end-start, final-first_end-delta
            dp, dk = compare_mid-start, final-compare_mid
            right = dp.dot(metric*k)+p.dot(metric*dk)
            area = da.cross(c)+a.cross(dc)+a.cross(delta)+delta.cross(c)-dp.cross(k)-p.cross(dk)
            clock = a.dot(da)+c.dot(dc)-p.dot(dp)-k.dot(dk)
            return Matrix([right, *area.cross(metric*d), clock])

        zero = Matrix.zeros(3, 1)
        columns = [constraint_derivatives(I.col(i), zero) for i in free]
        columns.append(constraint_derivatives(zero, middle_direction))
        matrix = Matrix.hstack(*columns)
        # The chosen seed slice has full rank for right, transverse Spin, and clock.
        assert any(not poly(matrix.extract(rows, (0, 1)).det()).rem(factor).is_zero
                   for rows in combinations(range(matrix.rows), 2)), (triple, factor, first_slot)
        # The weak-middle direction lies outside their joint two-dimensional image.
        assert any(not poly(matrix.extract(rows, (0, 1, 2)).det()).rem(factor).is_zero
                   for rows in combinations(range(matrix.rows), 3)), (triple, factor, first_slot)


def check():
    pencils = list(source["candidate_pencils"]())
    for meridian, expected in ((Matrix([1,0,0]),48),(Matrix([1,1,0]),40)):
        projector = meridian*meridian.T/meridian.dot(meridian)
        metric = D*I+(Rational(1,2)-D)*projector
        inverse_metric = I/D+(2-1/D)*projector
        counts = 0
        root_counts = {}
        for triple, H, P, seed in pencils:
            a, c = (H-I)*seed, (P-H)*seed
            chord = a+c
            first_square, last_square = (poly(u.dot(metric*u)) for u in (a, c))
            if first_square.is_zero or last_square.is_zero:
                continue
            right = poly(a.dot(metric*c))
            common = right.gcd(first_square-last_square-poly(z*chord.dot(metric*chord))).sqf_part()
            candidate = common.exquo(common.gcd(first_square*last_square*poly(z*(z**2-1))))
            for factor, _ in candidate.factor_list()[1]:
                key = str(factor.as_expr())
                if key not in root_counts:
                    root_counts[key] = source["count_open_unit_roots"](factor)
                if not root_counts[key]:
                    continue
                moment = poly(meridian.dot(a.cross(c))*meridian.dot(seed+H*seed))
                if not moment.rem(factor).is_zero:
                    continue
                assert poly(meridian.dot(chord)).is_zero or all(
                    poly(entry).is_zero for entry in meridian.cross(chord)
                ), (triple, factor)
                assert not right.diff().rem(factor).is_zero, (triple, factor)
                verify_slopes(triple, metric, inverse_metric, seed, factor)
                counts += root_counts[key]
        assert counts == expected
        print(f"Waist {tuple(meridian)}: reflected exact baselines and incompatible slopes for {counts} leading roots.", flush=True)


if __name__ == "__main__":
    check()
