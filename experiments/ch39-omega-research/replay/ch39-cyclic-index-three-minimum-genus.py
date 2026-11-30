"""原十九站壳的三循环正则模、曲面类压缩与普通指标的最小亏格。"""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import fmpz_mat, fmpz_mpoly_ctx, nmod_mat


def regular_orbits(geo):
    sites = geo["sites"]
    pole = sites.index((17, 17, 17))
    rotate = [sites.index((y, z, x)) for x, y, z in sites]
    assert pole == rotate[pole] == 14
    spokes = [(i, j) for i, j, d, _ in geo["edges"] if pole in (i, j) and d not in (724, 804)]
    assert len(spokes) == 18
    chords = [(i, j, d) for i, j, d, _ in geo["edges"] if pole not in (i, j)]
    positions = {(i, j): k for k, (i, j, _) in enumerate(chords)}
    n = len(chords)
    assert n == 117
    perm = fmpz_mat(n, n)
    chi = fmpz_mat(2, n)
    quotient = fmpz_mat(6, n)
    visited = set()
    counts = Counter()
    for index, (i, j, d) in enumerate(chords):
        chi[0, index], chi[1, index] = int(d == 724), int(d == 804)
        if index in visited:
            continue
        orbit = []
        p, q = i, j
        for _ in range(3):
            k = positions[tuple(sorted((p, q)))]
            assert k not in visited and chords[k][2] == d
            visited.add(k)
            orbit.append((k, 1 if p < q else -1))
            p, q = rotate[p], rotate[q]
        assert (p, q) == (i, j)
        for step, (k, sign) in enumerate(orbit):
            following, next_sign = orbit[(step + 1) % 3]
            perm[following, k] = sign * next_sign
            if d in (724, 804):
                assert sign == 1
                quotient[(3 if d == 804 else 0) + step, k] = sign
        counts[d if d in (724, 804) else 0] += 1

    assert len(visited) == n and counts == {0: 35, 724: 2, 804: 2}
    small_perm = fmpz_mat(6, 6)
    augmentation = fmpz_mat(2, 6)
    for k in range(6):
        block = k // 3
        small_perm[3 * block + (k + 1) % 3, k] = 1
        augmentation[block, k] = 1
    assert quotient * perm == small_perm * quotient
    assert augmentation * quotient == chi and chi * perm == chi
    # 每个目标整基向量都出现为原壳的一列。
    columns = {tuple(row) for row in quotient.transpose().tolist()}
    assert all(tuple(int(i == k) for i in range(6)) in columns for k in range(6))
    print("原图基本环与三循环轨道", n, sorted(counts.items()))
    return positions, perm, chi, quotient


def invariant_matrix(a, d, b):
    rows = [[0] * 6 for _ in range(6)]
    for i in range(3):
        for j in range(3):
            k = (j - i) % 3
            rows[i][j] = (0, a, -a)[k]
            rows[3 + i][3 + j] = (0, d, -d)[k]
            rows[i][3 + j] = b[k]
            rows[3 + j][i] = -b[k]
    return rows


def pfaffian(matrix, indices):
    if not indices:
        return 1
    first, *rest = indices
    value = 0
    for k, j in enumerate(rest):
        value += (-1) ** k * matrix[first][j] * pfaffian(matrix, rest[:k] + rest[k + 1:])
    return value


def check_rank_obstruction():
    a, d, x, y, z = fmpz_mpoly_ctx.get(("a", "d", "x", "y", "z")).gens()
    matrix = invariant_matrix(a, d, (x, y, z))
    square_form = x*x + y*y + z*z - x*y - y*z - z*x
    assert pfaffian(matrix, list(range(6))) == -(x + y + z) * (square_form - 3*a*d)

    ranks = Counter()
    for a, d, x, y, z in product(range(3), repeat=5):
        matrix = nmod_mat(invariant_matrix(a, d, (x, y, z)), 3)
        ranks[((x + y + z) % 3, matrix.rank())] += 1
    assert ranks == {(0, 0): 1, (0, 2): 26, (0, 4): 54, (1, 6): 81, (2, 6): 81}
    print("模三全部 243 矩阵的 (跨块行和模三, 秩) 计数", sorted(ranks.items()))


def check_surfaces(positions, perm, chi, quotient):
    n = perm.nrows()
    p, q = fmpz_mat(n, 1), fmpz_mat(n, 1)
    p[positions[0, 7], 0] = 1
    q[positions[0, 8], 0] = 1
    genus_three = fmpz_mat(n, n)
    sum_p, sum_q = fmpz_mat(n, 1), fmpz_mat(n, 1)
    handles = []
    for _ in range(3):
        i, j = p.entries().index(1), q.entries().index(1)
        handles.append((i, j))
        genus_three += q * p.transpose() - p * q.transpose()
        sum_p += p
        sum_q += q
        p, q = perm * p, perm * q
    assert handles == [(positions[0, 7], positions[0, 8]),
                       (positions[3, 8], positions[3, 6]),
                       (positions[4, 6], positions[4, 7])]
    genus_one = sum_q * sum_p.transpose() - sum_p * sum_q.transpose()
    for genus, cycle, expected in ((3, genus_three, 3), (1, genus_one, 9)):
        assert perm * cycle * perm.transpose() == cycle
        assert cycle.rank() == 2 * genus
        compressed = quotient * cycle * quotient.transpose()
        assert compressed.rank() == 2 * genus
        index = -(chi * cycle * chi.transpose())[0, 1]
        assert index == expected
        print("原壳曲面亏格、二维类秩、普通指标", genus, cycle.rank(), index)


def main():
    geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
    positions, perm, chi, quotient = regular_orbits(geo)
    check_rank_obstruction()
    check_surfaces(positions, perm, chi, quotient)


if __name__ == "__main__":
    main()
