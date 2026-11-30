"""满填充单组分费米壳的守能标量端谱读数。"""
from fractions import Fraction
from itertools import combinations, product
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, fmpq, fmpq_mat

cover = run_path(str(Path(__file__).with_name("ch39-full-phase-color-cover.py")))


def verify_determinants():
    # 带重根的谱，并用非对角正交矩阵从站点基变到能量基。
    sine = [fmpq(0), fmpq(3, 5), fmpq(3, 5), fmpq(12, 13)]
    cosine = [fmpq(1), fmpq(4, 5), fmpq(4, 5), fmpq(5, 13)]
    n = len(sine)
    vector = list(range(1, n + 1))
    norm = sum(x*x for x in vector)
    basis = [[int(i == j) - fmpq(2*vector[i]*vector[j], norm)
              for j in range(n)] for i in range(n)]
    isometry = [[v*x for x in row] for coeff in (cosine, sine)
                for v, row in zip(coeff, basis)]
    total = fmpq(0)
    for occupied in combinations(range(2*n), n):
        probability = fmpq_mat([isometry[k] for k in occupied]).det() ** 2
        if len({k % n for k in occupied}) == n:
            expected = prod((sine[i] if i+n in occupied else cosine[i])**2 for i in range(n))
            assert probability == expected
        else:
            assert probability == 0
        total += probability
    assert total == 1


def verify_threshold():
    values = tuple(map(Fraction, ("1", "3/2", "3/2", "3")))
    upper = (2, 2, 2, 4)
    lower = (1, 1, 1, 2)
    for t in map(Fraction, ("1/6", "1/3", "1/2", "2/3", "1", "2")):
        weights = [z/u if t*z < 1 else 0 for z, u in zip(values, upper)]
        envelope = sum(u for l, u in zip(lower, upper) if t*l < 1)
        mean = Fraction(0)
        for hit in product((0, 1), repeat=len(values)):
            probability = prod(w if b else 1-w for b, w in zip(hit, weights))
            value = sum(b*u for b, u in zip(hit, upper))
            if probability:
                assert 0 <= value <= envelope
            mean += value*probability
        assert mean == sum(z for z in values if t*z < 1)


def verify():
    verify_determinants()
    verify_threshold()
    geometry = cover["geometry"]
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    grids = geometry["six"]["grids"]
    meshes = grids(37257, (632, 804)) + grids(78597, (632, 724, 804))
    dimensions = []
    for scale, far in meshes:
        reference = geometry["six"]["spectrum"](scale, 35, far)
        unit = (sum(x.log() for x in reference[:9])/9).exp()
        matrix = geometry["normalized"](scale, 35, far) / unit
        # 逐边模和对角不随双钟相位变化，行和界可用于整环面。
        assert cover["row_bound"](matrix) < 2**19
        dimensions.append(matrix.nrows())
    assert dimensions.count(43) == 4 and dimensions.count(37) == 8
    hole = max(dimensions) * arb(-40).exp()
    assert hole < arb("1.827e-16")
    print("十二网格全占据的失败概率上界", hole.str(12))
    print("固定填充后的精确标量端谱接受率", *[Fraction(1, n+1) for n in (43, 37)])


if __name__ == "__main__":
    verify()
