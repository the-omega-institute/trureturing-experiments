"""验证等素数积相干及共同平滑下实现十一处匹配的最小振幅次数。"""
from collections import defaultdict
from itertools import combinations_with_replacement, product
from math import prod
from pathlib import Path
from runpy import run_path
import json

import numpy as np
from flint import acb, acb_mat, arb, arb_mat

directory = Path(__file__).resolve().parent
local = run_path(str(directory / "ch39-prime-local-quartic-source.py"))
waves, inv, joint = (local[k] for k in ("waves", "inv", "joint"))
model = inv["pair"]["charged"]["equal"]["shell"]()[0]
table = inv["band_table"](model)
channels = [(n, gap) for axis in table for band in axis for n, (gap, _) in band.items()]
prime_powers = [n for n, _ in channels]
assert prime_powers == [8, 27, 41, 4, 17, 27, 41, 43, 67]
first = channels[1][1] - channels[5][1]
second = channels[2][1] - channels[6][1]
heights = joint["heights"]
held = (8359, 8622, 9931)
assert set(heights).isdisjoint(held)
times = [acb.zeta_zero(h).imag for h in (*heights, *held)]
ratios = joint["gw"]["returns"]["expected_ratios"]
rates = [arb(ratios[h][1], arb(".000001"))**2 if h in ratios else arb(1) for h in heights]
certificate = json.loads(Path(__file__).with_suffix(".json").read_text())


def check_product_blocks(degree):
    grouped = defaultdict(list)
    for term in combinations_with_replacement(range(9), degree):
        grouped[prod(prime_powers[k] for k in term)].append(term)
    for terms in grouped.values():
        ref = terms[0]
        p = ref.count(1) + ref.count(5)
        q = ref.count(2) + ref.count(6)
        coords = []
        for term in terms:
            assert all(term.count(k) == ref.count(k) for k in (0, 3, 4, 7, 8))
            assert term.count(1) + term.count(5) == p
            assert term.count(2) + term.count(6) == q
            coords.append((term.count(1), term.count(2)))
        assert sorted(coords) == list(product(range(p+1), range(q+1)))


def covariance_blocks(degree):
    factors = {}
    for u in range(-degree, degree+1):
        for v in range(-degree+abs(u), degree-abs(u)+1):
            gap = u*first + v*second
            factor = waves["window_overlap"](gap)
            factors[u,v] = [factor*acb(0, gap*t).exp() for t in times]
    for p in range(degree+1):
        grid = list(product(range(p+1), range(degree-p+1)))
        yield [acb_mat([[factors[i-k,j-l][h] for k,l in grid] for i,j in grid])
               for h in range(len(times))]


def lower_bound(degree, threshold):
    # 乘一项共同的非零通道可使低次块成为此次数某块的主子矩阵。
    raw = certificate[f"dual_{degree}"]
    z = [arb(n)*r.mid()/10**10-arb(".00000005") for n,r in zip(raw,rates,strict=True)]
    y = [x/r for x,r in zip(z,rates,strict=True)]
    lower = sum(y)/sum(abs(v) for v in y)
    for blocks in covariance_blocks(degree):
        matrix = acb_mat(blocks[0].nrows(), blocks[0].ncols())
        for coefficient, block in zip(z, blocks[:len(heights)], strict=True):
            matrix -= block*coefficient
        # 数值本征向量只选取基底，非奇异性和对角占优均由区间认证。
        _, vectors = np.linalg.eigh(np.array(matrix.tolist(), complex))
        basis = acb_mat(vectors.tolist())
        assert abs(basis.det())>arb(".99")
        test = basis.conjugate().transpose()*matrix*basis
        for i in range(test.nrows()):
            assert test[i,i].real>sum(abs(test[i,j]) for j in range(test.ncols()) if j!=i)
    assert lower>arb(threshold)
    print("振幅次数、正源最坏相对误差的严格下界", degree, threshold)


def degree_seven():
    blocks = list(covariance_blocks(7))
    columns = []
    denominator = certificate["direction_denominator"]
    for item in certificate["degree_7"]:
        v = acb_mat([[acb(a,b)/denominator] for a,b in item["coefficients"]])
        cols = []
        for matrix in blocks[item["count_27"]]:
            value = (v.conjugate().transpose()*matrix*v)[0,0]
            assert value.imag.contains(0)
            cols.append(value.real)
        columns.append(cols)
    n = len(heights)
    assert len(columns) == n == 11
    train = arb_mat([col[:n] for col in columns]).transpose()
    extra = arb_mat([col[n:] for col in columns]).transpose()
    inverse = train.inv()
    targets = arb_mat([[1/r] for r in rates])
    weights = (inverse*targets).entries()
    assert all(w>0 for w in weights)
    # 先算留出行乘逆矩阵，保留同一组训练权重的相关性。
    values = ((extra*inverse)*targets).entries()
    assert min(w.lower() for w in weights)>arb(".00190")
    print("七次正源的十一权均严格大于 0.00190")
    central = [1/arb(ratios[h][1])**2 if h in ratios else arb(1) for h in heights]
    frozen = ((extra*inverse)*arb_mat([[x] for x in central])).entries()
    held_bounds = (("1.128300", "1.128311"), ("1.176875", "1.176887"), ("1.157493", "1.157517"))
    for h,x,central_value,(lo,hi) in zip(held, values, frozen, held_bounds, strict=True):
        assert arb(lo)<x<arb(hi)
        print("既有交点的样本外源强倍率", h, lo, hi, "训练比值取中心", central_value.str(12))
    return values


if __name__ == "__main__":
    for d in range(2,8):
        check_product_blocks(d)
    lower_bound(5, ".0004")
    lower_bound(6, ".00007")
    degree_seven()
