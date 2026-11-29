"""用满秩三代汤川行列式组合给出规范投影抵消所需的端点读数。"""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb, fmpq, fmpq_mat

prior = run_path(str(Path(__file__).with_name("ch39-refined-gauge-two-loop-response.py")))
rg = prior["rg"]
exponents = (-63, 29, 20)
gauge_weights = (arb(39)/5, arb(189), arb(1632))


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def verify_identity():
    matrix = fmpq_mat([[21, 15, 6], [15, 21, 6], [18, 18, 9]])
    flavor = fmpq_mat([exponents])
    assert matrix.det() == 648
    projection = fmpq_mat([[-115, 333, -218]]) / 134
    yukawa_coefficients = fmpq_mat([
        [fmpq(17, 10), fmpq(1, 2), fmpq(3, 2)],
        [fmpq(3, 2), fmpq(3, 2), fmpq(1, 2)],
        [2, 2, 0],
    ])
    assert flavor * matrix == 536 * projection * yukawa_coefficients
    casimirs = fmpq_mat([[fmpq(17,20), fmpq(9,4), 8],
                        [fmpq(1,4), fmpq(9,4), 8], [fmpq(9,4), fmpq(9,4), 0]])
    assert 6*flavor*casimirs == fmpq_mat([[-fmpq(39,5), -189, -1632]])
    matrices = [fmpq_mat(v) for v in (
        [[2,1,0],[1,3,1],[0,1,2]], [[4,-1,1],[-1,3,0],[1,0,2]], [[2,0,1],[0,1,0],[1,0,3]])]
    up, down, _ = matrices
    assert up*down != down*up
    total = sum(m*trace(h) for m, h in zip((3,3,1), matrices))
    couplings = fmpq_mat([[fmpq(1,5)], [fmpq(2,5)], [fmpq(3,4)]])
    gauge = casimirs*couplings
    derivatives = []
    for i, h in enumerate(matrices):
        deriv = 3*h*h + (2*(total-gauge[i,0]))*h
        if i < 2:
            partner = matrices[1-i]
            deriv -= fmpq(3,2)*(h*partner+partner*h)
        derivatives.append(trace(h.inv()*deriv))
    assert fmpq_mat([[x] for x in derivatives]) == matrix*fmpq_mat([[trace(h)] for h in matrices])-6*gauge


def integrated_gauge_weight(log_masses, calibration):
    result = arb(0)
    for length, start, slope, end, _, _ in prior["gauge_segments"](log_masses, calibration):
        for w, a, k, b in zip(gauge_weights, start, slope, end):
            result += w * (length/a if k.is_zero() else (a/b).log()/k)
    return result


def verify():
    verify_identity()
    options, masses = {}, {}
    for scale, classes in ((37257, (632, 804)), (78597, (632, 724, 804))):
        options[scale] = [group for n in range(len(classes)+1) for group in combinations(classes, n)]
        for far in options[scale]:
            for z in (35, 36, 37):
                masses[scale, far, z] = [v.log()/2 for v in prior["spectrum"](scale, z, far)[:10]]
    targets = {36: [], 37: []}
    for s, l in product(options[37257], options[78597]):
        wdiff = {z: sum(masses[78597,l,z][:9])-sum(masses[37257,s,z][:9]) for z in (35,36,37)}
        shift = wdiff[35]/9
        pure, weighted = {}, {}
        for z in (35,36,37):
            a, b = masses[37257,s,z], masses[78597,l,z]
            assert a[8]+shift < prior["r"].log() < a[9]+shift
            assert b[8] < prior["r"].log() < b[9]
            pure[z] = prior["gauge_integral"](a[:9], shift)-prior["gauge_integral"](b[:9], arb(0))
            weighted[z] = integrated_gauge_weight(a[:9], shift)-integrated_gauge_weight(b[:9], arb(0))
        for z in targets:
            one_loop = -(wdiff[z]-wdiff[35])/(2*arb.pi())
            diff = one_loop+pure[z]-pure[35]
            target = (weighted[z]-weighted[35]-536*32*arb.pi()**3*diff)/rg["loop"]
            targets[z].append(target)
    bounds = {
        36: (7, "-2.080e-8", "9.614e-8", "1.324e-9", "1.73e-11"),
        37: (11, "-1.589e-8", "2.492e-8", "7.38e-10", "6.04e-12"),
    }
    for zero, rows in targets.items():
        negative, lower, upper, nearest, minimum_residual = bounds[zero]
        assert len(rows) == 32
        assert sum(x < 0 for x in rows) == negative
        assert sum(x > 0 for x in rows) == 32 - negative
        assert all(arb(lower) < x < arb(upper) and abs(x) > arb(nearest) for x in rows)
        # 任取一个公共端点差，它到这两个见证所需值的距离至少有一个达到半间距。
        residual_radius = (max(rows) - min(rows)) / (2144 * arb.pi())
        assert residual_radius > arb(minimum_residual)
        print(zero, "抵消所需行列式组合的最小、最大值及最小绝对值",
              min(rows).str(13), max(rows).str(13), min(abs(x) for x in rows).str(12),
              "负值数", negative, "同一端点差的最坏投影残差下界", residual_radius.str(12))


if __name__ == "__main__":
    verify()
