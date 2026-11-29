"""用删边与对角包围检验所有壳相位和所有正减法窗的三线变化。"""

from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, ctx

dirac = run_path(str(Path(__file__).with_name("ch39-hypercharge-dirac-polarization.py")))
graph = dirac["ledger"]["graph"]


def bounding_matrices(q):
    geo, soft = graph["geo"], graph["soft"]
    pole, tuned = soft["pole"], soft["star"]["orbit"]
    offset = soft["point"]["study"]["offset"]
    assert (arb(23)/25)*arb(2)**-20/offset < arb("1e-6")
    n = len(geo["sites"])
    low, high = acb_mat(n, n), acb_mat(n, n)
    for i, j, length, rotation in geo["edges"]:
        if length in (724, 804) and pole not in (i, j):
            high[i, i] += 2
            high[j, j] += 2
            continue
        spoke = pole in (i, j)
        softened = spoke and (i in tuned or j in tuned)
        phase = 1 if spoke else rotation**q
        for matrix, w in ((low, 1-arb("1e-6") if softened else 1), (high, 1)):
            matrix[i, i] += w
            matrix[j, j] += w
            matrix[i, j] -= w*phase
            matrix[j, i] -= w*phase.conjugate()

    return low, high


def spectral_bounds(q):
    low, high = bounding_matrices(q)

    def endpoints(matrix, upper):
        values = matrix.eig(multiple=True)
        assert all(v.real > 0 and v.imag.contains(0) for v in values)
        return sorted(v.real.upper() if upper else v.real.lower() for v in values)

    return endpoints(low, False), endpoints(high, True)


def bound(positive, negative):
    total_weight = sum(w for w, _ in positive)
    assert total_weight == -sum(w for w, _ in negative)
    gap = arb(0)
    for wp, (_, upper) in positive:
        for wn, (lower, _) in negative:
            for ceiling, floor in zip(upper, lower, strict=True):
                gap += wp*(-wn)*max(arb(0), (ceiling/floor).log())
    return gap / (total_weight*333*arb.pi())


def verify():
    ctx.prec = 256
    data = [(w, spectral_bounds(q)) for q, w in zip(dirac["ledger"]["CHARGES"], dirac["weights"])]
    positive = [term for term in data if term[0] > 0]
    negative = [term for term in data if term[0] < 0]
    downward = bound(positive, negative)
    upward = bound([(-w, bounds) for w, bounds in negative],
                   [(-w, bounds) for w, bounds in positive])
    print("任意相位、共同非负偏置与正减法窗的下移、上移限值", downward, upward)
    print("原三线缺口经单塔后的剩余下界", arb("3.66403036")-downward)
    assert downward < arb(".55720") and upward < arb(".88944")
    assert arb("3.66403036")-6*downward > arb(".3208")


if __name__ == "__main__":
    verify()
