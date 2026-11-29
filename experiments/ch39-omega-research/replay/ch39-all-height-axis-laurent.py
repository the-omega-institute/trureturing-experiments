"""核验两种十九站行列式在第二钟为单位时的最高 Laurent 系数。"""

from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

source = run_path(str(Path(__file__).with_name("ch39-native-determinant-axis-response.py")))
shell = source["shell"]


def single_charge(phase, site_potential):
    sites = shell["sites"]
    matrix = acb_mat(len(sites), len(sites))
    if site_potential:
        for i, point in enumerate(sites):
            n = sum(point)
            matrix[i, i] = 20000*(n-35)*(n-49)**2 - 6 - arb(2)*(n-35)/7
    for i, j, chord, _ in shell["edges"]:
        spin = shell["unit"](i, j) * (-1 if chord == 200 else 1)
        entry = -spin * (phase if chord == 724 else 1)
        matrix[i, j] = entry
        matrix[j, i] = entry.conjugate()
        matrix[i, i] += 1
        matrix[j, j] += 1
    return matrix


def verify():
    ctx.prec = 1536
    sites = shell["sites"]
    assert len(sites) == 19
    for chord in (724, 804):
        pairs = [(i, j) for i, j, length, _ in shell["edges"] if length == chord]
        outer = {i for i, _ in pairs}
        inner = {j for _, j in pairs}
        assert len(pairs) == len(outer) == 6 and len(inner) == 3 and outer.isdisjoint(inner)

    phases = [acb(0, 2*j*arb.pi()/7).exp() for j in range(7)]
    for site_potential in (False, True):
        blocks = [(phase**-3, single_charge(phase, site_potential)) for phase in phases]
        real_parts = []
        for mass_squared in range(14):
            coefficient = acb(0)
            for weight, matrix in blocks:
                shifted = acb_mat(matrix)
                for i in range(len(sites)):
                    shifted[i, i] += mass_squared
                coefficient += weight * shifted.det()
            real_parts.append(coefficient.real / 7)
        polynomial = source["interpolate"](real_parts)
        assert polynomial.degree() == 13
        assert all(value < 0 for value in polynomial.coeffs())
        print("含站点势" if site_potential else "仅协变图拉普拉斯",
              "Re(a₃) 从常数至十三次的系数", [v.str(9) for v in polynomial.coeffs()])


if __name__ == "__main__":
    verify()
