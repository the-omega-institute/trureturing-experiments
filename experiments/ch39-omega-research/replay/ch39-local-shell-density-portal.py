"""十九站壳上，同站标量密度势的一次质量插入与质量基的响应。"""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

geom = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
unit = acb_mat([[int(i == j) for j in range(19)] for i in range(19)])


def verify():
    degrees = [sum(i in e[:2] for e in geom["edges"]) for i in range(19)]
    assert degrees[0] == 10 and degrees[14] == 18
    assert any((a, b) == (0, 14) for a, b, _, _ in geom["edges"])
    exact = [20000*(sum(x)-35)*(sum(x)-49)**2-6-Fraction(2*(sum(x)-35),7)
             for x in geom["sites"]]
    assert min(exact) == -10 and exact[0] == -6 and exact[14] == Fraction(8959926,7)
    # 16 <= x_T <= 32，主子块的逆范数不超过 1/6。
    bulk_bound = Fraction(1, 36) - 1/(16+exact[14]+18-Fraction(18, 6))
    assert bulk_bound > Fraction(2777, 100000)
    differences = []
    for z in range(35, 43):
        k = geom["matrix"](0, geom["phases"](acb.zeta_zero(z).imag))
        kernel = k+4*unit
        # 正 Hermitian 核可用一阶到十九阶全部顺序主子式的符号核对。
        for n in range(1, 20):
            minor = acb_mat([[kernel[i, j] for j in range(n)] for i in range(n)]).det()
            assert minor.imag.contains(0) and minor.real > 0
        cov = kernel.inv()
        diag = [cov[i, i].real for i in range(19)]
        delta = acb_mat([[diag[i] if i == j else 0 for j in range(19)] for i in range(19)])
        commutator = k*delta-delta*k
        diff = diag[0]-diag[14]
        assert abs(commutator[0, 14]).overlaps(diff)
        assert arb(".13208") < diff < arb(".13301")
        differences.append(diff)
    print("平方质量平移为四时，八个实际零点上指定两站的插入差外包",
          min(d.lower() for d in differences), max(d.upper() for d in differences),
          "较重区间的全相位下界", bulk_bound)


if __name__ == "__main__":
    verify()
