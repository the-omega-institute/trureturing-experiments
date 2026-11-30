"""四步闭路保留有向相位时，十一处精确源强所需最少绕行次数差。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

study = run_path(str(Path(__file__).with_name("ch39-odd-loop-monotone-source.py")))


def verify():
    model = study["lift"]["decade"]["equal"]["shell"]()[0]
    cycle = (0,7,3,8)
    edges = {(i,j):(d,u) for i,j,d,u in model["edges"]}
    table = []
    for height in study["heights"]:
        phases = model["phases"](acb.zeta_zero(height).imag)
        z = acb(1)
        for i,j in zip(cycle,cycle[1:]+cycle[:1]):
            d,u = edges[min(i,j),max(i,j)]
            v = u*phases.get(d,1)
            z *= v if i<j else v.conjugate()
        row = [arb(1)]
        for n in range(1,6):
            r = z**n
            row.extend((r.real,r.imag))
        table.append(row)
    rates = [arb(1)]*8+[arb(study["returns"]["expected_ratios"][h][1],arb(".000001"))**2
                         for h in study["heights"][8:]]
    # 前八处的增量严格为零。先求确定的插值逆阵，再作用于三个带区间的目标。
    inverse = arb_mat(table).inv()
    coeffs = (inverse*arb_mat([[1/r-1] for r in rates])).entries()
    coeffs[0] += 1
    amplitudes = [(a*a+b*b).sqrt() for a,b in zip(coeffs[1::2],coeffs[2::2])]
    assert amplitudes[-1] > arb(".006")
    assert coeffs[0]-sum(amplitudes) > arb(".55")
    print("相干叠加的最小绕行次数差为五，任意圆周相位的源强均大于0.55，第五谐波幅度",amplitudes[-1].str(5))


if __name__ == "__main__":
    verify()
