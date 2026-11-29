"""有限正欧氏动量下的共同色谱检验，逆平方质量上界取 5。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb

native = run_path(str(Path(__file__).with_name("ch39-native-color-masses.py")))
order = 384
stepsize = Fraction(1, 2**660)
noise = Fraction(1, 2**255000)


def integrals(levels):
    # 单位均匀段的 Bernstein 积分等于二项分布右尾乘以常数。
    out = [arb(0) for _ in range(order+1)]
    for z in levels:
        y = 1/(5*z)
        assert 0 < y < 1
        probability = (1-y)**(order+1)
        probs = [probability]
        for j in range(1,order+2):
            probability *= (order+2-j)*y/(j*(1-y))
            probs.append(probability)
        tail = arb(0)
        for k in range(order,-1,-1):
            tail += probs[k+1]
            out[k] += 5*z*tail/(order+1)
    return out


def verify():
    native["refresh_geometry"]()
    six = native["six"]
    rows = {h: six["spectrum"](37257,h,()) for h in (35,39,51)}
    unit = (sum(v.log() for v in rows[35][:9])/9).exp()
    areas = {h:integrals([v/unit for v in row]) for h,row in rows.items()}
    indices = {39:(*range(36,64),*range(195,385)), 51:tuple(range(64,135))}
    assert not set(indices[39]).intersection(indices[51])
    score = sum(areas[h][k]-areas[35][k] for h,items in indices.items() for k in items)
    assert arb("1.01639") < score < arb("1.01640")
    truncation = 3**order * 88 * order*(order+1)*Fraction(5,4)*stepsize
    rounding = 3**order * 2**(order+1) * noise / stepsize**order
    assert truncation+rounding < Fraction(1,1000)
    print("两个非负多项式的强制总色权", score.str(13))
    print("共用的正动量数、步长分母的二进指数、读数误差的二进指数",order+1,660,255000)


if __name__ == "__main__":
    verify()
