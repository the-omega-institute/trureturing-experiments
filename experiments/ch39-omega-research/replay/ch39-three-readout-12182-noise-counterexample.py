"""三项壳读数逼近第 12182 枚时，一组明确使通道开启的连续相位。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
density = run_path(str(ROOT / "ch39-two-readout-zero-density.py"))
shell = density["shell"]


def readouts(angles):
    phases = {key: acb(0,t).exp() for key,t in zip((724,804),angles)}
    matrix = shell["matrix"](0,phases)
    inverse = matrix.inv()
    determinant = matrix.det()
    assert determinant.imag.contains(0) and determinant.real > 0
    values = [determinant.real.log() - shell["logdet"](0,{})]
    for k in (0,1):
        term = inverse[k,k]
        assert term.imag.contains(0) and term.real > 0
        values.append(1/term.real)
    return values


def verify():
    ctx.prec = 288
    source = density["reference_angles"]()
    candidate = [arb("3.60177302"),arb("2.57276692")]
    changes = [v-w for v,w in zip(readouts(candidate),readouts(source))]
    worst = max(abs(v).upper() for v in changes)
    assert worst < arb(".000014132")
    h,f,j,gaps = density["fiber"]["matter"](candidate)
    assert h == f == (6,8,7,5) and j > arb(".8")
    print("三项读数的有符号偏差和最大绝对偏差", [v.str(12) for v in changes],worst.str(13))
    print("全格最低动量代表、强度与希格斯、费米、Wilson 间隔",h,j.str(13),[v.str(10) for v in gaps])


if __name__ == "__main__":
    verify()
