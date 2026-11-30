"""将当前弧轻谱的九质量乘积精确对齐参考谱后，比较两枚实际零点。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

composition = run_path(str(Path(__file__).with_name("ch39-continuum-tower-composition.py")))
arc, equal = composition["arc"], composition["equal"]
q = equal["q"]


def verify():
    model, _, _ = equal["shell"]()
    def logs(height):
        phase = model["phases"](acb.zeta_zero(height).imag)
        return [x.log()/2-arb(32).log() for x in arc["light_levels"](model, phase)]
    reference = logs(35)
    high = arb(200000).log()/2-arb(32).log()
    roots = []
    for height in (36, 41):
        target = logs(height)
        shift = (sum(reference)-sum(target))/9
        normalized = [v+shift for v in target]
        light = reference+12*normalized
        # 所有当前模乘同一因子，包括关闭模。参考塔使用原阈值。
        lower_heavy = high+min(arb(0), shift.lower())
        roots.append(composition["root"]((light, lower_heavy)))
    (w36, l36), (w41, l41) = roots
    dw = w41-w36
    delta_q = 1000*l41.exp()*(l36-l41).expm1()
    assert q("6.18e-6") < dw < q("6.24e-6")
    assert q("1.41e9") < delta_q < q("1.48e9")
    print("等几何均值下第41枚减第36枚的质量参数", dw.str(9),
          "第36枚减第41枚的匹配尺度 GeV", delta_q.str(9))


if __name__ == "__main__":
    verify()
