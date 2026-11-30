"""把等乘积谱在两圈流的弱源展开中的首个差异写成有限阈值对之和。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

composition = run_path(str(Path(__file__).with_name("ch39-continuum-tower-composition.py")))
arc, equal = composition["arc"], composition["equal"]
flow, q = equal["flow"], equal["q"]


def coefficient(reference, target, w, length):
    shifts = flow["mass_shifts"](w, omit_down=True)
    entries = [(arb(0), 1, flow["sm"]["BETA"], flow["sm"]["B"])]
    for species, shift in enumerate(shifts):
        if shift is None:
            continue
        b, matrix = flow["species"][species]
        for tower, copies in ((reference, 1), (target, 12)):
            for value in tower:
                time = length+value+shift
                assert 0 < time < length
                entries.append((time, copies, b, matrix))
    totals = [arb(0) for _ in range(3)]
    for tr, nr, _, matrix in entries:
        exposure = [arb(0) for _ in range(3)]
        for ts, ns, b, _ in entries:
            difference = tr-ts
            positive = (difference+abs(difference))/2
            weight = ns*((length-ts)**2-positive*positive)/2
            for j in range(3):
                exposure[j] += weight*b[j]
        for i in range(3):
            totals[i] -= nr*sum(matrix[i][j]*exposure[j]/flow["source"][j]**2
                                for j in range(3))/(16*flow["pi"]**3)
    return totals


def verify():
    model, _, _ = equal["shell"]()
    def logs(height):
        phase = model["phases"](acb.zeta_zero(height).imag)
        return [v.log()/2-arb(32).log() for v in arc["light_levels"](model, phase)]
    ref = logs(35)
    w, length = q("-.2498"), q("24.21")
    high = arb(200000).log()/2-arb(32).log()
    coefficients = []
    residuals = []
    for height in (36, 41):
        target = logs(height)
        shift = (sum(ref)-sum(target))/9
        normalized = [x+shift for x in target]
        light = ref+12*normalized
        # 核对重模和关闭物种，确保有限表列出该模型的全部开启事件。
        reciprocal = abs((1+4*w)/(1-w))
        heavy = high+min(arb(0), shift.lower())
        assert min(x.lower() for x in light).exp() > reciprocal and heavy.exp() > reciprocal
        assert all(heavy+s > 0 for s in flow["mass_shifts"](w, omit_down=True) if s is not None)
        coefficients.append(coefficient(ref, normalized, w, length))
        end = equal["taylor"]["end"]((light, heavy), w, length)
        residuals.append(end[0]-end[1])
    difference = [a-b for a, b in zip(*coefficients)]
    proj = difference[0]-difference[1]
    print("第36枚减第41枚的逆耦合二阶系数", [v.str(14) for v in difference],
          "超弱差系数", proj.str(14))
    assert q("-.005264") < proj < q("-.005263")
    physical = residuals[0]-residuals[1]
    assert q("-.000628") < physical < q("-.000626")
    print("原源端在相同质量参数与尺度处的超弱残差差", physical.str(9))


if __name__ == "__main__":
    verify()
