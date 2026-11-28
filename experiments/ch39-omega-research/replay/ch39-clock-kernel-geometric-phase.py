"""从十二条钟边的关联核精确判定有限闭合投影链的三个几何相位。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

pole = run_path(str(Path(__file__).with_name("ch39-pole-six-arm-flavor.py")))
edges, raw, core = pole["EDGES"], pole["RAW"], pole["core"]
adjoint, identity = core["adjoint"], core["identity"]


def character_data(charge=1):
    rotation = core["base"]["rotation"]()
    omega = acb(-1, arb(3).sqrt()) / 2
    for k in range(3):
        basis = acb_mat(12, 2)
        for orbit, seed in enumerate((0, 1)):
            i = seed
            for p in range(3):
                for j, ((outer, _), length) in enumerate(edges):
                    if outer == i:
                        sign = 1 if length == 724 else -1
                        basis[j, orbit] = sign * omega**(-k*p) / arb(6).sqrt()
                i = rotation[i]
        rows = []
        for length in (724, 804):
            row = acb_mat(1, 2)
            for j, ((i, h), d) in enumerate(edges):
                if h == 6 and d == length:
                    for column in range(2):
                        row[0, column] += raw[i, h].conjugate()**charge * basis[j, column]
            rows.append(acb_mat([[-row[0, 1]], [row[0, 0]]]))
        v, w = rows
        norm = (adjoint(v) * v)[0, 0]
        assert pole["zero"](adjoint(w) * w - adjoint(v) * v)
        assert pole["zero"](adjoint(basis) * basis - identity(2))
        yield basis, v, w, (adjoint(v) * w)[0, 0] / norm


def incidence_at(z, charge=1):
    incidence = acb_mat(12, 9)
    for j, ((i, h), length) in enumerate(edges):
        incidence[j, i] = -1
        incidence[j, h] = raw[i, h]**charge * (z if length == 724 else 1)
    return incidence


def edge_kernel(z, charge=1):
    incidence = incidence_at(z, charge)
    return identity(12) - incidence * (adjoint(incidence) * incidence).inv() * adjoint(incidence)


def three_samples(data):
    vertices = [acb(1), acb(-4, 3)/5, acb(-4, -3)/5]
    kernels = [edge_kernel(z) for z in vertices]
    chain = kernels[0] * kernels[1] * kernels[2] * kernels[0]
    for k, (basis, v, w, _) in enumerate(data):
        for z, kernel in zip(vertices, kernels):
            line = basis * (v + z*w)
            assert pole["zero"](kernel*line - line)
        line = basis * (v + w)
        multiplier = (adjoint(line)*chain*line)[0, 0] / (adjoint(line)*line)[0, 0]
        assert pole["zero"](chain*line - multiplier*line)
        assert multiplier.imag.contains(0) and multiplier.real < 0
        print("三相位投影积，字符与特征值", k, multiplier.real.str(13))


def coarse_control(data):
    half = arb.pi()/29
    for k, (_, _, _, c) in enumerate(data):
        factors = [half.cos() + (c*acb(0, 2*j*half).exp()).real for j in range(29)]
        assert all(not x.contains(0) for x in factors)
        negatives = sum(x < 0 for x in factors)
        assert negatives == (1 if k == 0 else 0)
        print("起点负半步的二十九等分，字符与反号边数", k, negatives)


def consecutive_zeros(data):
    geo = pole["geo"]
    start = 2346312
    previous = first = acb.zeta_zero(start).imag
    speed = geo["b"] - geo["a"]
    turn = 2*arb.pi()
    max_step = arb(0)
    for n in range(start+1, start+301):
        height = acb.zeta_zero(n).imag
        step = speed*(height - previous)
        assert step > 0
        max_step = max(max_step, step.upper())
        travel = speed*(height - first)
        if travel > turn:
            excess = travel - turn
            assert speed*(previous-first) < turn and excess < step
            break
        assert travel < turn
        previous = height
    else:
        raise AssertionError("指定零点窗中相对钟相未满一圈")
    # 末点沿多走的短弧回到首点；逐边相位之和的绝对值为一整圈。
    assert max_step < arb.pi() and (max_step/2).cos() > max(abs(c) for _, _, _, c in data)
    print("首末零点编号、最大步长上界、闭合回退角", start, n, max_step.str(12), excess.str(12))


def verify():
    ctx.prec = 256
    data = list(character_data())
    for k, ((_, _, _, c), count) in enumerate(zip(data, (30, 4, 3))):
        r = abs(c)
        assert (arb.pi()/(count-1)).cos() < r < (arb.pi()/count).cos()
        print("字符、归一内积模与任意起点的最少等分数", k, r.str(13), count)
    three_samples(data)
    coarse_control(data)
    consecutive_zeros(data)


if __name__ == "__main__":
    verify()
