"""同一连续时间壳作用中，均匀空间电流的吸收阈值和减去零频的极化。"""

from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path

from flint import arb

volume = run_path(str(Path(__file__).with_name("ch39-shell-volume-uniform-pole.py")))
previous = volume["previous"]
heights = range(35, 44)


def subtracted_response(spectrum, frequency_squared):
    # 3×2×2 周期格，沿长边插入单位电荷。只有 p1=±2π/3 贡献。
    value = arb(0)
    for squared_mass in spectrum:
        for k in range(3):
            squared_frequency = squared_mass + 3 + 4*k
            value += (comb(2, k)*frequency_squared
                      / (squared_frequency.sqrt()**3*(4*squared_frequency+frequency_squared)))
    return value / 8


def separation(spectrum, coupling):
    a = spectrum[0]
    assert all(other > a for other in spectrum[1:])
    # 自由真空试探界，保留 X、Y 各自的最低频率。
    vacuum_shift = coupling*12*len(spectrum)/(4*(a*(a+4)).sqrt())
    lowest_current = 2*(a+3).sqrt() - vacuum_shift
    highest_matter = (a+coupling*volume["mass_shift"](a)).sqrt()
    return lowest_current - 2*highest_matter


def projection_bound(small, large, panel):
    # 每座壳在源端归一后只剩一个混合份额。左零向量消去两者。
    u = [small[z][0] - small[z][1] for z in panel]
    v = [large[z][0] - large[z][1] for z in panel]
    d = [small[z][1] - large[z][1] for z in panel]
    normal = [u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0]]
    norm = sum(abs(x) for x in normal)
    assert norm > 0
    return abs(sum(x*y for x, y in zip(normal, d))) / norm


def verify():
    response = {}
    gaps = []
    for scale, grids in zip((37257, 78597), previous["options"]):
        for grid, z in product(grids, heights):
            roots = previous["model"]["density_spectrum"](arb(0), scale, z, grid)
            gaps.append(separation(roots, arb(".01")))
            response[scale, grid, z] = (subtracted_response(roots, arb(1)),
                                        subtracted_response([v+4 for v in roots], arb(1)))

    errors = []
    charge_errors = []
    panel = (36, 38, 40)
    for small, large in product(*previous["options"]):
        log_ratios = [(response[78597, large, z][0]/response[37257, small, z][0]).log()
                      for z in heights]
        errors.append((max(v.lower() for v in log_ratios)-min(v.upper() for v in log_ratios))/2)
        normalized = []
        for scale, grid in ((37257, small), (78597, large)):
            source = response[scale, grid, 35]
            normalized.append({z: tuple(x/y for x, y in zip(response[scale, grid, z], source))
                               for z in heights})
        charge_errors.append(projection_bound(*normalized, panel).lower())
    print("独立两场电荷消元的三个检验高度、最大误差的共同下界", panel, min(charge_errors))
    print("整段耦合内电流谱底超过两倍最低可见物质极点的共同下界", min(g.lower() for g in gaps))
    print("自由电流单位体积减频响应范围", min(v[0].lower() for v in response.values()),
          max(v[0].upper() for v in response.values()))
    print("九高度共同极化倍率的最坏对数误差下界", min(e.lower() for e in errors))
    assert len(gaps) == 108 and len(errors) == len(charge_errors) == 32
    assert min(gaps) > arb("1.306") and min(errors) > arb("8.69e-8")
    assert min(charge_errors) > arb("3.44e-9")
    assert all(arb(".0038348") < x < arb(".0040457") for x, _ in response.values())


if __name__ == "__main__":
    verify()
