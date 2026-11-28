"""超荷与色各取一个有限三站环联络，用同一项协变动能比较曲率及规范极化。"""
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

root = Path(__file__).resolve().parent
group = run_path(str(root/"ch39-equal-index-color-source.py"))
curvature = run_path(str(root/"ch39-twelve-copy-curvature.py"))
gauge = run_path(str(root/"ch39-three-height-polarization-sign.py"))
graph, three = curvature["graph"], curvature["three"]


def ring_shifts():
    # 原四步闭路的实部和正虚部生成无向三站环可见的全部谱。
    real, imag = group["shell"]["path_phase"]((14, 0, 7, 5, 14))
    norm2 = real**2+3*imag**2
    assert isqrt(norm2)**2 == norm2
    c = arb(real)/isqrt(norm2)
    assert (c-arb(299)/301).contains(0)
    s = (1-c*c).sqrt()
    phases = [(arb(1), arb(0))]
    for _ in range(6):
        real, imag = phases[-1]
        phases.append((c*real-s*imag, s*real+c*imag))
    # 每链单位权；三个动量模式全部计入。
    return [(2-2*x, 2+x+arb(3).sqrt()*y, 2+x-arb(3).sqrt()*y) for x, y in phases]


def two_readings(mass, shifts):
    kernel = curvature["einstein_kernel"]
    einstein = sum(kernel(mass+r+1)-kernel(mass+r) for r in shifts)/3
    polarization = sum(gauge["subtracted_kernel"](mass+r, arb(1)) for r in shifts)/3
    return einstein, polarization


def verify():
    ctx.prec = 320
    profiles_list = (group["COLOR4"], group["COLOR5"])
    heights, boundary, _, _, beta = three["three_height_weights"](graph)
    for profile in profiles_list:
        assert sum(group["norm"](v) for v in profile) == 30*len(profile)
    shifts = ring_shifts()
    result = [[[arb(0), arb(0)] for _ in range(2)] for _ in profiles_list]
    for h, b in zip(heights, beta):
        for charge, dim in zip(three["CHARGES"], (6, 3, 3, 2, 1)):
            lap = graph["laplacian"](charge, h)
            eig = lap.eig(algorithm="rump")
            assert all(z.imag.contains(0) for z in eig)
            spectra = ([z.real for z in eig], graph["high_squares"](lap, boundary))
            colored = abs(charge) in (1, 2, 4)
            frequencies = {0, abs(charge)}
            if colored:
                frequencies.update(abs(k) for profiles in profiles_list for row in profiles for k in row)
            for kind, spectrum in enumerate(spectra):
                for mass in spectrum:
                    read = {k: two_readings(mass, shifts[k]) for k in frequencies}
                    for idx, profiles in enumerate(profiles_list):
                        for channel in range(2):
                            color = (sum(read[abs(k)][channel] for row in profiles for k in row)
                                     /(3*len(profiles)) if colored else read[0][channel])
                            result[idx][channel][kind] += b*dim*(read[abs(charge)][channel]-color)
    assert all(arb("-2.008e-7") < e[0] < arb("-1.987e-7") and
               arb("1.043e-5") < e[1] < arb("1.053e-5") and
               arb(".004768") < v[0] < arb(".004834") and
               arb("-4.596e-7") < v[1] < arb("-4.594e-7") for e, v in result)
    for channel in range(2):
        for spectrum in range(2):
            assert not result[0][channel][spectrum].overlaps(result[1][channel][spectrum])
    for profile, (einstein, polarization) in zip(profiles_list, result):
        print("色谱型和两种壳质量谱的曲率差", profile[0], *(v.str(14) for v in einstein))
        print("同一物质的单位矢量流极化差", *(v.str(14) for v in polarization))


if __name__ == "__main__":
    verify()
