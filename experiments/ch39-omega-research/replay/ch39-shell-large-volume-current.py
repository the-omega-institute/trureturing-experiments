"""用有限傅里叶矩统一包围各大周期空间格的自由电流极化。"""

from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path

from flint import arb

current = run_path(str(Path(__file__).with_name("ch39-shell-uniform-spatial-current.py")))
previous = current["previous"]
order = 400
minimum_length = 48


def angular_moments():
    # 仅储存偶次矩。沿电流方向多一个 sin² 权。
    steps = [comb(2*k, k) for k in range(order//2+1)]
    weighted = [Fraction(v, 2*k+2) for k, v in enumerate(steps)]
    for _ in range(2):
        weighted = [sum(comb(2*k, 2*j)*v*steps[k-j] for j, v in enumerate(weighted[:k+1]))
                    for k in range(len(weighted))]
    assert weighted[:3] == [Fraction(1, 2), Fraction(5, 2), 31]
    return [arb(v.numerator)/v.denominator for v in weighted]


def mode_response(a, moments):
    # s=1，y 为三个方向 2cos(p) 之和，|y|≤6。
    b = a+6
    h = b+arb(1)/4
    prefactor = 1/(4*b.sqrt()**3*h)
    inverse_b, inverse_h = 1/b, 1/h
    binomial = coefficient = arb(1)
    total = moments[0]
    for n in range(1, order+1):
        binomial *= (2*n+1)*inverse_b/(2*n)
        coefficient = coefficient*inverse_h + binomial
        if n % 2 == 0:
            total += coefficient*moments[n//2]
    ratio = 6/b
    tail = prefactor * 2*(order+2)**2 * ratio**(order+1)/(1-ratio)**3
    # 三次逐坐标周期求和。每次只移一维积分路径，另两坐标保持实数。
    strip_cosh = 1 + a/3
    exponential = strip_cosh + (strip_cosh**2-1).sqrt()
    real_part_floor = a/3
    amplitude = strip_cosh**2 / (real_part_floor.sqrt()**3 * (4*real_part_floor+1))
    volume_error = 6*amplitude/(exponential**minimum_length-1)
    return prefactor*total + arb(0, (tail+volume_error).upper())


def verify():
    moments = angular_moments()
    normalized = {}
    for scale, grids in zip((37257, 78597), previous["options"]):
        for grid in grids:
            readings = {}
            for z in (35, 36, 38, 40):
                spectrum = previous["model"]["density_spectrum"](arb(0), scale, z, grid)
                readings[z] = tuple(sum(mode_response(a+offset, moments) for a in spectrum)
                                    for offset in (0, 4))
            source = readings[35]
            normalized[scale, grid] = {z: tuple(v/w for v, w in zip(row, source))
                                       for z, row in readings.items()}
    panel = (36, 38, 40)
    bounds = [current["projection_bound"](normalized[37257, small], normalized[78597, large], panel)
              for small, large in product(*previous["options"])]
    print("边长共同下限、三个检验高度、最大归一极化差的共同下界",
          minimum_length, panel, min(v.lower() for v in bounds))
    assert len(bounds) == 32 and min(bounds) > arb("1.82e-9")


if __name__ == "__main__":
    verify()
