"""在每个实际质量阈值处分段，用区间泰勒法积分纯规范两圈方程。"""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

from flint import arb

flow = run_path(str(Path(__file__).with_name("ch39-affine-scale-two-loop.py")))
pi, dot = flow["pi"], flow["dot"]


def coefficients(values, beta, matrix, order):
    inverse = [[1/a for a in values]]
    series = [values]
    for n in range(order):
        slope = [(b if n == 0 else 0)+dot(row, inverse[n]) for b,row in zip(beta,matrix)]
        series.append([v/(n+1) for v in slope])
        if n+1 < order:
            inverse.append([-inverse[0][i]*sum(series[k][i]*inverse[n+1-k][i]
                            for k in range(1,n+2)) for i in range(3)])
    return series


def advance(values, duration, beta, matrix, resolution):
    steps = max(1,int((duration*resolution).upper().ceil().unique_fmpz()))
    dt = duration/steps
    for _ in range(steps):
        pad = 18*dt.upper()
        tube = [a+arb(0,pad) for a in values]
        assert all(a>3 for a in tube)
        remainder = coefficients(tube, beta, matrix, 9)
        assert all(abs(v)<18 for v in remainder[1])
        center = coefficients(values, beta, matrix, 8)
        for i in range(3):
            term = remainder[9][i]
            for degree in range(8,-1,-1):
                term = center[degree][i]+dt*term
            values[i] = term
    return values


def end(masses, w, length, resolution=64, *, species_light=None, split_down=False):
    light, high = masses
    shifts = flow["mass_shifts"](w, omit_down=not split_down)
    tables = [light]*len(shifts) if species_light is None else species_light
    assert len(tables) == len(shifts)
    reciprocal = abs((1+4*w)/(1-w))
    if not split_down:
        assert min(x.lower() for x in tables[3]).exp() > reciprocal and high.exp() > reciprocal
    grid = 2**64
    brackets = []
    for early in (True, False):
        schedule = defaultdict(list)
        for species, shift in enumerate(shifts):
            if shift is None:
                continue
            assert high+shift > 0
            for mass in tables[species]:
                if split_down and species == 3 and mass+shift > 0:
                    continue
                time = grid*(length+mass+shift)
                assert time > 0 and time < grid*length
                tick = time.lower().floor() if early else time.upper().ceil()
                schedule[int(tick.unique_fmpz())].append(species)
        beta = [-b/(2*pi) for b in flow["sm"]["BETA"]]
        matrix = [[-v/(8*pi**2) for v in row] for row in flow["sm"]["B"]]
        time = arb(0)
        values = flow["source"][:]
        for tick in sorted(schedule):
            next_time = arb(tick)/grid
            values = advance(values, next_time-time, beta, matrix, resolution)
            for species in schedule[tick]:
                b, B = flow["species"][species]
                for i in range(3):
                    beta[i] -= b[i]/(2*pi)
                    for j in range(3):
                        matrix[i][j] -= B[i][j]/(8*pi**2)
            time = next_time
        brackets.append(advance(values, length-time, beta, matrix, resolution))
    # 非对角 B 非负，且开多一个标量逐分量压低正逆耦合的速度。
    return [a.union(b) for a,b in zip(*brackets)]
