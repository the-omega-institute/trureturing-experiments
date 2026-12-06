"""Check the conjugate-coordinate spread of a shell scattering calibration packet."""
import cmath
from math import acos, pi, sin, sqrt


NORM = 11 / 8
BASELINE = 4 * pi**2 / 11


def probe(x):
    if 0.5 < x < 1:
        return sin(pi * (x - 0.5))**2 / sqrt(NORM)
    if 1 <= x <= 2:
        return 1 / sqrt(NORM)
    if 2 < x < 2.5:
        return sin(pi * (2.5 - x))**2 / sqrt(NORM)
    return 0


def coordinate_moment(signal, period):
    """Fourier transform one environment component and sum the physical port moments."""
    n = len(signal)
    roots = [cmath.exp(2j * pi * j / n) for j in range(n)]
    active = [(j, z) for j, z in enumerate(signal) if z]
    norm = moment = 0.0
    for k in range(-n//2, n//2):
        amplitude = sum(z * roots[k*j % n] for j, z in active)
        probability = abs(amplitude)**2 * period / n**2
        norm += probability
        moment += (2 * pi * k / period)**2 * probability
    return norm, moment


def record_nodes(s):
    return [[sqrt(s)] + [sqrt(1 - s) if j == k else 0 for k in range(8)]
            for j in range(8)]


def record(x, nodes, angle):
    # Eight bands of width 1/16 and seven gaps of width 1/16, on [1,2].
    cell = 16 * (x - 1 - 1/32)
    if cell <= 0:
        return nodes[0]
    if cell >= 14:
        return nodes[-1]
    index = int(cell) // 2
    gap_pos = cell - (2 * index + 1)
    if gap_pos <= 0:
        return nodes[index]
    a = sin((1 - gap_pos) * angle) / sin(angle)
    b = sin(gap_pos * angle) / sin(angle)
    return [a * u + b * v for u, v in zip(nodes[index], nodes[index + 1])]


def replay():
    nodes = record_nodes(3/8)
    angle = acos(3/8)
    exact_record_cost = 7 * 16 * angle**2 / NORM
    slope = sqrt(0.01 * NORM)
    assert max(abs(sum(a*b for a, b in zip(u, v)) - (1 if j == k else 3/8))
               for j, u in enumerate(nodes) for k, v in enumerate(nodes)) < 1e-14
    previous = None
    for n in (1024, 2048):
        grid = [4 * j / n for j in range(n)]
        f = [probe(x) for x in grid]
        record_signal = [[v * a for v in record(x, nodes, angle)] for a, x in zip(f, grid)]
        norm, raw = coordinate_moment(f, 4)
        phase = [a * cmath.exp(1j * slope * min(1, max(0, x - 1))) for a, x in zip(f, grid)]
        phase_norm, phase_raw = coordinate_moment(phase, 4)
        ports = [coordinate_moment(component, 4) for component in zip(*record_signal)]
        record_norm, record_raw = map(sum, zip(*ports))
        assert max(abs(total - 1) for total in (norm, phase_norm, record_norm)) < 1e-11
        assert abs(raw - BASELINE) < 1e-4
        assert abs((phase_raw - raw) - 0.01) < 0.0001
        assert abs((record_raw - raw) / exact_record_cost - 1) < 0.02
        if previous is not None:
            assert abs(2*(record_raw - raw) - previous - exact_record_cost) < 0.01
        previous = record_raw - raw
        print(f'{n} points: reference={raw:.8f}, phase excess={phase_raw-raw:.8f}, '
              f'eight-record excess={record_raw-raw:.6f}')
    print(f'For Q=0.01 the sharp port error is {sin(slope/2):.8f}; '
          f'the sharp eight-band cost is {exact_record_cost:.8f}.')
    # A narrow calibrated phase defect can hide from finite measurements on the broad probe.
    width = 1e-10
    uses = 1000
    print(f'{uses} calibration packets: trace distance <= {2*sqrt(uses*width/NORM):.8f}; '
          'worst-case distance on the band = 1.')


if __name__ == '__main__':
    replay()
