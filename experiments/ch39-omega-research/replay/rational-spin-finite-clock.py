from argparse import ArgumentParser
from fractions import Fraction
from math import isqrt
from pathlib import Path
from runpy import run_path

from mpmath import iv


def theta_node(mesh, scale):
    ratio = max(mesh / scale, scale / mesh)
    stretch = point(ratio)
    density = iv.mpf(0)
    for index in range(1, 9):
        argument = iv.pi * index**2 * stretch**2
        density += (4 * argument**2 - 6 * argument) * iv.exp(-argument)
    return iv.sqrt(point(mesh / scale) * stretch) * density / point(mesh)


def mesh_weights(scale):
    # Composite Simpson on each integer bin, followed by positive interpolation.
    low, high = scale // 8, scale * 8
    weights = {mesh: iv.mpf(0) for mesh in range(low, high + 1)}
    for mesh in range(low, high):
        for tick, coefficient in enumerate((1, 4, 2, 4, 1)):
            fraction = Fraction(tick, 4)
            mass = theta_node(mesh + fraction, scale) * coefficient / 12
            weights[mesh] += mass * point(1 - fraction)
            weights[mesh + 1] += mass * point(fraction)
    total = sum(weights.values())
    assert total.a > 0 and all(weight.a > 0 for weight in weights.values())
    return {mesh: weight / total for mesh, weight in weights.items()}


def von_mangoldt_support(limit):
    composite = bytearray(limit + 1)
    for number in range(2, isqrt(limit) + 1):
        if not composite[number]:
            start = number**2
            composite[start:limit + 1:number] = b'\1' * ((limit - start) // number + 1)
    support = []
    for prime in range(2, limit + 1):
        if composite[prime]:
            continue
        rate = iv.log(prime)
        power = prime
        while power <= limit:
            support.append((power, rate / (power * iv.sqrt(power))))
            power *= prime
    return sorted(support, key=lambda item: item[0])


def clock_root_amplitudes(scales, energies, masses):
    weights = {scale: mesh_weights(scale) for scale in scales}
    limit = 32 * 8 * max(scales)
    support = von_mangoldt_support(limit)
    energies_by_scale = {scale: [iv.mpf(1) for _ in energies] for scale in scales}
    base = 2 * iv.sqrt(iv.pi)
    drift = (iv.log(iv.pi) + iv.euler + iv.pi / 2 + 3 * iv.log(2)) / (2 * base)
    for mesh in sorted(set().union(*(row.keys() for row in weights.values()))):
        upper = min(mesh**2, 32 * mesh)
        mass_decay = iv.exp(-iv.mpf(1) / mesh)
        heat_decays = [iv.exp(-energy / mesh) for energy in energies]
        jump_sums = [iv.mpf(0) for _ in energies]
        for power, rate in support:
            if power > upper:
                break
            weighted_rate = rate * mass_decay**power
            for index, decay in enumerate(heat_decays):
                jump_sums[index] += weighted_rate * (1 - decay**power)
        spectral = [iv.sqrt(mesh) * jump / base + drift * energy / iv.sqrt(mesh)
                    for jump, energy in zip(jump_sums, energies)]
        for scale, row in weights.items():
            if mesh in row:
                for index, value in enumerate(spectral):
                    energies_by_scale[scale][index] += row[mesh] * value
    # For these meshes, beyond 32N the omitted rate is below e^-32:
    # use log(n) <= sqrt(n) and (1-e^(-1/N))^-1 <= N+1 in the geometric tail.
    assert 8 * max(scales) <= 256
    tail = iv.mpf([0, iv.exp(-32).b])
    return {scale: sum(weight * iv.exp(-(exponent + tail) / 4)
                       for exponent, weight in zip(exponents, masses))
            for scale, exponents in energies_by_scale.items()}


if __name__ == '__main__':
    parser = ArgumentParser(description='Interval replay of the two-scale spin clock on the given graph.')
    parser.add_argument('--graph', choices=('triangles', 'squares'), default='squares')
    graph = parser.parse_args().graph
    examples = {
        'triangles': (2, 'rational-spin-shared-triangles.py', '0.00090749841190838', '0.00090749841190847'),
        'squares': (3, 'rational-spin-two-squares.py', '-0.00164835643733661', '-0.00164835643733649'),
    }
    branch_length, proof_name, lower_text, upper_text = examples[graph]
    iv.dps = 35
    here = Path(__file__).parent
    spectral = run_path(str(here / 'rational-spin-clock-spectrum.py'))
    point = spectral['exact_interval']
    _, energies, masses = spectral['root_spectrum'](branch_length)
    amplitudes = clock_root_amplitudes((16, 32), energies, masses)
    hopf = run_path(str(here / proof_name))['hopf_k']
    gap = point(hopf[0] - hopf[1]) * (amplitudes[16]**2 - amplitudes[32]**2)
    print('alpha_16 =', amplitudes[16])
    print('alpha_32 =', amplitudes[32])
    print('Two-scale signed Hopf gap =', gap)
    lower = point(Fraction(lower_text))
    upper = point(Fraction(upper_text))
    assert lower.b < gap.a and gap.b < upper.a, gap
