"""Energy-sector transfer for a clock coupled to one radial shell mode."""
from math import exp, pi, sin, sqrt

from sudden_ramsey import ROOTS, shell_scale


def energy_transfer(weights, g2):
    # At resonance |1,k_loaded,battery m> has total energy k+m.
    size = len(weights)
    poisson = [exp(-g2)]
    for k in range(1, size):
        poisson.append(poisson[-1] * g2 / k)
    target = {(k, m): sqrt(poisson[k] * weights[m])
              for k in range(size) for m in range(size)}
    encoded = {}
    affinity = 0.0
    for n, incoming in enumerate(weights):
        energies = [(k, n-k) for k in range(n+1)]
        sector = sum(target[key]**2 for key in energies)
        if incoming == 0:
            continue
        affinity += sqrt(incoming*sector)
        for key in energies:
            encoded[key] = target[key]*sqrt(incoming/sector)
        assert abs(sum(encoded[key]**2 for key in energies) - incoming) < 1e-14
    assert abs(sum(a*a for a in encoded.values()) - 1) < 1e-14
    # Tracing out the battery and radius leaves the inner product with the bare packet.
    visibility = sum(amplitude*target[key] for key, amplitude in encoded.items())
    assert abs(visibility - affinity) < 1e-14
    return affinity, encoded


def check_ensemble(weights, encoded):
    # Joint coordinates are orthogonal in the logical level, including the battery.
    first = list(map(sqrt, weights)) + [0.0]*len(encoded)
    second = [0.0]*len(weights) + list(encoded.values())
    def ket(a, b):
        return [(a*x+b*y)/sqrt(5) for x, y in zip(first, second)]
    a1, a2 = ket(2, 1), ket(1, -2)
    b1, b2 = ket(2, -1), ket(1, 2)
    for i in range(len(first)):
        for j in range(len(first)):
            error = a1[i]*a1[j]+a2[i]*a2[j] - b1[i]*b1[j]-b2[i]*b2[j]
            assert abs(error) < 1e-14


def main():
    spring, _, omega = shell_scale(ROOTS[3])
    g2 = (1e-22)**2/(2*1e-19*spring*omega)
    ideal_gap = 0.8*abs(sin(1.2*pi*g2))
    for size in (1, 8):
        flat = [1/size]*size
        sine = [2/(size+1)*sin(pi*(n+1)/(size+1))**2 for n in range(size)]
        for name, weights in [('uniform', flat), ('sine', sine)]:
            assert abs(sum(weights)-1) < 1e-14
            affinity, encoded = energy_transfer(weights, g2)
            check_ensemble(weights, encoded)
            if size == 1:
                assert abs(affinity - exp(-g2/2)) < 1e-14
            print(f'{size} levels, {name}: visibility factor {affinity:.9f}, '
                  f'extended source-rule gap {ideal_gap*affinity:.9f}')


if __name__ == '__main__':
    main()
