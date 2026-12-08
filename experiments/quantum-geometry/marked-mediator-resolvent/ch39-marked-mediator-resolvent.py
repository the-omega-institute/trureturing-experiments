"""Replay a boson shell control for phase recovery with a divergent ground shift."""

from cmath import exp as cexp, log as clog
from math import atanh, exp, isclose, log, log1p, sin, sqrt, tanh


def cutoff(radius, time, coupling):
    bare_energy = 0.0
    log_ground_atom = 0.0
    log_characteristic = 0j
    offdiag_squared = 0.0
    for n in range(1, radius + 1):
        multiplicity = n**2
        pair = coupling / n
        frequency = sqrt(n**2 - pair**2)
        bare_energy -= multiplicity * pair**2 / (2 * (n + frequency))
        squeeze = atanh(pair / n) / 2
        tau_squared = tanh(squeeze)**2
        log_atom_one = log1p(-tau_squared) / 2
        log_ground_atom += multiplicity * log_atom_one
        log_characteristic += multiplicity * (
            log_atom_one - clog(1 - tau_squared * cexp(2j * time * frequency)) / 2
        )
        offdiag_squared += multiplicity * (pair * sin(time * frequency) / frequency)**2
    return bare_energy, exp(log_ground_atom), cexp(log_characteristic), offdiag_squared


def main():
    coupling = 0.6
    time = 0.73
    first = cutoff(512, time, coupling)
    second = cutoff(1024, time, coupling)
    third = cutoff(2048, time, coupling)
    target_shift = -(coupling**2 / 4) * log(2)
    assert isclose(third[0] - second[0], target_shift, rel_tol=5e-4)
    assert 0.8 < third[1] < second[1] < first[1] < 1
    assert abs(third[2] - second[2]) < abs(second[2] - first[2]) < 0.001
    assert 0 <= first[3] <= second[3] <= third[3] < 1
    assert abs(cexp(1j * time * (third[0] - second[0])) - 1) > 0.01
    assert abs(cutoff(64, 0, coupling)[2] - 1) < 1e-12

    print(f"bare energy per cutoff doubling: {third[0] - second[0]:.8f}")
    print(f"vacuum atom at the shifted ground: {third[1]:.8f}")
    print(f"shifted characteristic at t={time}: {third[2]:.8f}")
    print(f"squared Hilbert–Schmidt norm of the off-diagonal flow: {third[3]:.8f}")


if __name__ == "__main__":
    main()
