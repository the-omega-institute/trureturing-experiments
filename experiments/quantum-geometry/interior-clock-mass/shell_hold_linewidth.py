"""Independent bare-basis evolution during both holds and its transfer limits."""
from cmath import exp as phase
from itertools import product
from math import atan, exp, pi, sin, sqrt

from late_clock_transfer import analytic_choi, local_hadamard


def hadamard_density(matrix, bit):
    rows = [local_hadamard(row, bit) for row in matrix]
    columns = [local_hadamard(list(col), bit) for col in zip(*rows)]
    return list(map(list, zip(*columns)))


def bare_hold(matrix, angle, time, rate_a, rate_b):
    def multiplier(i, j):
        delta = int(i % 4 == 3) - int(j % 4 == 3)
        return (phase(1j*angle*delta)
                * exp(-time*(rate_a*bool((i^j) & 2) + rate_b*bool((i^j) & 1))))
    return [[entry*multiplier(i, j) for j, entry in enumerate(row)]
            for i, row in enumerate(matrix)]


def direct(angles, times, rates, b, pinch):
    full = [[0j]*8 for _ in range(8)]
    for bit, prob in enumerate((1-b, b)):
        for i, j in product((bit, bit+6), repeat=2):
            full[i][j] = prob/2
    for target, angle, time in zip((1, 2), angles, times):
        full = hadamard_density(full, target)
        full = bare_hold(full, angle, time, *rates)
        full = hadamard_density(full, target)
        if target == 1:
            full = [[entry*(pinch if (i^j) & 2 else 1)
                     for j, entry in enumerate(row)] for i, row in enumerate(full)]
    def address(index, source):
        return 4*(index//2) + 2*source + index%2
    return [[sum(full[address(i, a)][address(j, a)] for a in (0, 1))
             for j in range(4)] for i in range(4)]


def effective(angles, times, rates, b, pinch):
    t1, t2 = times
    rate_a, rate_b = rates
    b_in = (1-(1-2*b)*exp(-rate_b*t1))/2
    early = pinch*exp(-rate_a*t1)
    raw = analytic_choi(*angles, early, b_in)
    return [[value*(exp(-rate_b*t2) if (i^j) & 1 else 1)
             for j, value in enumerate(row)] for i, row in enumerate(raw)]


def best_damped_sine(q):
    a = 2/q
    return exp(-a*atan(1/a))/sqrt(1+a*a)


def critical_ratio(score):
    lo, hi = 1.0, 200.0
    assert score(lo) < 0 < score(hi)
    for _ in range(70):
        mid = (lo+hi)/2
        if score(mid) > 0:
            hi = mid
        else:
            lo = mid
    return (lo+hi)/2


def main():
    pinch, b = 3/8, 1/4
    worst, count = 0, 0
    for a, c, t1, t2, rates, pop in product(
            (0, 0.9, pi), (-1.7, pi), (0.12, 1), (0.5, 1.9),
            ((0, 0), (0.3, 0.1), (0, 0.7)), (0, b, 0.5)):
        args = ((a, c), (t1, t2), rates, pop, pinch)
        full, reduced = direct(*args), effective(*args)
        worst = max(worst, max(abs(full[i][j]-reduced[i][j])
                               for i, j in product(range(4), repeat=2)))
        count += 1
    assert worst < 1e-14
    q_nec = critical_ratio(lambda q: pinch*best_damped_sine(q)**2-b/(1-b))
    q_cold = critical_ratio(lambda q: pinch*q*best_damped_sine(q)-1)

    def pi_score(q):
        delta = exp(-pi/q)
        return (1+pinch*delta**2)*(1+(1-2*b)*delta)-2
    q_pi = critical_ratio(pi_score)
    for q in (20, 80, 100):
        matrix = direct((pi, pi), (pi/q, pi/q), (1, 1), b, pinch)
        fidelity = (matrix[0][0]+matrix[3][3]+2*matrix[0][3].real).real/2
        assert abs(4*fidelity-2-pi_score(q)) < 1e-14
        peak = atan(q/2)
        assert abs(best_damped_sine(q)-exp(-2*peak/q)*sin(peak)) < 1e-14
    print(f"{count} bare-hold circuits, max Choi discrepancy {worst:.2g}")
    print(f"g/Gamma: required > {q_nec:.6f}; pi-pair threshold {q_pi:.6f}")

    print(f"even at b=0: g/Gamma required > {q_cold:.6f}")

    gravitational_constant = 6.67430e-11
    c = 299792458
    h = 6.62607015e-34
    hbar = h/(2*pi)
    overlap = 1/0.001 - 1/0.002  # inverse metres
    # Newtonian shell potential is constant inside the source radius. Sum all
    # four signed interactions independently of the interval-overlap formula.
    moved_a = ((0.0005, -1), (0.002, 1))
    moved_b = ((0.001, -1), (0.003, 1))
    direct_overlap = sum(da*db/max(ra, rb)
                         for ra, da in moved_a for rb, db in moved_b)
    assert abs(direct_overlap-overlap) < 1e-12
    optical_energy = h*429.228e12
    g = gravitational_constant*overlap*optical_energy**2/(hbar*c**4)
    lifetime = 37
    needed_energy = sqrt((q_nec/lifetime)*hbar*c**4/(gravitational_constant*overlap))
    print(f"two optical quanta: g={g:.6g} /s; g*37s={g*lifetime:.6g}")
    print(f"37 s surrogate: each equal transfer needs > {needed_energy:.6g} J")
    print(f"cold lower energy scale {needed_energy*sqrt(q_cold/q_nec):.6g} J")
    print(f"equivalent mass contrast {needed_energy/c**2:.6g} kg")


if __name__ == "__main__":
    main()
