"""Replay finite weak lapse interface and C1 regularization."""
from fractions import Fraction as Q
from math import exp, sqrt


def limit_flux(s):
    return 2*(sqrt(1-s)-(1-s))


def regularized_initial_flux(epsilon, cells=40000):
    # Exponential finite-volume integrating step with constant coefficient
    # at the midpoint of each cell in the smooth region.
    h = epsilon/cells
    q = 0.
    for i in range(cells):
        s = (i+.5)*h
        x = s/epsilon
        k = (3*x-x**3)/2-s
        assert k > 0
        c = .5/k
        e = exp(-c*h)
        q = e*q+(1-e)/c
    return q


def main():
    # For homogeneous half q=c sqrt(1-s) the lapse integral is 2c.
    # Under the symmetric pointwise representative, the corner atom
    # determined by signed c+ and c- cancels both half masses.
    for cp, cm in [(Q(1),Q(2)),(Q(1),-Q(1)),(Q(-2),Q(3))]:
        corner = -2*(cp+cm)
        assert (2*cp+2*cm+corner)/2 == 0
        assert corner/2+cp+cm == 0
    # In the limit source=1, half lapse mass=2, so a*mass=2
    # on the total circle of length 2.
    assert Q(1,2)*(2+2) == 2

    for epsilon in [1/8,1/32,1/128,1/512]:
        q = regularized_initial_flux(epsilon)
        q_fine = regularized_initial_flux(epsilon,80000)
        assert abs(q-q_fine) < 1e-8*epsilon+1e-10
        q0 = limit_flux(epsilon)
        assert 0 < q < epsilon and 0 < q0 < epsilon
        inner_mass = 2*(epsilon-q)
        inner_limit_mass = 2*(epsilon-q0)
        outer_difference_mass = 2*abs(q-q0)
        bound = 2*(inner_mass+inner_limit_mass+outer_difference_mass)
        assert bound <= 8*epsilon
        print(f"epsilon={epsilon:g} flux={q:.9g} outer-L1={2*outer_difference_mass:.6g} "
              f"total-L1-bound={bound:.6g}")


if __name__ == "__main__":
    main()
