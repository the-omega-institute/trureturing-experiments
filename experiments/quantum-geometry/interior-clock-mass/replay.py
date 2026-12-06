"""Resolve the mechanical response of the eight thin-shell clock settings."""
from decimal import Decimal, getcontext
from fractions import Fraction
from math import prod

getcontext().prec = 85
D = Decimal
ROOTS = tuple(Fraction(1, 2) + Fraction(j, 28) for j in range(8))


def decimal(x):
    return D(x.numerator) / D(x.denominator)


NODES = tuple(map(decimal, ROOTS))


def adm(k, load):
    """Solve the ordinary, static junction for the exterior Schwarzschild mass."""
    radius = 2 / (1 - k*k)
    proper_mass = 2 / (1 + k) + prod(k - node for node in NODES)**2
    interior_root = (1 - 2*load/radius).sqrt()
    exterior_root = interior_root - proper_mass/radius
    assert exterior_root > 0
    return radius * (1 - exterior_root**2) / 2


def equilibrium(node, load):
    # Centered differences of the junction mass use no analytic response coefficient.
    step = D('1e-21')

    def slope(k):
        return (adm(k + step, load) - adm(k - step, load)) / (2*step)

    left, right = node - D('0.001'), node + D('0.001')
    assert slope(left) < 0 < slope(right)
    while right - left > D('1e-33'):
        mid = (left + right) / 2
        if slope(mid) < 0:
            left = mid
        else:
            right = mid
    k = (left + right) / 2
    assert adm(k + step, load) + adm(k - step, load) > 2*adm(k, load)
    return k, adm(k, load)


def coefficients(k):
    radius = 2 / (1 - k*k)
    proper_mass = 2 / (1 + k)
    spring = 2*k * prod(k - root for root in ROOTS if root != k)**2
    fixed = -proper_mass / radius**2
    return tuple(map(decimal, (-1/spring, fixed, fixed - 1/spring)))


def main():
    load = D('1e-22')  # fraction of the empty-shell ADM mass
    stationary = []
    print('j    dk/dload       fixed E″       relaxed E″    finite-difference rel. error')
    for j, (k, node) in enumerate(zip(ROOTS, NODES)):
        shift, fixed, relaxed = coefficients(k)
        assert abs(adm(node, 0) - 1) < D('1e-80')
        moved, e1 = equilibrium(node, load)
        _, e2 = equilibrium(node, 2*load)
        fixed_fd = (adm(node, 2*load) - 2*adm(node, load) + 1) / load**2
        relaxed_fd = (e2 - 2*e1 + 1) / load**2
        error = abs(relaxed_fd / relaxed - 1)
        assert abs(fixed_fd / fixed - 1) < D('1e-18')
        assert abs((moved - node) / (load*shift) - 1) < D('0.001')
        assert abs((e1 - 1 - node*load) / (relaxed*load**2/2) - 1) < D('0.001')
        assert error < D('0.001')
        stationary.append(e1)
        print(f'{j}  {shift: .5E}   {fixed: .5E}   {relaxed: .5E}   {error:.3E}')
    # At the old eight-interval revival, the 0-to-1 conditional phase on
    # paths 3 and 0 would differ by 6π in the test-clock limit.
    pi = D('3.1415926535897932384626433832795028841971693993751')
    delta = 56*pi*((stationary[3] - stationary[0])/load - (NODES[3] - NODES[0]))
    leading = 28*pi*(coefficients(ROOTS[3])[2] - coefficients(ROOTS[0])[2])*load
    assert abs(delta / leading - 1) < D('0.001')
    split = (stationary[7] - stationary[0]) / load
    assert abs(split - D('0.25')) < D('1e-7')
    print(f'Branch 7 minus branch 0 exterior ADM, per load: {split:.12f}')
    print(f'Signed 3-minus-0 transition phase excess in E*t/hbar at 8T: {delta:.9E} rad')


if __name__ == '__main__':
    main()
