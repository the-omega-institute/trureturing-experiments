"""Recompute the radial load and four-branch environment-record examples."""
from cmath import exp as cexp, phase
from fractions import Fraction as Q
from itertools import combinations
from math import cos, exp, isclose, log, sqrt


PAIRS = tuple(combinations(range(4), 2))


def shell_loads():
    radius = Q(10)
    forces = {}
    for a, (mass, f) in enumerate(((Q("1.3875"), Q(".85")), (Q("1.472"), Q(".84")))):
        assert f*f == 1 - 2*mass/radius
        for b, proper in enumerate((Q(".5"), Q(".7"))):
            z = f - proper/radius
            slope = (proper*mass/f + proper**2/2)/radius**2
            forces[a, b] = -slope
            # Static pressure and no-flux surface conservation at this radius.
            pressure_over_density = (1/(f*z) - 1)/4
            proper_slope = -2*proper*pressure_over_density/radius
            assert slope + z*proper_slope == 0

    order = ((0, 0), (1, 0), (0, 1), (1, 1))
    values = [forces[branch] for branch in order]
    assert values == [Q(-4, 425), Q(-841, 84000), Q(-2359, 170000), Q(-883, 60000)]
    gaps = {(i, j): (values[i]-values[j])**2 for i, j in PAIRS}
    assert max(gaps, key=gaps.get) == (0, 3) and min(gaps, key=gaps.get) == (0, 1)
    ratio = gaps[0, 3]/gaps[0, 1]
    assert ratio == Q(1434667129, 18361225)
    print("Loads (00,10,01,11) in c^4/G:", ", ".join(map(str, values)))
    print(f"Static supported slopes cancel exactly; exponent ratio {ratio} = {float(ratio):.8f}")
    print(f"At V00,11 = 0.80, V00,10 = {.8**float(1/ratio):.8f}")


def inner(a, b):
    return sum(x.conjugate()*y for x, y in zip(a, b))


def split_record():
    r = .75
    u = sqrt(-log(r)/2)
    measured = (u, u, -u, -u)
    gaussian = r*r
    real_schur = r/(2-r)
    magnitude_schur = r/sqrt(2-r*r)
    assert gaussian < real_schur < magnitude_schur < r
    gamma = -log(gaussian)

    # The centered deficit ΓJ−xxᵀ has eigenvalue Γ on two independent
    # within-group contrasts and zero on the constant and group vectors.
    contrasts = ((1, -1, 0, 0), (0, 0, 1, -1), (1, 1, -1, -1), (1, 1, 1, 1))
    for v, eigen in zip(contrasts, (gamma, gamma, 0, 0)):
        for i, x in enumerate(measured):
            action = gamma*(v[i] - sum(v)/4) - x*inner(measured, v)
            assert abs(action-eigen*v[i]) < 1e-12

    # Two real orthogonal coordinates realize the hidden rank-two magnitude Gram.
    d = sqrt(gamma/2)
    hidden = ((d, 0), (-d, 0), (0, d), (0, -d))
    for i, j in PAIRS:
        squared_distance = (measured[i]-measured[j])**2
        squared_distance += sum((x-y)**2 for x, y in zip(hidden[i], hidden[j]))
        assert isclose(exp(-squared_distance/2), gaussian)

    for target, complex_phases in ((real_schur, False), (magnitude_schur, True)):
        a, b = sqrt((1+target)/2), sqrt((1-target)/2)
        # At the real threshold the transverse axes are orthogonal.
        # For the magnitude threshold they differ by the phase i on the same axis.
        transverse = (1j*b, 0) if complex_phases else (0, b)
        records = ((a, b, 0), (a, -b, 0),
                   (a, *transverse), (a, -transverse[0], -transverse[1]))
        for i, j in PAIRS:
            measured_visibility = exp(-(measured[i]-measured[j])**2/2)
            value = measured_visibility*inner(records[i], records[j])
            assert isclose(abs(value), target)
            if not complex_phases:
                assert abs(value-target) < 1e-12

    # Every pair individually allows s=2/3. The two frame operators'
    # Hilbert-Schmidt bound requires 4(s/r)^2 ≤ 2+2s², which this example violates.
    attempted = Q(2, 3)
    assert attempted < Q(3, 4) and 4*(attempted/Q(3, 4))**2 > 2+2*attempted**2
    print(f"At r={r:g}: thermal magnitudes {gaussian:.8f} (hidden rank 2), "
          f"real Schur {real_schur:.8f}, Schur magnitudes {magnitude_schur:.8f}")
    print("s=2/3 passes all pairwise caps and violates the four-branch magnitude bound.")


def weyl_loop():
    # Vacuum displacements in two modes. Their real quadrature vectors are
    # the vertices of a regular tetrahedron with squared edge length 2.
    points = ((.5+.5j, .5), (.5-.5j, -.5), (-.5+.5j, -.5), (-.5-.5j, .5))
    quotient = {}
    for i, j in PAIRS:
        a, b = points[i], points[j]
        overlap = cexp(inner(a, b) - (inner(a, a)+inner(b, b))/2)
        assert isclose(abs(overlap), exp(-1))
        quotient[i, j] = exp(-1)/overlap
    cycle = quotient[0, 1]*quotient[1, 2]*quotient[0, 2].conjugate()
    # The unit diagonal/off-diagonal moduli make the 3×3 determinant 2Re(cycle)−2.
    determinant = 2*(cycle.real-1)
    assert isclose(abs(phase(cycle)), 1) and isclose(determinant, 2*(cos(1)-1))
    assert determinant < 0
    print(f"Weyl quotient loop {phase(cycle):.8f} rad, principal determinant {determinant:.8f}")


if __name__ == "__main__":
    shell_loads()
    split_record()
    weyl_loop()
