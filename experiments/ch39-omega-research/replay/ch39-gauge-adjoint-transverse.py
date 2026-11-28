"""Goldstone slopes from the canonically normalized SU(5) tree Hessian."""
import sympy as sp


def potential(matrix):
    square = matrix * matrix
    return (square * square).trace() - sp.Rational(7, 30) * square.trace()**2


def verify():
    s, t, v, eta = sp.symbols("s t v eta", real=True)
    eigenvalues = sp.symbols("d:5", real=True)
    background = sp.diag(*eigenvalues)
    trace_square = (background * background).trace()

    # Permutations take this pair to any of the six cross-block pairs.
    d, e = eigenvalues[0], eigenvalues[3]
    pair_mass = 2 * eta * (d**2 + d*e + e**2 - sp.Rational(7, 30) * trace_square)
    for phase in (1, sp.I):
        mode = sp.zeros(5)
        mode[0, 3] = phase / sp.Integer(2)
        mode[3, 0] = sp.conjugate(phase) / sp.Integer(2)
        assert (mode * mode).trace() == sp.Rational(1, 2)
        mass = eta * sp.diff(potential(background + s*mode), s, 2).subs(s, 0)
        assert sp.expand(mass - pair_mass) == 0

    a, b, c = sp.symbols("a b c", real=True)
    h = (a, b, -a-b)
    k = (c, -c)
    ray = sp.diag(-2, -2, -2, 3, 3)
    transverse = sp.diag(*h, *k)
    displaced = v*ray + t*transverse
    squared_norm = (displaced * displaced).trace()
    slopes = []
    for i in range(3):
        for j in range(2):
            first, second = displaced[i, i], displaced[3+j, 3+j]
            eigenmass = 2*eta*(first**2 + first*second + second**2
                               - sp.Rational(7, 30)*squared_norm)
            assert sp.expand(eigenmass.subs(t, 0)) == 0
            slope = sp.expand(sp.diff(eigenmass, t).subs(t, 0))
            assert sp.expand(slope - eta*v*(-2*h[i] + 8*k[j])) == 0
            slopes.extend((slope, slope))

    octet_norm = sum(item**2 for item in h)
    triplet_norm = sum(item**2 for item in k)
    expected = eta**2*v**2*(16*octet_norm + 384*triplet_norm)
    assert len(slopes) == 12
    assert sp.expand(sum(slope**2 for slope in slopes) - expected) == 0
    radial = ray/sp.sqrt(60)
    radial_entry = sp.diff(eta*potential(displaced + s*radial), s, 2).subs(s, 0)
    assert sp.expand(radial_entry.subs(t, 0)) == 0
    assert sp.expand(sp.diff(radial_entry, t).subs(t, 0)) == 0

    # The canonical octet and triplet representatives each have trace square 1/2.
    log_coefficient = expected / (64*sp.pi**2)
    octet = sp.simplify(log_coefficient.subs({a: sp.Rational(1, 2), b: -sp.Rational(1, 2), c: 0}))
    triplet = sp.simplify(log_coefficient.subs({a: 0, b: 0, c: sp.Rational(1, 2)}))
    assert octet == eta**2*v**2/(8*sp.pi**2)
    assert triplet == 3*eta**2*v**2/sp.pi**2
    print("Real Goldstone modes:", len(slopes))
    print("Canonical t^2 log(|t|/v) coefficients:", octet, triplet)
    print("Triplet/octet ratio:", sp.simplify(triplet/octet))


if __name__ == "__main__":
    verify()
