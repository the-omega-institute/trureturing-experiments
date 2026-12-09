"""Check the finite phase-hold threshold from raw complex moment matrices."""

from cmath import exp, phase
from math import acos, cos, pi, prod, sqrt
from random import Random


def bisection_for_positive_definite(matrix):
    lower, upper = -1.0, 1.0
    for _ in range(58):
        trial = (lower+upper)/2
        if positive_definite(matrix(trial)):
            lower = trial
        else:
            upper = trial
    return (lower+upper)/2


def positive_definite(matrix):
    """Use Hermitian Schur complements in the supplied basis."""
    matrix = [row[:] for row in matrix]
    for k in range(len(matrix)):
        pivot = matrix[k][k].real
        if pivot <= 0:
            return False
        for i in range(k+1, len(matrix)):
            for j in range(k+1, len(matrix)):
                matrix[i][j] -= matrix[i][k]*matrix[k][j]/pivot
    return True


def jacobi_matrix(z, n, c):
    matrix = [[complex(-c if i == j else 0) for j in range(n)] for i in range(n)]
    matrix[0][0] += z.real
    for i in range(n-1):
        coupling = sqrt(1-abs(z)**2)/2 if i == 0 else 0.5
        matrix[i][i+1] = matrix[i+1][i] = coupling
    return matrix


def moment_matrix(moments):
    """Form the Toeplitz matrix in the monomial basis."""
    def moment(k):
        return moments[k] if k >= 0 else moments[-k].conjugate()

    return [[moment(j-i) for j in range(len(moments))] for i in range(len(moments))]


def arc_matrix(moments, c):
    """Localize the same moments to Re(W) >= c."""
    toeplitz = moment_matrix(moments)
    n = len(moments)-1
    return [[(toeplitz[i][j+1]+toeplitz[i+1][j])/2-c*toeplitz[i][j]
             for j in range(n)] for i in range(n)]


def exponential_moments(z, n):
    return [z**k for k in range(n+1)]


def localizer(z, n, c):
    return arc_matrix(exponential_moments(z,n),c)


def solve(matrix, rhs):
    """Solve a small complex linear system by elimination with pivoting."""
    size = len(rhs)
    rows = [list(row)+[rhs[i]] for i, row in enumerate(matrix)]
    for col in range(size):
        pivot = max(range(col, size), key=lambda i: abs(rows[i][col]))
        rows[col], rows[pivot] = rows[pivot], rows[col]
        scale = rows[col][col]
        assert abs(scale) > 1e-14
        rows[col] = [value/scale for value in rows[col]]
        for i in range(size):
            if i != col:
                scale = rows[i][col]
                rows[i] = [x-scale*y for x,y in zip(rows[i],rows[col])]
    return [row[-1] for row in rows]


def boundary_polynomial(matrix):
    coefficients = solve([row[:-1] for row in matrix[:-1]], [-row[-1] for row in matrix[:-1]])
    coefficients.append(1.0)
    assert max(abs(sum(a*b for a,b in zip(row,coefficients))) for row in matrix) < 2e-11
    return coefficients


def polynomial_value(coefficients, point):
    value = 0j
    for coefficient in reversed(coefficients):
        value = point*value+coefficient
    return value


def polynomial_roots(coefficients):
    """Durand–Kerner iteration for the simple roots in these sample cases."""
    degree = len(coefficients)-1
    if degree == 0:
        return []
    roots = [1.15*exp(2j*pi*(j+0.31)/degree) for j in range(degree)]
    for _ in range(1000):
        corrections = [polynomial_value(coefficients, point)
                       / prod(point-other for i,other in enumerate(roots) if i != j)
                       for j,point in enumerate(roots)]
        roots = [point-delta for point,delta in zip(roots,corrections)]
        if max(map(abs,corrections)) < 2e-13:
            return roots
    raise ArithmeticError("polynomial root iteration did not converge")


def spectrum(moments, c, polynomial):
    n = len(moments)-1
    edge = complex(c,sqrt(1-c*c))
    roots = polynomial_roots(polynomial)
    assert all(abs(abs(w)-1) < 2e-11 and w.real > c for w in roots)
    phasors = [edge.conjugate(), *roots, edge]
    weights = solve([[w**k for w in phasors] for k in range(n+1)], moments)
    assert all(w.real > 0 and abs(w.imag) < 2e-10 for w in weights)
    weights = [w.real for w in weights]
    assert abs(sum(weights)-1) < 2e-10
    error = max(abs(sum(p*w**k for p,w in zip(weights,phasors))-moments[k]) for k in range(n+1))
    assert error < 2e-10
    return weights, phasors, error


def robust_bound(z, c, polynomial):
    """Evaluate coefficients of the nonnegative arc polynomial."""
    n = len(polynomial)
    lag = {k: sum(polynomial[i].conjugate()*polynomial[i+k] for i in range(n-k))
           for k in range(n)}
    lag.update({-k: lag[k].conjugate() for k in range(1,n)})
    coeffs = [(lag.get(k-1,0)+lag.get(k+1,0))/2-c*lag.get(k,0) for k in range(n+1)]
    expectation = coeffs[0].real+2*sum((coeffs[k]*z**k).real for k in range(1,n+1))
    matrix = localizer(z,n,c)
    direct = sum(polynomial[i].conjugate()*matrix[i][j]*polynomial[j]
                 for i in range(n) for j in range(n))
    assert abs(expectation-direct) < 2e-10 and expectation < 0
    return -expectation/(2*sum(map(abs,coeffs[1:])))


def main():
    cases = (0j, 0.4+0j, 0.2+0.45j, -0.55+0.15j, 0.9+0.1j)
    for z in cases:
        phases = []
        min_weight = 1.0
        max_error = 0.0
        robust = []
        previous = 1.0
        for n in range(1,9):
            c = bisection_for_positive_definite(lambda t: localizer(z,n,t))
            prediction = bisection_for_positive_definite(lambda t: jacobi_matrix(z,n,t))
            assert abs(c-prediction) < 2e-12
            assert positive_definite(localizer(z,n,c-1e-7))
            assert not positive_definite(localizer(z,n,c+1e-7))
            assert c < previous
            previous = c
            if z == 0:
                assert abs(c+cos(pi/(n+1))) < 2e-12
            if n == 1:
                assert abs(c-z.real) < 2e-12
            if n == 2:
                assert abs(c-(z.real-sqrt(1-z.imag**2))/2) < 2e-12
            polynomial = boundary_polynomial(localizer(z,n,c))
            weights, phasors, error = spectrum(exponential_moments(z,n),c,polynomial)
            min_weight = min(min_weight,*weights)
            max_error = max(max_error,error)
            narrowed = c+(1-c)/10
            bound = robust_bound(z,narrowed,polynomial)
            compressed = [exp(1j*acos(narrowed)*phase(w)/acos(c))
                          for w in phasors]
            actual_error = max(abs(sum(p*w**k for p,w in zip(weights,compressed))-z**k)
                               for k in range(1,n+1))
            assert 0 < bound <= actual_error+2e-10
            robust.append(bound)
            phases.append(acos(c))
        shown = " ".join(f"{phases[n-1]:.10g}" for n in (1,2,3,4,8))
        print(f"z={z}: h(n=1/2/3/4/8) {shown}")
        print(f"  minimum witness mass {min_weight:.6g}, largest moment error {max_error:.3g}, "
              f"n=4 robust mismatch lower bound {robust[3]:.6g}")
    print("40 raw localizer thresholds, finite spectra, and narrower-band witnesses verified.")


def endpoint_schur(matrix):
    """Eliminate the interior of a Hermitian matrix and keep its endpoints."""
    endpoints = (0, len(matrix)-1)
    middle = range(1,len(matrix)-1)
    block = [[matrix[i][j] for j in middle] for i in middle]
    solutions = [solve(block,[matrix[i][endpoint] for i in middle])
                 for endpoint in endpoints]
    return [[matrix[i][j]-sum(matrix[i][k]*x for k,x in zip(middle,solution))
             for j,solution in zip(endpoints,solutions)] for i in endpoints]


def check_last_hold():
    cases = ((0.4+0j,3), (0.2+0.45j,4), (-0.55+0.15j,6), (0.9+0.1j,8))
    for z,n in cases:
        full_c = bisection_for_positive_definite(lambda c: localizer(z,n,c))
        prefix_c = bisection_for_positive_definite(lambda c: localizer(z,n-1,c))
        c = (full_c+prefix_c)/2
        moments = exponential_moments(z,n)
        ordinary = endpoint_schur(moment_matrix(moments))
        variance = 1-abs(z)**2
        assert abs(ordinary[0][0]-variance) < 2e-12
        assert abs(ordinary[1][1]-variance) < 2e-12 and abs(ordinary[0][1]) < 2e-12

        arc = endpoint_schur(arc_matrix(moments,c))
        diagonal = arc[0][0].real
        off_diagonal = arc[0][1]
        assert diagonal > 0 and abs(arc[1][1]-diagonal) < 2e-12
        assert abs(off_diagonal) > diagonal
        residual = 2*(diagonal/abs(off_diagonal)-1)*off_diagonal
        assert abs(residual) < variance
        moments[-1] += residual
        attained_arc = arc_matrix(moments,c)
        schur = endpoint_schur(attained_arc)
        assert abs(abs(schur[0][1])-diagonal) < 2e-12
        assert positive_definite(moment_matrix(moments))

        polynomial = boundary_polynomial(attained_arc)
        _,_,error = spectrum(moments,c,polynomial)
        # A radial residual with strictly smaller norm misses the arc disk.
        moments[-1] -= 0.001*residual
        assert not positive_definite(arc_matrix(moments,c))
        print(f"z={z}, n={n}: exact-prefix minimum last residual {abs(residual):.9g}, "
              f"witness moment error {error:.3g}.")


def check_real_third_hold():
    """Compare the explicit real-mean result with the complex moment criterion."""
    rng = Random(2348)
    real_means = [-0.9, -0.6, 0.0, 0.4, 0.85]
    real_means.extend(rng.uniform(-0.95, 0.95) for _ in range(40))
    maximum_error = 0.0
    for r in real_means:
        variance = 1 - r**2
        cutoff = (r - sqrt(r**2 + 8)) / 4
        prefix_cutoff = (r - 1) / 2
        raw_cutoff = bisection_for_positive_definite(lambda c: localizer(r, 3, c))
        assert abs(cutoff - raw_cutoff) < 2e-12
        for c in (max(-1, cutoff - 0.03), cutoff, (cutoff + prefix_cutoff) / 2, prefix_cutoff):
            b = max(c, cutoff)
            a = r + variance / (2 * (r - b))
            upper_mass = (r - b) / (a - b)
            assert c <= b < r < a <= 1 + 2e-12 and 0 < upper_mass < 1
            lower_phase = complex(b, sqrt(max(0, 1 - b**2)))
            upper_phase = complex(a, sqrt(max(0, 1 - a**2)))
            moments = [(1 - upper_mass) * (lower_phase**k).real
                       + upper_mass * (upper_phase**k).real for k in (1, 2, 3)]
            gap = variance * (1 + r*b - 2*b**2) / (r - b)
            error = max(abs(moments[0] - r), abs(moments[1] - r**2),
                        abs(moments[2] - r**3 - gap))
            assert error < 2e-12
            maximum_error = max(maximum_error, error)

            arc = endpoint_schur(localizer(r, 3, c))
            schur_gap = 2 * max(0, abs(arc[0][1]) - arc[0][0].real)
            assert abs(gap - schur_gap) < 2e-12
            if c == prefix_cutoff:
                assert abs(gap - variance) < 2e-12
    print(f"45 real-mean cutoffs and 180 explicit spectra verified, "
          f"largest moment error {maximum_error:.3g}.")


if __name__ == "__main__":
    main()
    check_last_hold()
    check_real_third_hold()
