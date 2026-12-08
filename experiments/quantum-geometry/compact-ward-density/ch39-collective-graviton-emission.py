"""Replay collective single-excitation quadrupole emission and its coalescent limit."""

import cmath
from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb, cos, factorial, fsum, pi, sin


def moment(degree):
    """Exact moment of the normalized TT angular density."""
    if degree % 2:
        return Fraction(0)
    return absolute_moment(degree)


def absolute_moment(degree):
    return Fraction(5, 16) * (
        Fraction(1, degree + 1) + Fraction(6, degree + 3) + Fraction(1, degree + 5)
    )


def density(mu):
    return 5 * (1 + 6 * mu**2 + mu**4) / 32


def integrate(function, left, right, panels=8192):
    step = (right - left) / panels
    total = fsum(
        (1 if i in (0, panels) else 4 if i % 2 else 2) * function(left + i * step)
        for i in range(panels + 1)
    )
    return total * step / 3


def angular_average(function):
    return integrate(lambda mu: density(mu) * function(mu), -1, 1)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def inverse(matrix):
    """Gauss-Jordan elimination with pivoting, for rational or decimal entries."""
    size = len(matrix)
    zero = matrix[0][0] * 0
    rows = [list(row) + [zero + (i == j) for j in range(size)]
            for i, row in enumerate(matrix)]
    for column in range(size):
        pivot = max(range(column, size), key=lambda i: abs(rows[i][column]))
        assert rows[pivot][column] != 0
        rows[column], rows[pivot] = rows[pivot], rows[column]
        scale = rows[column][column]
        rows[column] = [value / scale for value in rows[column]]
        for i in range(size):
            if i != column:
                factor = rows[i][column]
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[column])]
    return [row[size:] for row in rows]


def decimal(rational):
    return Decimal(rational.numerator) / Decimal(rational.denominator)


def overlap(y):
    """Cosine moment series, evaluated in the caller's decimal precision."""
    square = y * y
    power_over_factorial = Decimal(1)
    value = Decimal(1)
    for j in range(1, 100):
        power_over_factorial *= -square / ((2 * j - 1) * (2 * j))
        term = power_over_factorial * decimal(moment(2 * j))
        value += term
        if abs(term) < Decimal("1e-85"):
            return value
    raise ArithmeticError("angular moment series failed to converge")


def check_polarizations():
    # Q/I=(x+i y)⊗(x+i y)/4, contracted with norm-squared-two TT tensors.
    for mu in (-1, -0.6, 0, 0.3, 1):
        for azimuth in (0, 0.47, 1.2):
            axis = (1, 1j, 0)
            e_theta = (mu*cos(azimuth), mu*sin(azimuth), -(1-mu**2)**0.5)
            e_phi = (-sin(azimuth), cos(azimuth), 0)
            a, b = dot(axis, e_theta), dot(axis, e_phi)
            plus = (a*a - b*b) / 4
            cross = a*b / 2
            assert abs(16*(abs(plus)**2 + abs(cross)**2) - (1+6*mu**2+mu**4)) < 1e-12
    assert moment(0) == 1
    assert abs(angular_average(lambda mu: 1) - 1) < 1e-12


def check_two_emitters():
    eta, phase = 0.81, 0.7
    assert absolute_moment(1) == Fraction(65, 96)
    assert absolute_moment(3) == Fraction(55, 128)
    for y in (0.01, 0.3, 1, 2, pi, 5):
        angular_overlap = angular_average(lambda mu: cos(y*mu))
        hemisphere_overlap = 2*integrate(lambda mu: density(mu)*sin(y*mu), 0, 1)
        assert abs(angular_overlap) < 1
        if y <= pi:
            assert hemisphere_overlap > 0
        assert abs(hemisphere_overlap-65*y/96) <= 55*y**3/768 + 1e-12
        # A and B are distinct emitters. An independent localized CM packet at
        # each center has real kick expectation sqrt(eta).
        def rate(mu):
            coherent_amplitude = eta**0.5*(1+cmath.exp(1j*(phase-y*mu)))/2**0.5
            return density(mu)*(1-eta+abs(coherent_amplitude)**2)
        total = integrate(rate, -1, 1)
        imbalance = integrate(rate, 0, 1) - integrate(rate, -1, 0)
        assert abs(total - (1+eta*angular_overlap*cos(phase))) < 1e-10
        assert abs(imbalance - eta*hemisphere_overlap*sin(phase)) < 1e-10
        assert 1-eta <= total <= 1+eta
    print("TT polarization normalization and six two-emitter phase scans passed.")


def check_binomial_states():
    eta = 0.81
    for n in range(1, 7):
        normalization = comb(2*n, n)
        for y in (0.02, 0.1, 0.6, 2, 5):
            def direct(mu):
                amplitude = sum((-1)**j*comb(n,j)*cmath.exp(-1j*j*y*mu)
                                for j in range(n+1))
                return abs(amplitude)**2 / normalization
            integrated = angular_average(direct)
            sine_power = angular_average(lambda mu: 4**n*sin(y*mu/2)**(2*n)/normalization)
            leading = float(moment(2*n))*y**(2*n)/normalization
            remainder = n*float(moment(2*n+2))*y**(2*n+2)/(12*normalization)
            assert abs(integrated-sine_power) < 1e-9
            assert 0 < sine_power <= leading + 1e-12
            assert sine_power >= leading - remainder - 1e-12
            # Equal recoil Gram: unit diagonal and common off-diagonal eta.
            # Compute the corresponding vector norm using an orthogonal
            # residual direction for each emitter and one shared direction.
            for mu in (-0.9, 0, 0.4):
                amplitudes = [(-1)**j*comb(n,j)*cmath.exp(-1j*j*y*mu)/normalization**0.5
                              for j in range(n+1)]
                record_components = [eta**0.5*sum(amplitudes)] + [
                    (1-eta)**0.5*amplitude for amplitude in amplitudes
                ]
                rate = fsum(abs(component)**2 for component in record_components)
                assert abs(rate - (1-eta+eta*direct(mu))) < 1e-12
                assert rate >= 1-eta-1e-12
    print("Thirty binomial states satisfy the sine-power identity and global bounds.")
    print("Ninety recoil-record configurations satisfy the intensity floor.")


def coalescent_coefficient(positions):
    """Compute h_n and the sharp asymptotic coefficient with rational arithmetic."""
    n = len(positions)-1
    # Lagrange leading coefficients solve V beta = (0,...,0,1).
    beta = []
    for x in positions:
        product = Fraction(1)
        for y in positions:
            if x != y:
                product *= x-y
        beta.append(1/product)
    for r in range(n+1):
        assert sum(b*x**r for b,x in zip(beta,positions)) == (r == n)

    # Remove the projection of mu^n on polynomials of lower degree.
    lower_gram = [[moment(r+s) for s in range(n)] for r in range(n)]
    cross = [moment(r+n) for r in range(n)]
    projection = [dot(row,cross) for row in inverse(lower_gram)]
    h = moment(2*n) - dot(cross,projection)
    assert h > 0
    return h/(factorial(n)**2 * dot(beta,beta)), beta, h


def check_coalescent_limit():
    with localcontext() as context:
        context.prec = 90
        for raw_positions in ((0,1), (0,1,2), (-2,0,1,4), (0,1,3,4,6)):
            positions = list(map(Fraction,raw_positions))
            n = len(positions)-1
            constant,beta,h = coalescent_coefficient(positions)
            if raw_positions == (0,1,2):
                assert h == Fraction(40,441)
                assert constant == Fraction(20,1323)
                assert constant < moment(4)/6
            beta = list(map(decimal,beta))
            predicted = decimal(constant)
            for epsilon in map(Decimal,("0.01","0.001","0.0001")):
                # This directly inverts the full angular Gram. In deriving
                # the limit one instead rescales its Vandermonde basis.
                gram = [[overlap(epsilon*decimal(x-y)) for y in positions] for x in positions]
                inverse_gram = inverse(gram)
                scaled = [[epsilon**(2*n)*value for value in row] for row in inverse_gram]
                rank_one = [[x*y*decimal(Fraction(factorial(n)**2)/h) for y in beta]
                            for x in beta]
                relative_error = max(abs(x-y) for row,tgt in zip(scaled,rank_one)
                                     for x,y in zip(row,tgt))/max(abs(x) for row in rank_one for x in row)
                assert relative_error < 100*epsilon**2

                # Positive definiteness gives Rayleigh <= largest eigenvalue
                # <= trace, so reciprocals bracket the rescaled minimum.
                rayleigh = dot(beta,[dot(row,beta) for row in scaled])/dot(beta,beta)
                trace = sum(row[i] for i,row in enumerate(scaled))
                assert 0 < rayleigh <= trace
                lower, upper = 1/trace, 1/rayleigh
                assert abs(lower/predicted-1) < 100*epsilon**2
                assert abs(upper/predicted-1) < 100*epsilon**2
                if raw_positions == (0,1,2):
                    a,b = gram[0][1],gram[0][2]
                    # Reflection splits the 3x3 matrix into an odd
                    # eigenvector and a 2x2 even block.
                    exact_min = min(1-b,1+b/2-(b*b/4+2*a*a).sqrt())/epsilon**4
                    assert lower <= exact_min <= upper
            print(f"Positions {raw_positions}: h={h}, minimum coefficient={constant}, "
                  f"rescaled eigenvalue in [{lower:.12g}, {upper:.12g}] at epsilon={epsilon}.")


def main():
    check_polarizations()
    check_two_emitters()
    check_binomial_states()
    check_coalescent_limit()


if __name__ == "__main__":
    main()
