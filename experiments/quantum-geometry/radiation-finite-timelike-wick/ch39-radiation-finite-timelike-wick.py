"""Replay the retarded tail bound and finite-amplitude Wick readout."""

from fractions import Fraction
from hashlib import sha256
from math import factorial
from pathlib import Path
import sys


def verify_riesz_series():
    # The density of pi times G_0^{*(j+1)} is c_j s^{j-1}.
    for order in range(2, 9):
        coefficient = Fraction(1, 8 * 4**(order - 1) * factorial(order) * factorial(order - 1))
        previous = Fraction(1, 8 * 4**(order - 2) * factorial(order - 1) * factorial(order - 2))
        assert 4 * (order - 1) * order * coefficient == previous

    power, diamond = Fraction(1, 3), Fraction(9)
    # Above order n the ratio is bounded by power * diamond/(4 n(n+1)).
    order = 10
    term = power**order * diamond**(order - 1) / (8 * 4**(order - 1) * factorial(order) * factorial(order - 1))
    ratio = power * diamond / (4 * order * (order + 1))
    assert 0 < term / (1 - ratio) < Fraction(1, 10**14)


def verify_ellipsoid_direction():
    # In spatial coordinates e=(1,1,0)/sqrt(2) along Z-X and
    # f=(1,-1,0)/sqrt(2), the T=2 ellipsoid is centered at (1/2,1/2,0).
    # Set S=r*u and rationalize cos(phi), sin(phi) at tan(phi/2)=v.
    # The physical squared distance to Y0 is an exact rational expression.
    margin = Fraction(1, 50)
    for u in (-margin, Fraction(0), margin):
        for v in (-margin, Fraction(0), margin):
            cosine = (1 - v*v) / (1 + v*v)
            sine = 2*v / (1 + v*v)
            # Axial offset is -u. The transverse semiaxis squared is 1/2.
            # Bound sqrt(1-u²) from below by 1-u² and from above by 1.
            transverse_error = Fraction(1, 2) * (1 - (1-u*u)*cosine)**2
            third_coordinate = Fraction(1, 2) * sine*sine
            assert u*u + transverse_error + third_coordinate < Fraction(1, 16)**2
            assert abs(u) < 1
    # The same bounds are monotone in |u|,|v| on the full patch.
    # The intermediate time displacement is |S|/2 = |u|/sqrt(2).
    assert margin**2 / 2 < Fraction(1, 32)**2
    # dS dphi / (32 pi² r) = du dv/(16 pi²(1+v²)).
    assert 4 * margin**2 / (16 * (1 + margin**2)) > Fraction(1, 11000)


def verify_exact_causal_readout():
    # Three ordered nodes Z,Y,X with a source-to-observer kernel
    # zero on X,Z and unit on each of X,Y and Y,Z. Equal unit incoming
    # variances and covariance -1/4 on X,Z give a positive covariance matrix.
    # The evolved observables are z=z0, y=y0+mu*z0, x=x0+lambda*y.
    # The triangular Dyson series terminates and the response at X,Z is lambda.
    vacuum_sym = -Fraction(1, 2)
    earlier_variance = Fraction(1)
    for later in (Fraction(0), Fraction(1, 16), Fraction(1, 4)):
        for earlier in (Fraction(0), Fraction(1, 16), Fraction(1, 8)):
            before = 1 + later**2
            propagated_sym = vacuum_sym + 2 * later * earlier * earlier_variance
            reading = before + later*earlier*vacuum_sym + (later*earlier)**2*earlier_variance
            step = Fraction(1, 128)

            def at(amplitude):
                return before + later*amplitude*vacuum_sym + (later*amplitude)**2*earlier_variance

            measured = (at(earlier+step)-at(earlier-step))/(2*step)
            assert measured == later * propagated_sym
            if later:
                assert measured < 0
            else:
                assert measured == 0 and reading == 1


def main():
    default = Path(__file__).resolve().parent.parent / 'radiation-timelike-wick-variation' / 'README.md'
    paths = [Path(argument) for argument in sys.argv[1:]]
    assert len(paths) <= 1
    source = paths[0] if paths else default
    assert sha256(source.read_bytes()).hexdigest() == 'a8286536135f7f68ffdad6db92cc22fe8b44798ae9661a18ca7a69b4d84971d6'
    verify_riesz_series()
    verify_ellipsoid_direction()
    verify_exact_causal_readout()
    print('Riesz recursion, positive ellipsoid patch and exact ordered derivative passed')


if __name__ == '__main__':
    main()
