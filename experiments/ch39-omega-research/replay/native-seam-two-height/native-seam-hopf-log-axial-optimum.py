"""Analytic margins for the pointwise axial optimum in the actual log readout."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


if __name__ == '__main__':
    ctx.prec = 160
    root = Path(__file__).resolve().parent
    axial = run_path(str(root/'native-seam-hopf-numeric-axial-full.py'), run_name='__main__')
    chi = axial['chi']
    rho = axial['rho']
    quarter = arb.pi()/4
    assert (quarter-rho).cos() > chi
    # The signed protocol gives a log-error allowance of at least .255 epsilon
    # by clipping to [0,1] and using the derivative bound 4.
    assert arb('1.02')/4 > arb('.2549')
    # For gamma <= M, the two same-centre positive reports give log halfgap
    # <= rho*epsilon. In the second outer region both nominal values are
    # at least cos(pi/4+rho/2) before amplitude scaling.
    assert rho < arb('.255')
    near_diagonal = 1/(2*arb(2).sqrt()*(1+(quarter+rho/2).cos()))
    assert near_diagonal < arb('.255')
    # The log balance lies to the right of the signed balance. Therefore
    # gamma-M > m and the central mixed-sign gap cannot be binding.
    assert axial['gamma_lower'] > rho
    low, high = Fraction('.376'), Fraction('.377')

    def cubic(value):
        return 2*value**3+value**2+2*value-1

    assert cubic(low) < 0 < cubic(high)
    for _ in range(120):
        midpoint = (low+high)/2
        if cubic(midpoint) < 0:
            low = midpoint
        else:
            high = midpoint
    u = arb(str(low)).union(arb(str(high)))
    exact_rho = 4*(arb.pi()/8-u.atan())
    assert rho.contains(exact_rho)
    gamma_limit = quarter-exact_rho
    coefficient = chi*gamma_limit.sin()/((gamma_limit-exact_rho).cos()+chi*gamma_limit.cos())
    assert arb('.30662') < coefficient < arb('.30663')
    # All balanced angles are below .665. At this angle the first
    # ratio is already larger than the second (or the angle is beyond
    # the whole regular interval). Cross products avoid division.
    gamma = arb('.665')
    margin = arb(1)
    for index in range(660):
        m = (arb(index)/10000).union(arb(index+1)/10000)
        M = exact_rho-m
        D = (gamma-M).cos()
        first_upper = D+chi*(gamma-m).cos()
        first_lower = D+chi*(gamma+m).cos()
        second_upper = D+chi*(gamma+M).cos()
        second_lower = D+chi*(gamma+M).sin()
        difference = first_upper*second_lower-first_lower*second_upper
        assert difference > 0
        margin = min(margin, difference.lower())
    assert margin > arb('.000754')
    amplitude_max = chi/(gamma-exact_rho/2).cos()
    upper_coefficient = amplitude_max*gamma.sin()/(1+amplitude_max*(gamma+exact_rho/2).cos())
    assert upper_coefficient < arb('.33')
    print('Sharp limiting axial log-error coefficient:', coefficient)
    print('Uniform upper bound for the normalized axial log optimum:', upper_coefficient)
