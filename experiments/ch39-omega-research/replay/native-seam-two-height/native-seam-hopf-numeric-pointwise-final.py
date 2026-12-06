"""Analytic post-gate margins for the pointwise minimax certificate."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


if __name__ == '__main__':
    ctx.prec = 160
    root = Path(__file__).resolve().parent
    axial = run_path(str(root/'native-seam-hopf-numeric-axial-full.py'), run_name='__main__')
    chi = axial['chi']
    # Refine the registered positive root of 2u^3+u^2+2u-1.
    lower, upper = Fraction('.376'), Fraction('.377')

    def cubic(value):
        return 2*value**3+value**2+2*value-1

    assert cubic(lower) < 0 < cubic(upper)
    for _ in range(120):
        midpoint = (lower+upper)/2
        if cubic(midpoint) < 0:
            lower = midpoint
        else:
            upper = midpoint
    root_interval = arb(str(lower)).union(arb(str(upper)))
    radius = arb.pi()/8-root_interval.atan()
    rho = 4*radius
    assert axial['rho'].contains(rho)
    coefficient = 2*chi*(arb.pi()/4-rho).sin()/(arb.pi()/4-2*rho).cos()
    assert axial['full']['sharp_limit'].contains(coefficient)
    # The uniform upper bound follows by taking epsilon to zero.
    assert arb('1.0228') < coefficient < arb('1.023')
    # Planar outputs have two orthogonal antipodal pairs. Use the nominal
    # plane reference of transverse amplitude 1/2, at angle pi/8.
    angle = arb.pi()/8
    fixed_gap = (angle.cos()-angle.sin())/2
    assert fixed_gap > 2*(2+arb('1.085'))*radius
    assert arb('.5')+2*radius < chi
    # For axial outputs, the attaining reference at gamma* is always in
    # the interior of the regular region, with a uniform inverse slope.
    assert 2*chi*(axial['gamma_lower']-rho).sin() > arb('.002')
    print('The exact pointwise axial ceiling also fits the planar last-read margins.')
    run_path(str(root/'native-seam-hopf-numeric-pointwise-pre-gate.py'), run_name='__main__')
    print('The exact axial supremum is the complete three-read supremum for every buffer.')
    print('Three numeric acquisitions attain the sharp uniform coefficient', coefficient)
