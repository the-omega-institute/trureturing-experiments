"""Bounds used by the exact full-buffer axial single-read optimum."""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx


if __name__ == '__main__':
    ctx.prec = 160
    full = run_path(str(Path(__file__).with_name('native-seam-hopf-numeric-full-range.py')), run_name='__main__')
    rho, chi = full['rho'], full['chi']
    quarter = arb.pi()/4
    assert 0 < rho < arb('.132') < quarter/2
    # The midpoint theta0 of every allowed slope interval is at distance rho/4
    # from collision. The limiting diagonal directions drift by at most rho/2.
    # Every first reference has an invalid direction there, even at epsilon=r*.
    assert arb('.75') > chi
    for maximum in (1/arb(3).sqrt(), arb('.75')):
        second = ((1-maximum**2)/2).sqrt()
        assert (maximum+second)/arb(2).sqrt()-rho/2 > chi
    # The existing a=.84 and gamma=pi/4-.132 last read attains 1.02*epsilon.
    # This rules out the two outer regions of reference angles.
    assert 2*rho < arb('1.02')
    assert 1/arb(2).sqrt() < arb('1.02')
    # The balanced angle remains strictly inside (M, pi/4-M), above M+m.
    gamma_lower = ((rho.cos()-rho.sin())/(rho.cos()+rho.sin()+2*(rho/2).sin())).atan()
    assert gamma_lower > rho
    # With M >= rho/2 and gamma* < pi/4-M, the optimum amplitude is < 1.
    assert (quarter-rho).cos() > chi
    # The central opposite-sign gap cannot bind at gamma*: gamma*-M > m.
    assert 0 < rho/2 < gamma_lower-rho/2 < quarter
    # E(epsilon)/epsilon is strictly increasing. Its denominator D has
    # D >= 1 and D' < .62, while the numerator factor cos(M)-sin(M)
    # has logarithmic derivative at least 1. The sinc factor loses < .023.
    bound = arb('.132')
    assert 2*bound*(bound/2)+2+4*bound-2*(2*bound).cos() < arb('.62')
    assert (bound/2)/(3*(1-(bound/2)**2/6)) < arb('.023')
    assert 1-arb('.62')-arb('.023') > 0
    print('Exact all-numeric single-read axial optimum holds on the entire buffered angle interval.')
    print('The normalized exact optimum is strictly increasing, with infimum', full['sharp_limit'])
