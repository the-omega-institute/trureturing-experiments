"""Replay moving-channel cancellation in the fixed physical oscillator chart."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from contextlib import redirect_stdout
from io import StringIO

import mpmath as mp

TWO_SHA = "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"
CHANNEL_SHA = "a4358004e9554ea772968b6143525700cc2a868d3f4c9dcf77741d023c842987"


def fixed_chart(channel, two, X):
    """Return the physical Weyl polynomial."""
    canonical = channel["frozen_symbol"](two, X)
    t = mp.sqrt(channel["real"](X))
    cs = 1/mp.sqrt(3)
    alpha = mp.sqrt(2/(2*mp.pi)**3)/(3*cs)
    gamma = 3*alpha**2/t
    matrix = channel["identity_rows"]()
    for j in range(2):
        omega = cs*(j+1)
        d = alpha*mp.sqrt(omega/gamma)
        b = 1/(omega*t)
        k = 2*j
        matrix[k][k], matrix[k][k+1] = -2*d*b, d
        matrix[k+1][k], matrix[k+1][k+1] = 3*d*b, -3*d
        assert abs(3*d*d*b-1) < mp.mpf("1e-70")
    return channel["substitute"](canonical, matrix)


def slope_and_speed(channel, two, X):
    t = mp.sqrt(channel["real"](X))
    with redirect_stdout(StringIO()):
        table = two["tables"]()
    terms = [(p[3], p[4], channel["real"](value))
             for p, value in table.items() if p[0]+p[1]==0]
    x = channel["real"](X)

    def f(r):
        return sum(c*r**j*x**k for j,k,c in terms)

    def f_r(r):
        return sum(j*c*r**(j-1)*x**k for j,k,c in terms if j)

    def f_X(r):
        return sum(k*c*r**j*x**(k-1) for j,k,c in terms if k)

    r = mp.findroot(f, (mp.mpf("1.3494"), mp.mpf("1.3495")))
    assert f_r(r)>0
    r_prime = -2*t*f_X(r)/f_r(r)
    b = 1/((2/mp.sqrt(3))*t)
    y = (2*r+3)*b/(r+3)
    y_prime = b*3*r_prime/(r+3)**2-y/t
    return y, y_prime


def main():
    parser = ArgumentParser(description=__doc__)
    directory = Path(__file__).resolve().parent.parent
    parser.add_argument("--two", type=Path, default=directory/
        "radiation-two-standing-drift/ch39-radiation-two-standing-drift.py")
    parser.add_argument("--channels", type=Path, default=directory/
        "radiation-two-standing-quantum-channels/ch39-radiation-two-standing-quantum-channels.py")
    args = parser.parse_args()
    assert sha256(args.two.read_bytes()).hexdigest()==TWO_SHA
    assert sha256(args.channels.read_bytes()).hexdigest()==CHANNEL_SHA
    mp.mp.dps = 85
    two, channel = run_path(str(args.two)), run_path(str(args.channels))
    X = Q("0.02746")
    poly = fixed_chart(channel,two,X)
    y,y_prime = slope_and_speed(channel,two,X)
    g = channel["pure_derivative"](poly,y)
    assert abs(channel["pure_slope"](poly,y))<mp.mpf("1e-60")
    assert g>0>y_prime
    print("physical outgoing slope",mp.nstr(y,15),
          "flux",mp.nstr(g,15),"speed",mp.nstr(y_prime,15))
    # At t=t_* the analytic time-change factor and d tau/dt are both one.
    # Adding y'/2 to the shear symbol includes the moving quadratic phase.
    tail,beta = channel["diagonalized_tail"](poly,y)
    moving = dict(tail)
    moving[(0,0,2,0)] += y_prime/2
    for n in (0,1,4,9):
        gamma = -mp.mpf("1.5")-mp.j*(moving[(0,0,2,0)]-beta*(2*n+1))/g
        fixed_gamma = -mp.mpf("1.5")-mp.j*(tail[(0,0,2,0)]-beta*(2*n+1))/g
        # Omitting the connection leaves a nonzero leading moving residual.
        assert abs((gamma-fixed_gamma).imag)>1
        for sign in (-1,1):
            channel["check_channel"](moving,beta,g,n,sign)
    print("Fixed-chart moving phase and cubic cancellation passed.")


if __name__ == "__main__":
    main()
