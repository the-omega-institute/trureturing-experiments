"""Finite coefficient and radial-profile replay for coupled transverse channels."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from math import log
from pathlib import Path
from runpy import run_path

import mpmath as mp
from scipy.integrate import quad

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "channels": ("radiation-two-standing-quantum-channels", "a4358004e9554ea772968b6143525700cc2a868d3f4c9dcf77741d023c842987"),
    "moving": ("radiation-two-standing-moving-loss", "d80764c66f4bf8b67fa242f63834fd0c13c0f2868fa03cfd803464cff729a0f1"),
    "critical": ("radiation-coupled-critical-packets", "8e536a081c459d24c80ec4cf3a3879122644e46f110816352a08c7d9a52a16be"),
}


def profile_check(kappa, weight, radius):
    """Bounds on the smooth cutoff profile, independent of its transition."""
    # beta0=1/2, z=kappa*s=kappa*x^2/R^2.
    # chi1 is 0 for x<=sqrt(R) and 1 for x>=2sqrt(R), 0<=chi1<=1.
    z_lo = kappa / radius
    z_hi = 4 * z_lo
    lower = mp.exp(-z_hi)
    upper = mp.exp(-z_lo)
    # An independent smooth transition with exactly the prescribed support.
    def integrand(z):
        a = mp.sqrt(radius*z/kappa)
        if a <= 1:
            return 0.0
        if a >= 2:
            return float(mp.exp(-z))
        bump = lambda s: mp.exp(-1/s)
        cutoff = bump(a-1)/(bump(a-1)+bump(2-a))
        return float(cutoff**2 * mp.exp(-z))

    first = quad(integrand, float(z_lo), float(z_hi), epsabs=1e-12)[0]
    ratio = mp.mpf(first) + lower
    assert lower <= ratio <= upper + mp.mpf("1e-11")
    # Expected norm^2 is w0^2/(2*kappa) times this radial ratio.
    mass = weight**2/(2*kappa)*ratio
    return ratio, mass


def main():
    parser = ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parent.parent
    for key, (name, _) in PINS.items():
        parser.add_argument("--"+key, type=Path, default=root/name/("ch39-"+name+".py"))
    args = parser.parse_args()
    source = {}
    for key, (_, digest) in PINS.items():
        path = getattr(args, key)
        assert sha256(path.read_bytes()).hexdigest() == digest, path
        source[key] = run_path(str(path))

    mp.mp.dps = 85
    two, channels, moving, critical = (source[key] for key in PINS)
    moment = Q("0.02746")
    t = mp.sqrt(channels["real"](moment))
    poly = moving["fixed_chart"](channels, two, moment)
    y_o, y_prime = moving["slope_and_speed"](channels, two, moment)
    analytic = critical["actual_symbol"](two)
    # Independent Laurent polynomial reproduction of the quartic in the physical chart.
    for powers, value in poly.items():
        if sum(powers) == 4:
            reproduced = sum(a*t**key[4] for key, a in analytic.items() if key[:4] == powers)
            assert abs(reproduced-value) < mp.mpf("1e-65")
    pure = [(key[3], key[4], value) for key,value in analytic.items()
            if key[0]+key[1] == 0 and key[2]+key[3] == 4]

    def root_polynomial(y):
        return sum(a*t**k*y**j for j,k,a in pure)

    # Second root computed from its distinct raw slope bracket.
    b = 1/((2/mp.sqrt(3))*t)
    y_i = mp.findroot(root_polynomial, (b*(2*mp.mpf("1.3642")+3)/(mp.mpf("1.3642")+3),
                                        b*(2*mp.mpf("1.3644")+3)/(mp.mpf("1.3644")+3)))
    data = []
    for y in (y_o, y_i):
        g = channels["pure_derivative"](poly,y)
        # At the reading t=t_* the positive time reparameterization has unit scale.
        # The multiplicative drift correction in A' is proportional to p and vanishes here.
        d = sum(k*a*t**(k-1)*y**j for j,k,a in pure if k)
        w = (1+y*y)/2
        assert abs(root_polynomial(y)) < mp.mpf("1e-60")
        assert d>0 and g!=0
        tail,beta = channels["diagonalized_tail"](poly,y)
        assert beta>0
        # This is the coefficient of each transverse number operator in the exact x^2 row.
        transverse = {(i,j):a for (i,j,k,l),a in tail.items() if k==2 and l==0 and i+j==2}
        assert abs(transverse[2,0]+beta)+abs(transverse[0,2]+beta) < mp.mpf("1e-60")
        assert abs(transverse.get((1,1),0)) < mp.mpf("1e-60")
        for n in (0,1,4,9):
            row = {}
            for (i,j),a in transverse.items():
                row = channels["vector_add"](row,channels["transverse_weyl"]({n:1},i,j),a)
            assert abs(row[n]+beta*(2*n+1)) < mp.mpf("1e-60")
            assert sum(abs(value) for index,value in row.items() if index!=n) < mp.mpf("1e-60")
        print("slope",mp.nstr(y,14),"g",mp.nstr(g,14),"d",mp.nstr(d,14),
              "transverse frequency",mp.nstr(2*beta,14))
        data.append((g,d,w))
    g,d,w = data[0]
    assert g>0>data[1][0]
    assert abs(d+g*y_prime) < mp.mpf("1e-60")
    kappa = d/g
    # Numerically integrate the normalized outgoing residual test with b=e^{-kappa*s/2}.
    # Change to z=kappa*s to resolve the small radial scale without underflow.
    def residual(z):
        s = mp.mpf(z)/kappa
        cutoff = mp.exp(-kappa*s/2)
        derivative = -kappa*cutoff/2
        return float((d*cutoff-2*g*derivative)**2/(2*w*w*kappa))
    norm2 = quad(residual,0,float("inf"),epsabs=1e-12)[0]
    exact = 2*d*g/w**2
    assert abs(mp.mpf(norm2)/exact-1) < mp.mpf("1e-10")
    print("normalized boundary residual norm squared",mp.nstr(exact,14))
    assert abs(exact*w**2/(2*d)-g) < mp.mpf("1e-70")
    print("flux normalization",mp.nstr(g,14))

    # A finite replay of static profiles, with index floor(log R) in the same oscillator.
    # The scalar norm ratio tends to one while every fixed low projection vanishes eventually.
    previous = mp.mpf(0)
    for factor in (100, 10000, 1000000):
        radius = mp.ceil(kappa)*factor
        index = int(log(float(radius)))
        ratio,mass = profile_check(kappa,w,radius)
        assert ratio>previous
        previous = ratio
        assert index>9
        print("R",int(radius),"index",index,"radial norm ratio",mp.nstr(ratio,13),
              "mass",mp.nstr(mass,13))
    assert previous>mp.mpf("0.99999")
    print("Coefficient, fixed-channel and static radial-profile checks passed.")


if __name__ == "__main__":
    main()
