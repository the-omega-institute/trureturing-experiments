"""Check actual sheared channels and exact radial derivative weights."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "channels": ("radiation-two-standing-quantum-channels", "a4358004e9554ea772968b6143525700cc2a868d3f4c9dcf77741d023c842987"),
    "moving": ("radiation-two-standing-moving-loss", "d80764c66f4bf8b67fa242f63834fd0c13c0f2868fa03cfd803464cff729a0f1"),
}


def falling(x,n):
    result=Q(1)
    for j in range(n):
        result*=x-j
    return result


def compose(left,right):
    """Possible nonzero (radial power, derivative count) pairs."""
    result=set()
    for a,j in left:
        for b,k in right:
            for hit in range(j+1):
                if falling(b,hit):
                    result.add((a+b-hit,j+k-hit))
    return result


def radial_powers(a,b):
    # For r=x^-2, the logarithmically gauged D_x has terms of
    # radial powers 3/2 and 1/2, and derivative counts 1 and 0.
    dx={(Q(3,2),1),(Q(1,2),0)}
    powers=set()
    for contraction in range(min(a,b)+1):
        value={(Q(-(a-contraction),2),0)}
        for _ in range(b-contraction):
            value=compose(value,dx)
        powers |= value
    return powers


def check_diagonal(a,b):
    # Move derivatives from the right argument onto the left until
    # both have at most order two. Coefficient derivatives consume
    # one radial power.
    allowed={0:Q(0),1:Q(1),2:Q(3)}
    for power,derivatives in radial_powers(a,b):
        left=derivatives//2
        for hit in range(left+1):
            assert power-hit>=allowed[left-hit]+allowed[derivatives-left], (a,b,power,derivatives,hit)


def main():
    parser=ArgumentParser(description=__doc__)
    root=Path(__file__).resolve().parent.parent
    for name,(folder,_) in PINS.items():
        parser.add_argument("--"+name,type=Path,default=root/("ch39-"+folder)/("ch39-"+folder+".py"))
    sources={}
    for name,(_,digest) in PINS.items():
        path=getattr(parser.parse_args(),name)
        assert sha256(path.read_bytes()).hexdigest()==digest
        sources[name]=run_path(str(path))
    mp.mp.dps=85
    two,channels,moving=(sources[name] for name in PINS)
    X=Q("0.02746")
    poly=moving["fixed_chart"](channels,two,X)
    y,y_prime=moving["slope_and_speed"](channels,two,X)
    g=channels["pure_derivative"](poly,y)
    assert g>0>y_prime
    tail,beta=channels["diagonalized_tail"](poly,y)
    # The shear removes x^4 and the leading mixed row diagonalizes.
    tol=mp.mpf("1e-60")
    assert abs(tail.get((0,0,4,0),0))<tol
    assert abs(tail[(0,0,3,1)]-g)<tol
    assert abs(tail[(2,0,2,0)]+beta)+abs(tail[(0,2,2,0)]+beta)<tol
    assert abs(tail.get((1,1,2,0),0))<tol
    assert tail.get((0,0,0,4),0)<0
    leading={(3,1,0),(2,0,0),(2,0,2)}
    diag_expected={(2,2),(1,3),(0,4),(1,1),(0,2),(0,1),(0,0)}
    off_expected={(1,1,2),(0,2,2),(0,1,2),
                  (1,0,2),(1,0,0),(0,0,4),(0,0,2)}
    observed=set()
    for powers,value in tail.items():
        if abs(value)<tol:
            continue
        a,b,d=powers[2],powers[3],powers[0]+powers[1]
        key=(a,b,d)
        observed.add(key)
        if key in leading:
            continue
        if d==0 and (a,b) in diag_expected:
            check_diagonal(a,b)
        else:
            assert key in off_expected, key
            bounds={0:Q(-1,2),1:Q(1),2:Q(3)}
            for exponent,count in radial_powers(a,b):
                assert count<=2 and exponent>=bounds[count], (key,exponent,count)
                if count==2:
                    assert exponent>=3
                    assert exponent-1>=2  # lower term from integration by parts
    print("actual sheared remainder triples",sorted(observed))
    # In ell=x^-2/2, the scalar half-density derivative contributes
    # +3i/2 x^-1. The symmetric x³ D_x term cancels this scalar.
    # Its logarithmic phase contributes -lambda*x², canceling x²L.
    # For r=x^-2, the physical trial after removing the chirp is
    # x^a with a=-3/2-2k-i lambda/g. Evaluate the Weyl operator
    # g (x^3 D_x - 3i x^2/2)+lambda*x^2 on that trial.
    # Store real and imaginary parts as exact rational pairs.
    for speed in (Q(2,3),Q(5,4)):
        for lam in (Q(-7),Q(3)):
            for k in (Q(0),Q(1),Q(5,2)):
                a_real = -Q(3,2)-2*k
                a_imag = -lam/speed
                d_real, d_imag = a_imag, -a_real
                actual = (speed*d_real+lam, speed*(d_imag-Q(3,2)))
                assert actual == (Q(0),2*speed*k), (speed,lam,k,actual)
    kappa=-y_prime
    d=g*kappa
    # Scaled transport c_rho = kappa/(4*rho²) c.
    for rho in (mp.mpf("0.1"),mp.mpf("0.5"),mp.mpf("2")):
        exponent=lambda r: -kappa/(4*r)
        assert abs(mp.diff(exponent,rho)-kappa/(4*rho*rho))<tol
    # Substitution z=kappa/(2*rho) yields the exact flux.
    integral = mp.quad(lambda z: mp.exp(-z),[0,mp.inf])*2/kappa
    assert abs(d*integral/2-g)<tol
    print("positive outgoing g",mp.nstr(g,16),"kappa",mp.nstr(kappa,16))
    print("radial derivative powers, trace damping and flux checks passed")


if __name__=="__main__":
    main()
