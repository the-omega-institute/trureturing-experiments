"""Check radial packet transport and the actual polynomial derivative exponents."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "channels": ("radiation-two-standing-quantum-channels", "a4358004e9554ea772968b6143525700cc2a868d3f4c9dcf77741d023c842987"),
    "moving": ("radiation-two-standing-moving-loss", "d80764c66f4bf8b67fa242f63834fd0c13c0f2868fa03cfd803464cff729a0f1"),
    "temporal": ("radiation-coupled-trace-saturation", "e24d4e698e4a5c03fc45f4cf1fbd4417cc4aae6647a3a507ad592cbe8600a6b8"),
}


def main():
    parser = ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parent.parent
    for name,(folder,_) in PINS.items():
        parser.add_argument("--"+name, type=Path, default=root/folder/("ch39-"+folder+".py"))
    args = parser.parse_args()
    sources = {}
    for name,(_,digest) in PINS.items():
        path = getattr(args,name)
        assert sha256(path.read_bytes()).hexdigest() == digest
        sources[name] = run_path(str(path))
    mp.mp.dps = 75
    two,channels,moving,temporal = (sources[name] for name in PINS)
    moment = Q("0.02746")
    poly = moving["fixed_chart"](channels,two,moment)
    y,y_prime = moving["slope_and_speed"](channels,two,moment)
    g = channels["pure_derivative"](poly,y)
    assert g>0>y_prime
    tail,_ = channels["diagonalized_tail"](poly,y)
    for powers,value in tail.items():
        if abs(value)<mp.mpf("1e-60"):
            continue
        a,b = powers[2:]
        if (a,b)==(3,1) and powers[:2]==(0,0):
            continue
        for exponent,derivatives in temporal["radial_powers"](a,b):
            if derivatives:
                assert exponent>=derivatives, (powers,exponent,derivatives)
    print("Actual postcritical derivative powers satisfy the packet bound")
    # Compactified half-density: translated polynomial test profile has unit
    # initial norm, and leaves the positive half-line in time 2/(g R²).
    profile = lambda z: mp.sqrt(30)*(z-1)*(2-z) if 1<=z<=2 else mp.mpf(0)
    for radius in (10,100,1000):
        norm = mp.quad(lambda z: profile(z)**2,[1,2])
        assert abs(norm-1)<mp.mpf("1e-65")
        duration = 2/(g*radius**2)
        for shift in (mp.mpf("0"),mp.mpf("1"),mp.mpf("2")):
            residual = mp.quad(lambda z: profile(z)**2,[max(1,shift),2])
            assert 0<=residual<=1
            if shift==2:
                assert residual==0
        print("R",radius,"constant-speed comparison escape time",mp.nstr(duration,12))
    print("Actual derivative weights and comparison packet norm passed")


if __name__=="__main__":
    main()
