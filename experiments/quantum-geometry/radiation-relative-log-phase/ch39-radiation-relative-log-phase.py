"""Rational interval certificate for the relative dynamical logarithmic phase."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from math import prod
from pathlib import Path
from runpy import run_path

CRITICAL_SHA = "9b01465e8178c362242cc8c0a07143402d19ffc42fc4709e4d2ff64a0cc7265b"
QUARTIC_SHA = "3ce4bd32e0cc19716d1738f71d27b52752e89f76d6932111ad2b39c524b08526"


def main():
    parser = ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parent.parent
    parser.add_argument("critical", nargs="?", type=Path,
                        default=root/"radiation-standing-critical"/"ch39-radiation-standing-critical.py")
    parser.add_argument("quartic", nargs="?", type=Path,
                        default=root/"radiation-single-standing-quartic"/"ch39-radiation-single-standing-quartic.py")
    args = parser.parse_args()
    assert sha256(args.critical.read_bytes()).hexdigest() == CRITICAL_SHA
    assert sha256(args.quartic.read_bytes()).hexdigest() == QUARTIC_SHA
    critical = run_path(str(args.critical))
    quartic = run_path(str(args.quartic))
    point = critical["Interval"].point
    quartic["check_sturm"]()
    x = critical["bisect"](quartic["discriminant"](), critical["BRACKETS"][0], quartic["evaluate"])
    coefficients = [critical["horner"](row,x) for row in quartic["ROWS"]]
    r, transverse, complement = critical["enclose_double_direction"](coefficients)
    assert transverse.lower > 0 and complement.upper < 0

    def power(interval,n):
        result=point(1)
        for _ in range(n):
            result=result*interval
        return result

    def partial(i,j):
        result=point(0)
        for m,row in enumerate(quartic["ROWS"]):
            for k,coefficient in enumerate(row):
                if m>=j and k>=i:
                    falling_k=prod(range(k-i+1,k+1))
                    falling_m=prod(range(m-j+1,m+1))
                    result=result+point(coefficient*falling_k*falling_m)*power(x,k-i)*power(r,m-j)
        return result

    def bound(name,interval,lo,hi):
        assert Q(lo)<interval.lower<=interval.upper<Q(hi)
        print(f"{name}: {interval.display()} in ({lo}, {hi})")

    D=partial(0,2)
    Fx=partial(1,0)
    Fxr=partial(1,1)
    T=partial(0,3)
    bound("P_rr",D,33652,33653)
    bound("P_X",Fx,-50200,-50199)
    bound("P_Xr",Fxr,-226401,-226400)
    bound("P_rrr",T,78748,78749)
    A=point(-2)*Fx/D
    B=point(6)*x*(Fxr/D+T*A/(point(3)*D))+(point(2)*r+point(3))*(r+point(3))
    bound("A",A,"2.983","2.984")
    bound("B",B,"21.99","22")
    print("The relative formal coefficient is strictly nonzero.")


if __name__=="__main__":
    main()
