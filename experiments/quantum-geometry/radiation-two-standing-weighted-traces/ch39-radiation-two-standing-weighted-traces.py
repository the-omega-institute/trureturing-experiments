"""Exact coefficient and power checks for the radius-adapted graph lifts."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path

SINGLE_SHA = "3ce4bd32e0cc19716d1738f71d27b52752e89f76d6932111ad2b39c524b08526"
CRITICAL_SHA = "9b01465e8178c362242cc8c0a07143402d19ffc42fc4709e4d2ff64a0cc7265b"


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument("--single", type=Path, default=sibling/
        "radiation-single-standing-quartic/ch39-radiation-single-standing-quartic.py")
    parser.add_argument("--critical", type=Path, default=sibling/
        "radiation-standing-critical/ch39-radiation-standing-critical.py")
    args = parser.parse_args()
    assert sha256(args.single.read_bytes()).hexdigest() == SINGLE_SHA
    assert sha256(args.critical.read_bytes()).hexdigest() == CRITICAL_SHA
    single, critical = run_path(str(args.single)), run_path(str(args.critical))

    raw = single["ROWS"]
    coefficients = tuple(-sum(Q(row[k])*(-3)**j for j,row in enumerate(raw)
                              if k<len(row))/746496
                         for k in range(max(map(len,raw))))
    assert coefficients == (Q(-9,32),Q(5,8),Q(83,512),Q(9,64))
    value = critical["horner"](coefficients,
                                critical["Interval"](Q("0.1098"),Q("0.10984")))
    assert Q("-0.211")<value.lower<=value.upper<Q("-0.210")
    print("physical pure eta^4 coefficient has strict negative sign")

    # Each triple denotes (longitudinal position power, derivative power,
    # transverse polynomial degree). The leading transport and cubic
    # raising terms cancel on the reference. Include every remainder.
    leading = ((3,1,0),(2,0,2),(2,0,0),(1,0,2),(1,0,0))
    remainder = ((2,2,0),(1,3,0),(0,4,0),(1,1,2),(0,2,2),
                 (0,0,4),(0,1,2),(1,1,0),(0,2,0),(0,0,2),
                 (0,1,0),(0,0,0))
    for a,b,d in remainder:
        for reorder in range(min(a,b)+1):
            aa,bb=a-reorder,b-reorder
            assert aa-bb<=0
            # For r>=N, the factor N^(b+d/2) r^(a-b)
            # is bounded by N^(a+d/2).
            assert Q(aa)+Q(d,2)<=2
    for a,b,d in leading+remainder:
        for reorder in range(min(a,b)+1):
            aa,bb=a-reorder,b-reorder
            for cutoff_deriv in range(1,bb+1):
                assert Q(aa)+Q(d,2)-cutoff_deriv-1<=1
    print("all tail residual and cutoff graph exponents bounded by N")

    # For the first transported correction, the coefficient
    # (i/g)/(1+i*(lambda_n-lambda_m)/g) equals
    # -1/(lambda_m-lambda_n+i*g), after the radial square-root.
    def complex_ratio(numerator, denominator):
        a,b = numerator
        c,d = denominator
        norm_sq = c*c+d*d
        return ((a*c+b*d)/norm_sq, (b*c-a*d)/norm_sq)

    for g,delta_lambda in ((Q(2,3),Q(7,5)),(Q(-3,4),Q(-11,9))):
        left = complex_ratio((Q(0),1/g), (Q(1),-delta_lambda/g))
        right = complex_ratio((Q(-1),Q(0)), (delta_lambda,g))
        assert left == right
    print("cubic radial correction normalization passed")


if __name__=="__main__":
    main()
