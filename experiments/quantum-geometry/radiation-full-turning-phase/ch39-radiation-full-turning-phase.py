"""Exact companion and Green calculations for the fourth-order turning proof."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path

CRITICAL_SHA = "9b01465e8178c362242cc8c0a07143402d19ffc42fc4709e4d2ff64a0cc7265b"
QUARTIC_SHA = "3ce4bd32e0cc19716d1738f71d27b52752e89f76d6932111ad2b39c524b08526"


def matrix_product(a,b):
    return tuple(tuple(sum(x*y for x,y in zip(row,col)) for col in zip(*b))
                 for row in a)


def companion(epsilon,a,b,c):
    return ((0,1,0,0),(0,0,1,0),(0,0,0,1),
            (epsilon/c,0,-a/c,-b/c))


def leading_green(a,b,c):
    return ((0,a,b,c),(a,b,c,0),(b,c,0,0),(c,0,0,0))


def companion_green_checks():
    # H principal polynomial is c*z^4+b*z^3+a*z^2-epsilon.
    # M=iC; conserved leading J satisfies C^T J=JC.
    for a,b,c in [(Q(-1),Q(1),Q(-2)),(Q(-3,2),Q(-1,5),Q(-2,3)),
                  (Q(-4),Q(0),Q(-3))]:
        assert a<0 and c<0 and b*b-4*a*c<0
        for epsilon in (Q(0),Q(1,100),Q(1,10000)):
            cp = companion(epsilon,a,b,c)
            j = leading_green(a,b,c)
            assert matrix_product(tuple(zip(*cp)),j)==matrix_product(j,cp)
            assert j[0][0]*j[1][1]-j[0][1]**2 == -a*a < 0
            if epsilon==0:
                assert tuple(row[0] for row in cp)==(0,0,0,0)
                assert tuple(row[1] for row in cp)==(1,0,0,0)
        print(f"a={a}, b={b}, c={c}: critical slow Green determinant={-a*a}")


def scalar_reduction_checks():
    # A real traceless system x'=A*x+B*z,z'=C*x-A*z.
    # After eliminating z and substituting x=sqrt(|B|)*w, the
    # scalar potential is -A'-A^2-B*C+A*B'/B+B''/(2B)-3(B'/B)^2/4.
    A, B, C = Q(2,3), Q(4,5), Q(-3,7)
    Ap, Bp, Bpp = Q(-1,8), Q(3,11), Q(2,13)
    x, xp = Q(5,4), Q(-2,9)
    z = (xp-A*x)/B
    zp = C*x-A*z
    xpp = Ap*x+A*xp+Bp*z+B*zp
    assert xpp == Bp/B*xp+(Ap+A*A+B*C-A*Bp/B)*x
    v = -Ap-A*A-B*C+A*Bp/B+Bpp/(2*B)-3*(Bp/B)**2/4
    # Logarithmic derivative of sqrt(B) is B'/2B.
    logder = Bp/(2*B)
    second_over_factor = Bpp/(2*B)-(Bp/B)**2/4
    assert v == -Ap-A*A-B*C+A*Bp/B+second_over_factor-(Bp/B)*logder
    # With s=q²/2, w=q^(1/2)y; w_ss=q^(-3/2)(y_qq-3y/(4q²)).
    assert Q(1,2)*(Q(1,2)-2)==-Q(3,4)
    print("scalar elimination and dilation identities passed")


def main():
    parser=ArgumentParser(description=__doc__)
    root=Path(__file__).resolve().parent.parent
    parser.add_argument('critical',nargs='?',type=Path,
                        default=root/'radiation-standing-critical'/'ch39-radiation-standing-critical.py')
    parser.add_argument('quartic',nargs='?',type=Path,
                        default=root/'radiation-single-standing-quartic'/'ch39-radiation-single-standing-quartic.py')
    args=parser.parse_args()
    assert sha256(args.critical.read_bytes()).hexdigest()==CRITICAL_SHA
    assert sha256(args.quartic.read_bytes()).hexdigest()==QUARTIC_SHA
    critical=run_path(str(args.critical))
    quartic=run_path(str(args.quartic))
    quartic['check_sturm']()
    threshold=critical['bisect'](quartic['discriminant'](),critical['BRACKETS'][0],quartic['evaluate'])
    coefficients=[critical['horner'](row,threshold) for row in quartic['ROWS']]
    _,transverse,complement=critical['enclose_double_direction'](coefficients)
    assert transverse.lower>0 and complement.upper<0
    companion_green_checks()
    scalar_reduction_checks()


if __name__=='__main__':
    main()
