"""Replay critical sign and exact Weyl dilation expectations."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from math import comb
from pathlib import Path
from runpy import run_path

CRITICAL_SHA = "9b01465e8178c362242cc8c0a07143402d19ffc42fc4709e4d2ff64a0cc7265b"
QUARTIC_SHA = "3ce4bd32e0cc19716d1738f71d27b52752e89f76d6932111ad2b39c524b08526"


def multiply(p, q):
    result = [Q(0)]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i+j] += a*b
    return result


def power(p, k):
    result = [Q(1)]
    for _ in range(k):
        result = multiply(result,p)
    return result


def differentiate(p, k):
    for _ in range(k):
        p = [i*p[i] for i in range(1,len(p))]
    return p or [Q(0)]


def integral(p):
    return sum(value*(Q(2)**(i+1)-1)/(i+1) for i,value in enumerate(p))


def weyl_moment(chi, j, k):
    # Op_W(q^j xi^k)=2^-k sum_l binom(k,l) D^l q^j D^(k-l).
    # Removing the common (-i)^k gives a real integral.
    monomial = [Q(0)]*j+[Q(1)]
    total = Q(0)
    for ell in range(k+1):
        term = differentiate(multiply(monomial,differentiate(chi,k-ell)),ell)
        total += comb(k,ell)*integral(multiply(chi,term))
    if k%2:
        assert total == 0
        return Q(0)
    return total*(-1)**(k//2)/2**k/integral(multiply(chi,chi))


def replay():
    # Polynomial bump vanishes through order four at both endpoints.
    chi = multiply(power([-1,1],5),power([2,-1],5))
    assert weyl_moment(chi,0,0) == 1
    q2 = weyl_moment(chi,2,0)
    assert 1 < q2 < 4
    # Example critical-symbol structure a=-1, b=1, c=-2,
    # free omega=1 -> d=1. Remaining quadratic and constant terms
    # are chosen as their actual Wick conversion with that free term.
    terms = {(2,2):-1,(1,3):1,(0,4):-2,
             (2,0):1,(1,1):-Q(3,2),(0,2):7,(0,0):-Q(7,4)}
    moments = {(j,k):weyl_moment(chi,j,k)*coefficient
               for (j,k),coefficient in terms.items()}
    const = sum(value for (j,k),value in moments.items() if j==k)
    inverse2 = sum(value for (j,k),value in moments.items() if j-k==-2)
    inverse4 = moments[0,4]
    for r in (8,16,32,64):
        expected = sum(value*Q(r)**(j-k) for (j,k),value in moments.items())
        assert expected == q2*r*r+const+inverse2/Q(r)**2+inverse4/Q(r)**4
        print(f"R={r}: normalized energy={float(expected):.9f}")
    assert q2 > 0


def main():
    parser = ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parent.parent
    parser.add_argument("critical",nargs="?",type=Path,
                        default=root/"radiation-standing-critical"/"ch39-radiation-standing-critical.py")
    parser.add_argument("quartic",nargs="?",type=Path,
                        default=root/"radiation-single-standing-quartic"/"ch39-radiation-single-standing-quartic.py")
    args = parser.parse_args()
    assert sha256(args.critical.read_bytes()).hexdigest() == CRITICAL_SHA
    assert sha256(args.quartic.read_bytes()).hexdigest() == QUARTIC_SHA
    critical = run_path(str(args.critical))
    quartic = run_path(str(args.quartic))
    quartic["check_sturm"]()
    x = critical["bisect"](quartic["discriminant"](),critical["BRACKETS"][0],quartic["evaluate"])
    coefficients = [critical["horner"](row,x) for row in quartic["ROWS"]]
    _, transverse, complement = critical["enclose_double_direction"](coefficients)
    assert transverse.lower > 0 and complement.upper < 0
    print("first critical transverse sign and complementary quadratic verified")
    replay()


if __name__ == "__main__":
    main()
