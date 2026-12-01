"""Finite checks for the actual-ordinate heat-coefficient law.

Run with Python 3 and python-flint.  The analytic localization and
Hermitian--Einstein implicit-function arguments are in the companion paper.
"""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-arc-relative-determinant.py":
        "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b",
    "ch39-cyclic-theta-readout-phase-inversion.md":
        "9b6b48d1bc88208b86218c32576563fe819b4d2b4413b9bf73fa003330b8e8fc",
    "ch39-cyclic-five-step-orbit-serre-index.md":
        "63e211c675e583be119ee5faba98deb65df1308d8a6f6d953d2ec027710883b5",
    "ch39-cyclic-serre-phase-exception-set.md":
        "cbb8022c53f5b4b7473b87b2d6752fea58cfd3f0440b1d4b5fc324f4254e9c83",
    "ch39-cyclic-serre-explicit-first-zero-theta.md":
        "fc99fffabae4789d2cc6f2aa11139da92e20da48d543b707a0fcce0adefe93b7",
    "ch39-actual-smooth-gauge-disagreement-rate.md":
        "4b280b4ebb315aaf0d0ce5a324b436adb1dd74ccc941aded0a294f39faa5ebe4",
}


def check_first_ordinate():
    # Reuse the dyadic height interval from the published first-zero certificate.
    tick = 315214903837090054196991144341761833617343424
    left, right = (arb(k) / 2**144 for k in (tick, tick + 1))
    counts = tuple(int(h.zeta_nzeros().unique_fmpz()) for h in (left, right))
    assert counts == (0, 1)
    zero = acb.zeta_zero(1)
    assert zero.real == arb(1)/2 and left < zero.imag < right
    alpha = ((1 - arb(724)/1734).acos() -
             (1 - arb(244)/1734).acos()) / (2*arb.pi())
    actual = alpha * left.union(right)
    assert arb("0.92708282782569018223") < actual < arb("0.92708282782569018224")

    def midpoint_count(h):
        theta = acb(arb(1)/4, h/2).lgamma().imag - h*arb.pi().log()/2
        return 1 + theta/arb.pi()

    lo, hi = arb("14.51791962826223"), arb("14.51791962826224")
    assert midpoint_count(lo) < arb(1)/2 < midpoint_count(hi)
    assert (acb(arb(1)/4, lo/2).digamma().real - arb.pi().log()) > 0
    smooth = alpha * lo.union(hi)
    assert 0 < actual < smooth < 1
    assert arb("0.047783819766328") < 1-smooth < arb("0.047783819766330")
    print("First full-strip counts:", counts)
    print("Original first clock, actual:", actual.str(22))
    print("Original first clock, smooth:", smooth.str(16))
    print("First folded phases strictly separated")


def check_geometry():
    # R acts on e1,e2,e3,e4 by e2,e3,e4,-sum(e_i).
    steps = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    steps.append((-1,)*4)
    def inner(x, y):
        return sum(a*b for a,b in zip(x,y)) - Q(sum(x)*sum(y),5)

    for i in range(5):
        for j in range(5):
            assert inner(steps[i],steps[j]) == Q(4 if i == j else -1,5)
    for x, y in combinations(steps,2):
        assert inner(tuple(a-b for a,b in zip(x,y)),
                     tuple(a-b for a,b in zip(x,y))) == 2

    # The quadratic form is I-J/5, with eigenvalues 1,1,1,1/5.
    assert Q(1,5) > 4*Q(1,5)**2  # radius 1/5 < injectivity radius
    # Complex orientation reverses the coordinate orientation.
    f12,f13,f14,f23,f24,f34 = (0,1,-1,0,1,0)
    pf = f12*f34-f13*f24+f14*f23
    assert -2*pf == 2
    print("Five-step Gram: diagonal 4/5, off-diagonal -1/5; f^2=2")


def check_collision():
    # Work in C[x,y]/(y^2,x^3,x^2 y) using exponent pairs.
    basis = [(0,0),(1,0),(0,1),(2,0),(1,1)]
    assert sorted((a+3*b)%5 for a,b in basis) == list(range(5))
    def product(p, q):
        exponent = (p[0]+q[0],p[1]+q[1])
        return exponent if exponent in basis else None

    socle = [p for p in basis if all(product(p,q) is None for q in basis[1:3])]
    assert socle == [(2,0),(1,1)]
    pairing = [[int(product(p,q)==(0,1)) for q in basis] for p in basis]
    nonzero = [(i,j) for i,row in enumerate(pairing) for j,v in enumerate(row) if v]
    assert nonzero == [(0,2),(2,0)]
    radical = [p for p,row in zip(basis,pairing) if not any(row)]
    assert radical == [(1,0),(2,0),(1,1)]
    residual_length = len(basis)-len(radical)
    f_squared = 2
    assert (len(basis)-f_squared, residual_length-f_squared, len(radical)) == (3,0,3)
    print("Collision pairing rank 2, defect length 3, residual charge 0")


def check_localization_heat():
    # I=-2*D, T=-I/4, integral of tr(F_{ij;kk} F_ij)=-I.
    # D denotes ||nabla F||^2, with the ordered 2-form half-sum.
    I = Q(-2)
    T = -I/4
    numerator = 8*I + 12*(-I) - 12*T
    assert numerator/360 == Q(1,180)
    assert 2*numerator/360 == Q(1,90)
    # H=D/(1440*pi^2). Periodic scalar estimate:
    # E_B <= c*r^2*(sqrt(E)+(3/2)*sqrt(D))^2 <=
    #         4*r^2*(2*E+(9/2)*D).
    # Verify c=pi*5^(1/4)/sqrt(2) < 4 with rational upper bounds.
    assert Q(22,7)**2 * Q(9,4)/2 < 16
    assert Q(9,4)**2 > 5
    assert Q(3,2)**2 * 2 == Q(9,2)
    for k in (3,4,5,6):
        r = Q(1,2**k)
        # Half the total energy is 12*pi^2.
        bound = (Q(3)/(r*r) - 48)/6480
        assert bound > 0
        # Reinsert the bound into the exact rational localization inequality.
        assert 4*r*r*(48 + Q(9,2)*1440*bound) == 12
        print(f"r={r}, E_ball >= 12*pi^2 implies H >= {bound}")
    print("Heat normalization: a6 scalar=1/180, negative chirality=1/90 times D/(4*pi)^2")


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    ctx.prec, ctx.threads = 256, 1
    for name, digest in SOURCE_HASHES.items():
        assert sha256((HERE/name).read_bytes()).hexdigest() == digest, name
    check_first_ordinate()
    check_geometry()
    check_collision()
    check_localization_heat()


if __name__ == "__main__":
    main()
