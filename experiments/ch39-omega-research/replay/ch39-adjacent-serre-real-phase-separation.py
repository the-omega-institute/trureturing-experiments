#!/usr/bin/env python3
"""相邻步 Serre 族：全实圈 Fourier 证书、任意有理盒与有限编号复算。"""
import argparse
from fractions import Fraction
from itertools import product
from math import gcd

from flint import acb, arb, ctx, fmpz_mat

CUTOFF = 8
Q = 2**64


def rational(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def dot(v, w):
    return sum(a * b for a, b in zip(v, w, strict=True))


def action(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def geometry():
    # Native symplectic marking: (e1,e2,e3,e3+e4).
    f = fmpz_mat([[0, 0, 1, -1], [0, 0, 0, 1],
                  [-1, 0, 0, 0], [1, -1, 0, 0]])
    basis = fmpz_mat([[1, 0, 0, 0], [0, 1, 0, 0],
                      [0, 0, 1, 1], [0, 0, 0, 1]])
    rotation = fmpz_mat([[0, 0, 0, -1], [1, 0, 0, -1],
                         [0, 1, 0, -1], [0, 0, 1, -1]])
    eye = fmpz_mat([[int(i == j) for j in range(4)] for i in range(4)])
    t = fmpz_mat([[4], [3], [2], [1]])
    assert (eye - rotation).det() == 5
    assert (eye - rotation) * t == fmpz_mat([[5], [0], [0], [0]])
    assert basis.inv(integer=True) * t == fmpz_mat([[4], [3], [1], [1]])
    assert basis.transpose() * f * basis == fmpz_mat(
        [[0, 0, 1, 0], [0, 0, 0, 1], [-1, 0, 0, 0], [0, -1, 0, 0]])
    m = basis.inv(integer=True) * rotation * basis
    columns = list(zip(*m.tolist(), strict=True))

    def refinement(v, c):
        return (v[0] * v[2] + v[1] * v[3] + dot(v, c)) % 2

    chars = [c for c in product(range(2), repeat=4)
             if all(refinement(v, c) == b for v, b in zip(columns, c, strict=True))]
    assert chars == [(1, 1, 1, 0)]
    # Odd characteristic both at origin and at w1/2.
    assert dot(chars[0][:2], chars[0][2:]) % 2 == 1
    assert dot(chars[0][:2], (0, 1)) % 2 == 1
    steps = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0),
             (0, 0, 0, 1), (-1, -1, -1, -1)]
    adjacent = [tuple(a + b for a, b in zip(v, w, strict=True))
                for v, w in zip(steps, steps[1:] + steps[:1], strict=True)]
    assert all(gcd(*(a - b for a, b in zip(v, w, strict=True))) == 1
               for i, v in enumerate(adjacent) for w in adjacent[i+1:])
    r = arb(5).sqrt()
    a, b = (1 + 2 / r) / 2, 1 / (2 * r)
    scale = ((5 + 2 * r) / 4).sqrt()
    x = (((1-r)/4, -arb(1)/2), (-arb(1)/2, (r-5)/4))
    # Confirm the integral matrix factors of the top-left and lower-left blocks.
    h = fmpz_mat([[0, 1, 0, 0], [-1, 0, 1, 0],
                  [0, -1, 0, 1], [0, 0, -1, 0]])
    g_inverse = fmpz_mat([[1 + int(i == j) for j in range(4)] for i in range(4)])
    f_blocks = -basis.inv(integer=True) * g_inverse * f * basis
    h_blocks = -basis.inv(integer=True) * g_inverse * h * basis
    assert [row[:2] for row in f_blocks.tolist()] == [[0, 1], [0, 1], [2, -1], [-1, 2]]
    assert [row[:2] for row in h_blocks.tolist()] == [[1, -1], [2, 0], [0, 1], [1, 0]]
    # W is the lower-left block of the native complex structure times scale.
    w_diag, w_off = 2*a, b-a
    det = w_diag*w_diag - w_off*w_off
    y_diag, y_off = scale*w_diag/det, -scale*w_off/det
    y = ((y_diag, y_off), (y_off, y_diag))
    assert y_diag - abs(y_off) > arb(1)/2
    return x, y


def tail_bound():
    # Each shell m contains 8m terms, |k| <= 2m+1 and Y > I/2.
    m = CUTOFF + 1
    ratio = rational(Fraction((m+1)*(2*m+3), m*(2*m+1))) * (
        -rational(Fraction(3*(2*m-1), 2))).exp()
    assert ratio < arb(1)/2
    tail = 16*m*(2*m+1) * (-rational(Fraction(3*(m-1)**2, 2))).exp()
    assert tail < arb("1e-38")
    return tail


def coefficients(x, y, j):
    p = (rational(Fraction(-4*j, 5)), rational(Fraction(-3*j, 5)))
    q = (rational(Fraction(-j, 5)),) * 2
    beta = (arb(1)/2, arb(0))
    real_z = tuple(a+b+c for a,b,c in zip(p, action(x, q), beta, strict=True))
    coeff = {k: arb(0) for k in range(-2*CUTOFF+1, 2*CUTOFF+2)}
    for n in product(range(-CUTOFF, CUTOFF+1), repeat=2):
        k = n[0]+n[1]+1
        w = tuple(arb(a)+arb(1)/2 for a in n)
        shifted = tuple(a+b for a,b in zip(w,q,strict=True))
        amplitude = (-arb.pi()*dot(shifted, action(y, shifted))).exp()
        angle = arb.pi()*(dot(w,action(x,w))+2*dot(w,real_z))
        # Swapping n1,n2 conjugates the phase and preserves amplitude exactly.
        coeff[k] += amplitude*angle.cos()
    return coeff


def certify():
    x,y = geometry()
    tail = tail_bound()
    rows = {j: coefficients(x,y,j) for j in range(-2,3)}
    print("加权 Fourier 尾界", tail)
    for j,c in rows.items():
        if abs(j) <= 1:
            margin = abs(c[1]-c[-1]) - sum(
                k*abs(c.get(k,0)-c.get(-k,0)) for k in range(2,2*CUTOFF+2)
            ) - tail
            assert margin > rational(Fraction(31,125) if j==0 else Fraction(47,100))
        else:
            dominant = max(c, key=lambda k: abs(c[k]).mid())
            margin = abs(c[dominant])-sum(abs(v) for k,v in c.items() if k!=dominant)-tail
            assert margin > rational(Fraction(719,1000))
        print("j",j,"严格 Fourier 余量",margin.str(18))
    derivative_bound = 2*arb.pi()*(sum(abs(k)*abs(v) for k,v in rows[0].items())+tail)
    assert derivative_bound < arb("1.571")
    print("Theta_0 导数的全圈上界", derivative_bound.str(18))
    # sin(2*pi*r) >= 4*r for 0 <= r <= 1/4.
    # For r<=1/100, sin(2*pi*r) >= 2*pi*r-(2*pi*r)^3/6.
    assert rational(Fraction(31,125))*(2*arb.pi()-(2*arb.pi())**3/60000) > rational(Fraction(31,20))
    return rows, tail


def distance_lower(a, b):
    """对任意有理闭盒 [a,b] 给出到半整格的下界。"""
    assert a <= b
    middle = (a+b) % 1
    return max(Fraction(0), (min(middle,1-middle)-(b-a))/2)


def modulus_lower(distance):
    return max(Fraction(124,125)*distance,
               Fraction(31,20)*min(distance,Fraction(1,100)))


def grid_box(value):
    lower = int((value.lower()*Q).floor().unique_fmpz())
    upper = int((value.upper()*Q).ceil().unique_fmpz())
    assert rational(Fraction(lower,Q)) <= value
    assert rational(Fraction(upper,Q)) >= value
    return lower,upper


def hardy(t):
    s=acb(arb(1)/2,t)
    phase=acb(arb(1)/4,t/2).lgamma().imag-t*arb.pi().log()/2
    z=(acb(0,phase).exp()*s.zeta()).real
    assert not z.contains(0)
    return z


def evaluate(c, tail, u):
    return acb(sum(v*acb(0,2*arb.pi()*k*u).exp() for k,v in c.items())) + acb(arb(0,tail.upper()),arb(0,tail.upper()))


def direct_theta(x, y, tail, u, j):
    """按原二维 theta 定义另算实、虚部分，不经 Fourier 聚合。"""
    p = (u-rational(Fraction(4*j,5)), u-rational(Fraction(3*j,5)))
    q = (rational(Fraction(-j,5)),)*2
    beta = (arb(1)/2,arb(0))
    z = tuple(a+b for a,b in zip(p,action(x,q),strict=True))
    value = acb(0)
    for n in product(range(-CUTOFF,CUTOFF+1),repeat=2):
        w = tuple(arb(a)+arb(1)/2 for a in n)
        shifted = tuple(a+b for a,b in zip(w,q,strict=True))
        real = -arb.pi()*dot(shifted,action(y,shifted))
        imag = arb.pi()*(dot(w,action(x,w))+2*dot(w,tuple(a+b for a,b in zip(z,beta,strict=True))))
        value += acb(real,imag).exp()
    return value + acb(arb(0,tail.upper()),arb(0,tail.upper()))


def finite_replay(rows, tail):
    from hashlib import sha256
    import json
    theta=lambda d: (1-arb(d)/1734).acos()
    rate=(theta(724)-theta(244))/(2*arb.pi())
    zeros=acb.zeta_zeros(1,754)
    boxes=[grid_box(z.imag) for z in zeros]
    assert len(boxes)==754
    assert all(a<b for a,b in boxes)
    assert all(b<c for (_,b),(c,_) in zip(boxes,boxes[1:]))
    assert rational(Fraction(boxes[0][0],Q)).zeta_nzeros()==0
    assert rational(Fraction(boxes[-1][1],Q)).zeta_nzeros()==754
    result=[]
    for index,(a,b) in enumerate(boxes,1):
        left,right=rational(Fraction(a,Q)),rational(Fraction(b,Q))
        assert hardy(left)*hardy(right)<0
        lo,hi=grid_box(left.union(right)*rate)
        distance=distance_lower(Fraction(lo,Q),Fraction(hi,Q))
        bound=modulus_lower(distance)
        assert bound>0
        result.append([index,a,b,lo,hi])
        if index==43:
            u=rational(Fraction(lo,Q)).union(rational(Fraction(hi,Q)))
            mods={j:abs(evaluate(c,tail,u)) for j,c in rows.items()}
            assert arb("0.0016532499417158")<mods[0]<arb("0.0016532499417160")
            assert all(v>mods[0] for j,v in mods.items() if j!=0)
            x,y = geometry()
            for j in rows:
                direct = abs(direct_theta(x,y,tail,u,j))
                assert direct.overlaps(mods[j])
                if j==0:
                    assert arb("0.0016532499417158")<direct<arb("0.0016532499417160")
            print("第43枚最小模（二种求和）",mods[0].str(18))
        else:
            assert bound>Fraction(1688,10**6), (index,bound)
    digest=sha256(json.dumps(result,separators=(",",":")).encode()).hexdigest()
    print("754个互斥高度盒、754次严格变号，全带端计数0和754")
    print("编号/高度/首钟盒 SHA-256",digest)


def main():
    if not __debug__:
        raise SystemExit("必须启用断言")
    ctx.threads,ctx.prec=1,192
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--box",nargs=2,type=Fraction,help="任意两个有理数端点")
    parser.add_argument("--prefix",action="store_true",help="复算前754枚实际零点")
    args=parser.parse_args()
    rows,tail=certify()
    if args.box:
        d=distance_lower(*args.box)
        print("半整格距离下界",d,"theta 模下界",modulus_lower(d))
    if args.prefix:
        finite_replay(rows,tail)


if __name__=="__main__":
    main()
