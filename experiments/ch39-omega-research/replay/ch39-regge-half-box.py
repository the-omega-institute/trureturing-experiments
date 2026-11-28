"""Enclose the negative tail on one half of a 3840-dimensional edge box."""

from itertools import product
from math import comb, factorial
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq, fmpq_mat

geometry = run_path(str(Path(__file__).with_name("ch39-regge-tail-box.py")))
edges = geometry["EDGES"]
center = [fmpq(3465, 10000) if j-i == 3 else fmpq(1) for i, j in edges]
width = fmpq(1047, 100000)
beta = fmpq(13759358, 100000)


def check_corners():
    for signs in product((-1, 1), repeat=10):
        q = [c + sign*width for c, sign in zip(center, signs)]
        gram = geometry["gram"](q)
        for k in range(1, 5):
            minor = fmpq_mat([row[:k] for row in gram[:k]]).det()
            assert minor > 0
        assert 16*minor > max(q)**4


def curvature_bounds():
    determinant = geometry["determinant_polynomial"]()
    d = determinant(*center)
    derivatives = [determinant.derivative(i)(*center) for i in range(10)]
    tmax = width*sum(map(abs, derivatives))/d
    rho = 4*width/min(center)
    angle_speed = rho/(1-rho)
    action = second = arb(0)
    for i, j, a, b, c, valence in geometry["FACES"]:
        q = [center[edges.index(edge)] for edge in ((a, b), (a, c), (b, c))]
        u, v, z = q
        h = 2*(u*v+u*z+v*z)-u*u-v*v-z*z
        slope = width*sum(abs(2*(sum(q)-2*y)) for y in q)
        acceleration = 18*width**2
        floor = arb(h-slope-acceleration/2).sqrt()
        max_slope = slope+acceleration
        area = arb(h).sqrt()/4
        area_speed = max_slope/(8*floor)
        area_accel = acceleration/(8*floor) + max_slope**2/(16*floor**3)
        cot = arb(derivatives[edges.index((i, j))])/(2*area*arb(d).sqrt())
        deficit = cot.atan() + arb.pi()*(fmpq(2, valence)-fmpq(1, 2))
        action += deficit*area
        second += (abs(deficit)+angle_speed)*area_accel + angle_speed*area_speed
    volume = 256*arb(d).sqrt()
    upper_volume = volume*(1+arb(tmax)/4)**2
    margin = 6144*(action+second/2) + beta*volume.sqrt()*(1+arb(tmax)**2/32)
    assert margin < 0
    return upper_volume


def moments_of_sum(left, right):
    return [sum(comb(k, j)*left[j]*right[k-j] for j in range(k+1))
            for k in range(len(left))]


def normalization_bound():
    order = 100
    # Independent U uniform on [1/8,1].  The longest edge's ratio is one.
    uniform = [arb(1-fmpq(1, 8)**(2*k+1))/(fmpq(7, 8)*(2*k+1)) for k in range(order+1)]
    two = moments_of_sum(uniform, uniform)
    four = moments_of_sum(two, two)
    five = moments_of_sum(four, uniform)
    one_fixed = moments_of_sum(four, [arb(1)]*(order+1))
    series = sum(comb(k+4, 4)*(arb(4)/33)**k*(five[k]+one_fixed[k]) for k in range(order+1))
    ratio_bound = (order+6)*arb(20)/(33*(order+2))
    tail = 2*comb(order+5, 4)*(arb(20)/33)**(order+1)/(1-ratio_bound)
    integral = 60*(arb(7)/8)**9 * 4**5 * (series+tail)
    return (33*arb.pi()/4)**640 * integral**256 / factorial(1920)


def main():
    ctx.prec = 192
    check_corners()
    volume = curvature_bounds()
    p = (2*arb(width))**3840/(2*volume**1920*normalization_bound())
    a = 5*arb(6144).sqrt()/4
    d = (1/p-1).acosh()/(beta/a).acosh()
    k = (1/p).log()/(beta/a).log()
    tail_mass = arb("5.67e-6795")
    assert p > tail_mass
    response = (2*beta/(a*tail_mass)).log()/(beta-a)
    assert 17953 < d < 17954 and 46074 < k < 46075
    assert response < fmpq(394946, 1000)
    print("minus log10 probability bound", -p.log()/arb(10).log())
    print("Chebyshev and monomial thresholds", d, k)
    print("response ratio exceeds two above", response)


if __name__ == "__main__":
    main()
