#!/usr/bin/env python3
"""All-positive-time Arb bounds for the original 0011, j=1 wall heat trace."""
from collections import Counter
from itertools import product

from flint import arb, ctx


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def cube_layers(k):
    return 64*k**3 + 16*k


def winding_bounds():
    # t=pi^2/sigma >= pi^2. The character is
    # cos(2*pi*(w.h + sum(w)/5 + delta*(w[2]-w[3]))).
    # Absolute cosine <=1 covers all delta, and its delta derivative <=2*pi*|w3-w4|.
    pi = arb.pi()
    t = pi**2
    pref = 4*t*t/(5*arb(1)).sqrt()/pi**2
    shells = Counter()
    harmonics = Counter()
    for w in product(range(-4, 5), repeat=4):
        length = 5*sum(i*i for i in w)-sum(w)**2
        if length:
            shells[length] += 1
            harmonics[length] += abs(w[2]-w[3])
    require(shells[4] == 10 and shells[6] == 20 and min(shells) == 4,
            "first winding shells")
    # t^2*y*(y-5)*exp(-y) decreases in t if y>=4*pi^2/5.
    y_min = 4*t/5
    require(y_min > 5 and 3/y_min + 1/(y_min-5) < 1,
            "short-time monotonicity")
    radial = arb(0)
    angular = arb(0)
    for length, count in shells.items():
        y = t*length/5
        decay = (-y).exp()
        radial += 4*pref*count*y*(y-5)*decay
        angular += pref*2*pi*harmonics[length]*decay
    # For |w|_infty=k>=5, q_*>=k^2/2 (include w_5=0).
    # Bound y(y-5) by y^2, decreasing past y=2 after multiplication by exp(-y).
    # Consecutive upper-bound terms have ratio <= (6/5)^7 exp(-11*pi^2/2) < 1/2.
    k = 5
    y = t*k*k/2
    require((arb(6)/5)**7*(-11*t/2).exp() < arb(1)/2, "winding tail ratio")
    radial += 2*4*pref*cube_layers(k)*y*y*(-y).exp()
    angular += 2*pref*2*pi*cube_layers(k)*2*k*(-y).exp()
    require(radial < arb('6.84'), "short-time radial cap")
    require(angular < 10000, "short-time angular cap")
    print('0 < sigma <= 1: B absolute cap', radial.str(15),
          'delta derivative cap', angular.str(15))
    return radial, angular


def direct_bounds():
    # Balanced shift for +nu is (.2,.2,-.3,-.3), equivalent to (.2,.2,.7,.7).
    # Q0 = (sum(b_i^2)+sum(b_i)^2)/100 with b=(10n_i+offset_i).
    # Q >= .3 at delta=0: outside this cube Q >= (9-.3)^2.
    shells = Counter()
    for n in product(range(-8, 9), repeat=4):
        b = tuple(10*i+a for i, a in zip(n, (2, 2, -3, -3)))
        length = sum(i*i for i in b)+sum(b)**2
        shells[length] += 1
    require(min(shells) == 30, "unshifted lowest momentum shell")
    # sqrt(Q) changes by at most sqrt(2)*|delta|. Verify the relative
    # enclosure for every Q0 >= 3/10 and |delta| <= 10^-6.
    change = (arb(2)/arb('0.3')).sqrt()/10**6
    eps = arb(1)/10**5
    require((1-change)**2 > 1-eps and (1+change)**2 < 1+eps,
            "shifted relative Q enclosure")
    require(arb('0.3')*(1-eps) > arb('0.29'), "shifted gap")
    # |4 f(x)| <= 200 exp(-x/2), f=(4x^2-4x-16) exp(-x).
    # |4 sigma Q' exp(-x)| <= 32 exp(-x/2) using Q' <= 2 sqrt(2Q).
    e = arb(1).exp()
    require(256/e**2+32/e+64 < 200, "radial exponential envelope")
    require(8*(arb(2)/arb('0.29')).sqrt()*2/e < 32,
            "angular exponential envelope")
    # Outside cube, |n|inf=k>=9, Q >= (k-.301)^2, sigma>=1.
    # Consecutive layer envelope ratio <= (10/9)^3 exp(-(19-.602)/2)<1/2.
    require((arb(10)/9)**3*(-arb('18.398')/2).exp() < arb(1)/2,
            "momentum tail ratio")
    common_tail = 2*cube_layers(9)*(-(9-arb('0.301'))**2/2).exp()
    radial_tail = 200*common_tail
    angular = 32*(common_tail+sum(count*(-arb(length)/200*(1-eps)).exp()
                                  for length, count in shells.items()))
    require(angular < 10000, "long-time angular cap")
    # For x>=4, f is positive and decreasing. For all cells with x_lo>=40,
    # use a positive tail bound instead of interval polynomial arithmetic.
    # All sigma in [1,32] are covered by exact dyadic cells.
    active = [(arb(length)/100, count) for length, count in sorted(shells.items())]
    peak = (3+arb(21).sqrt())/2

    def kernel(x):
        return 4*(4*x*x-4*x-16)*(-x).exp()

    def cell(lo, hi):
        total = radial_tail
        for energy, count in active:
            xlo = lo*energy*(1-eps)
            if xlo > 40:
                total += 200*count*(-xlo/2).exp()
            else:
                xhi = hi*energy*(1+eps)
                bound = max(kernel(xlo).upper(), kernel(xhi).upper())
                if not (xhi < peak or xlo > peak):
                    bound = max(bound, kernel(peak).upper())
                total += count*bound
        return total
    maximum = arb(0)
    for power in range(5):
        step = arb(2**power)/128
        for i in range(128):
            lo = arb(2**power)+i*step
            cap = cell(lo, lo+step).upper()
            require(cap < arb('7.45'), f"direct cell {power}, {i}: {cap}")
            if cap > maximum:
                maximum = cap
    # sigma >=32 implies x>4, so f decreases even after delta perturbation.
    require(32*arb('0.29') > 4, "late monotonicity domain")
    late = radial_tail
    for energy, count in active:
        x = 32*energy*(1-eps)
        late += 4*count*(4*x*x-4*x-16)*(-x).exp()
    require(late < arb('7.45'), "late-time cap")
    print('1 <= sigma <= 32: maximum of 640 cell upper bounds', maximum.str(15))
    print('sigma >= 32: B cap', late.str(15), 'all sigma >= 1 derivative cap', angular.str(15))
    return maximum, late, angular



def matter_margin():
    # Additional near-middle radial certificate at fixed s=m^2/M^2 in
    # [2.5e-15,1e-12]. Enumerate diameter <=12 as in 590c3795.
    diameter = 12
    shells = Counter()
    for first_zero in range(5):
        for before in product(range(1, diameter+1), repeat=first_zero):
            for after in product(range(diameter+1), repeat=4-first_zero):
                w = (*before, 0, *after)
                length = 5*sum(i*i for i in w)-sum(w)**2
                if length:
                    shells[length] += 1
    require(sum(shells.values()) == 122460, "complete diameter box")
    pi = arb.pi()
    moment = sum(count*(arb(5)/length)**3 for length, count in shells.items())
    tail = 8*(arb(10)/diameter**2 + arb(5)/(2*diameter**4))
    # In the retained box, cos(2*pi*q*d*l) >= 1-a^2/2.
    d = arb('6.9e-9')
    cosine = 1-(2*pi*6*d*diameter)**2/2
    # Phi_8(z)=6 f1(z)+2z f2(z) >= 12-6z, with f1(z)>=2-z.
    zmax = arb('1e-12')*pi**2*max(shells)/5
    lower = cosine*(1-zmax/2)*moment-tail
    require(lower > arb('42.75'), "weighted radial lower moment")
    # Absolute curvature of the normalized relative potential, by symmetry
    # 10 sum(l^2) = length * count and the full winding tail.
    curvature = 3*2214*(moment+tail)/(4*arb(5).sqrt()*pi**6)
    require(curvature < arb('33.888472'), "matter angular curvature cap")
    radial = 12*153*arb('2.5e-15')*lower/(16*arb(5).sqrt()*pi**6)*2
    angular = 7/pi*(pi*d).tan()*curvature*d
    require(radial-angular > arb('1e-16'), "near-middle matter joint margin")
    print('matter s in [2.5e-15,1e-12]: radial magnitude lower', radial.str(12),
          'angle correction upper', angular.str(12), 'joint < -1e-16 times Einstein M^12 factor')


def main():
    ctx.prec = 96
    winding_bounds()
    direct_bounds()
    matter_margin()
    # H_- is even in delta, and d/d|d| introduces signed charge q.
    d = arb('6.9e-9')
    require(6*d < arb('1e-6'), "original five charge band")
    correction = 7/arb.pi()*(arb.pi()*d).tan()*6*10000
    require(correction < arb('0.003'), "joint angular margin")
    require(3*(arb('7.45')+correction)-48 < arb('-25.64'), "(u,v)=(1,2)")
    require(arb('7.45')+correction < 8, "all r>1/5")
    print('all sigma>0, |delta|<=1e-6: B<7.45, |partial_delta H_-|<10000')
    print('all original charges, |d|<=6.9e-9: angular correction <0.003 per unit H_-')
    print('joint normalized (1,2) bound <-25.64; for r>1/5, normalized per u+v < -0.547')


if __name__ == '__main__':
    main()
