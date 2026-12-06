"""Two projective number measurements on an initially Gibbs oscillator."""
import cmath
from fractions import Fraction as F
import math
import random


def box_margin(counts, error, qlo, qhi):
    """Lower bound on LHS minus RHS for the necessary single-unitary inequality."""
    x, y, z = counts
    forward = max(0, 1-x-y-z+3*error)
    reverse = max(0, 1-(x-error)-qlo*(y-error)-(z-error)/qhi**2)
    low = max(0, x-error-qhi**3-qhi*forward-qhi**2*reverse)
    other = max(0, 1-qhi-reverse-x-error)
    return qlo**2*low*other - (1-qlo**3)*(1+qhi**2)*forward


def counts_of(matrix, q):
    # Rows are input states. Extend the displayed block by the identity.
    n = len(matrix)
    values = {0: q**n, 1: 0.0, -2: 0.0}
    for j, row in enumerate(matrix):
        for i, amp in enumerate(row):
            if i-j in values:
                values[i-j] += (1-q)*q**j*abs(amp)**2
    return tuple(values[k] for k in (0,1,-2))


def check(rows, q):
    x, y, z = counts_of(rows, q)
    l, r = 1-x-y-z, 1-x-q*y-z/q**2
    assert min(l, r) >= -1e-11
    violation = q**2*max(0,x-q**3-q*l-q**2*r)*max(0,1-q-r-x)
    assert violation <= (1-q**3)*(1+q*q)*l+1e-12


def complex_unitary(n, rng):
    rows = [[complex(i == j) for j in range(n)] for i in range(n)]
    for _ in range(5*n):
        i,j = rng.sample(range(n), 2)
        theta, phase = rng.random()*math.tau, cmath.exp(1j*rng.random()*math.tau)
        c, s = math.cos(theta), math.sin(theta)
        a, b = rows[i], rows[j]
        rows[i] = [c*u + s*phase*v for u,v in zip(a,b)]
        rows[j] = [-s*phase.conjugate()*u + c*v for u,v in zip(a,b)]
    return rows


def near_shift(n):
    # The row at n closes the map on levels 0 through n.
    rows = [[0.]*(n+1) for _ in range(n+1)]
    rows[0][0] = rows[0][1] = rows[n][0] = 1/math.sqrt(2)
    rows[n][1] = -1/math.sqrt(2)
    for i in range(1,n):
        rows[i][i+1] = 1
    return rows


def main():
    q = F(1,2)
    # Sum the three possible initial residues modulo three on the infinite ladder.
    residues = [(1-q)*q**j/(1-q**3) for j in range(3)]
    mix = F(3,4)
    target = (1-mix, mix*sum(residues[:2]), mix*residues[2])
    assert target == (F(1,4),F(9,14),F(3,28))
    print("Mixed-pulse probabilities for 0, +1, -2:", *(str(v) for v in target))
    for radius in (F(0), F(1,1000), F(1,100)):
        margin = box_margin(target, F(1,1000), q-radius, q+radius)
        assert margin > 0
        print(f"probability tolerance .001, q tolerance {float(radius):.3f}, "
              f"violation at least {float(margin):.9f}")
    trials = math.ceil(math.log(6/0.05)/(2*0.001**2))
    print(f"At 95% simultaneous coverage, Hoeffding halfwidth .001 uses {trials} trials")
    rng = random.Random(40766)
    for n in (3,5,12):
        for _ in range(80):
            rows = complex_unitary(n, rng)
            for temperature in (0.2,0.5,0.8):
                check(rows, temperature)
    for n in (5,10,20):
        rows = near_shift(n)
        check(rows, 0.5)
        x,y,z = counts_of(rows, 0.5)
        l,r = 1-x-y-z, 1-x-y/2-4*z
        assert abs(l-0.5**(n+1)) < 1e-13 and abs(y-0.75) < 2.1*0.5**n
        print(f"N={n}, activity {y+z:.9f}, forward leakage {l:.9f}, reverse leakage {r:.9f}")


if __name__ == "__main__":
    main()
