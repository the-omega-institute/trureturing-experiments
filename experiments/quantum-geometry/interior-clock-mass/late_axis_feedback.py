"""Compare a delayed source measurement with the channel on the independent clock."""
from cmath import exp
from itertools import product
from math import atan, pi, sqrt
from fractions import Fraction

from late_clock_transfer import pulse


def axis_gate(state, n):
    x, y, z = n
    out = [0j]*8
    for low in (0, 1, 4, 5):
        high = low+2
        out[low] = z*state[low] + (x-1j*y)*state[high]
        out[high] = (x+1j*y)*state[low] - z*state[high]
    return out


def trace_source(left, right):
    def pos(index, a):
        return 4*(index//2) + 2*a + index%2
    return [[sum(left[pos(i,a)]*right[pos(j,a)].conjugate() for a in (0,1))
             for j in range(4)] for i in range(4)]


def record(state, sign, angle):
    # Project A in X. The two subnormalized receiver branches retain success weights.
    out = [(state[4*r+b]+sign*state[4*r+2+b])/sqrt(2)
           for r in range(2) for b in range(2)]
    if sign < 0:
        for i in (1,3):
            out[i] *= exp(1j*angle)
    return out


def reconstructed_bloch(psi, n, b, s, return_pulse, first_angle=pi):
    rho = [[0j]*2 for _ in range(2)]
    for bit, population in enumerate((1-b,b)):
        state = [0j]*8
        state[bit], state[2+bit] = psi
        state = pulse(state, 1, first_angle)
        for before, weight in ((state, (1+s)/2), (axis_gate(state,n), (1-s)/2)):
            after = pulse(before, 2, pi) if return_pulse else before
            reduced = trace_source(after, after)
            for i,j in product(range(2),repeat=2):
                rho[i][j] += population*weight*reduced[i][j]
    return (2*rho[0][1].real, -2*rho[0][1].imag, (rho[0][0]-rho[1][1]).real)


def main():
    error = 0
    basis = [[complex(i==j) for j in range(8)] for i in range(8)]
    for angle in (0, -0.7, pi/2, pi):
        for left, right in product(basis, repeat=2):
            unitary = trace_source(pulse(left, 2, angle), pulse(right, 2, angle))
            pairs = [(record(left, s, angle), record(right, s, angle)) for s in (1,-1)]
            for i,j in product(range(4),repeat=2):
                classical = sum(v[i]*w[j].conjugate() for v,w in pairs)
                error = max(error, abs(unitary[i][j]-classical))
    assert error < 1e-14
    print(f"256 matrix-unit comparisons on RAB: maximum return-channel error {error:.2g}")
    h=1/sqrt(2)
    states = [((1,0),(0,0,1)),((0,1),(0,0,-1)),
              ((h,h),(1,0,0)),((h,-h),(-1,0,0)),
              ((h,1j*h),(0,1,0)),((h,-1j*h),(0,-1,0))]
    axes = [(1,0,0),(0,1,0),(0,0,1),(1/sqrt(5),0,2/sqrt(5)),(1/3,-2/3,2/3)]
    count = 0
    for (psi,(rx,ry,rz)), n, b, s in product(states, axes, (0,1/3,0.5), (0,3/8,1)):
        x,y,_=n
        a,c,z = s+(1-s)*x*x, (1-s)*x*y, 1-2*b
        predicted = (a*rx+c*ry, z*(a*ry-c*rx), z*rz)
        after = reconstructed_bloch(psi,n,b,s,True)
        before = reconstructed_bloch(psi,n,b,s,False)
        assert max(abs(v-w) for v,w in zip(after,predicted)) < 1e-14
        assert max(abs(v-w) for v,w in zip(before,(0,0,z*rz))) < 1e-14
        count += 1
    for n, expected in (((0,0,1),0), ((h,0,h),5/64)):
        pairs = [reconstructed_bloch(psi,n,1/4,3/8,True,pi/2) for psi in ((1,0),(0,1))]
        assert abs((pairs[0][1]+pairs[1][1])/2-expected) < 1e-14
    s,b=Fraction(3,8),Fraction(1,3)
    threshold = (b/(1-b)-s)/(1-s)
    print(f"{count} setting/input/thermal cases; X-plus receiver probabilities {(1+s)/2} and 1")
    print(f"b={b}, s={s}: NPT for sin(theta)^2 > {threshold}, theta > {atan(0.5)*180/pi:.5f} degrees in [0,90]")


if __name__ == "__main__":
    main()
