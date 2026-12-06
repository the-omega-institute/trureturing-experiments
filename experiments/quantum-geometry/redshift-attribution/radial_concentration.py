"""Eight orthogonal radial records observed through one finite Fourier window."""
from cmath import exp
from fractions import Fraction
from math import atan2, cos, factorial, pi, sin, sqrt


def gauss_legendre(order):
    """Nodes and weights on [-1,1] from the Legendre recurrence."""
    rule = []
    for k in range(1, order + 1):
        x = cos(pi * (k - 0.25) / (order + 0.5))
        for _ in range(12):
            previous, value = 1.0, x
            for degree in range(2, order + 1):
                previous, value = value, ((2*degree-1)*x*value - (degree-1)*previous)/degree
            derivative = order * (previous - x*value) / (1-x*x)
            change = value / derivative
            x -= change
            if abs(change) < 2e-16:
                break
        rule.append((x, 2 / ((1-x*x)*derivative**2)))
    return rule


def eigenpairs(matrix):
    """Cyclic Jacobi rotations for a real symmetric matrix."""
    a = [row.copy() for row in matrix]
    size = len(a)
    vec = [[float(i == j) for j in range(size)] for i in range(size)]
    for _ in range(45):
        largest = 0.0
        for i in range(size):
            for j in range(i+1, size):
                off = a[i][j]
                largest = max(largest, abs(off))
                if abs(off) < 2e-16:
                    continue
                # Use the small rotation, including for nearly equal diagonal entries.
                angle = 0.5 * atan2(2*off, a[j][j]-a[i][i])
                if angle > pi/4:
                    angle -= pi/2
                elif angle < -pi/4:
                    angle += pi/2
                c, s = cos(angle), sin(angle)
                ai, aj = a[i][i], a[j][j]
                a[i][i] = c*c*ai - 2*c*s*off + s*s*aj
                a[j][j] = s*s*ai + 2*c*s*off + c*c*aj
                a[i][j] = a[j][i] = 0.0
                for k in range(size):
                    if k != i and k != j:
                        u, v = a[k][i], a[k][j]
                        a[i][k] = a[k][i] = c*u - s*v
                        a[j][k] = a[k][j] = s*u + c*v
                    u, v = vec[k][i], vec[k][j]
                    vec[k][i], vec[k][j] = c*u - s*v, s*u + c*v
        if largest < 1e-14:
            break
    else:
        raise ArithmeticError("Jacobi rotations did not converge")
    return sorted(((a[i][i], [row[i] for row in vec]) for i in range(size)),
                  key=lambda pair: pair[0], reverse=True)


def readout(bandwidth, order):
    c = pi*bandwidth/2
    nodes = gauss_legendre(order)

    def kernel(x, y):
        return c/pi if x == y else sin(c*(x-y))/(pi*(x-y))

    matrix = [[sqrt(w*v)*kernel(x,y) for y,v in nodes] for x,w in nodes]
    states = eigenpairs(matrix)
    assert abs(sum(value for value, _ in states)-bandwidth) < 2e-13
    assert all(-1e-13 <= value <= 1+1e-13 for value, _ in states)
    common = sum(value for value, _ in states[:8])/8
    mixed = []
    for j in range(8):
        signs = [(-1)**bin(j & k).count("1") for k in range(8)]
        mixed.append([sum(sign*state[i] for sign, (_,state) in zip(signs, states))/sqrt(8)
                      for i in range(order)])
    # Directly Fourier-analyze each prepared state with a second quadrature.
    for j, psi in enumerate(mixed):
        for k, other in enumerate(mixed):
            assert abs(sum(a*b for a,b in zip(psi, other))-int(j == k)) < 2e-13
        probability = 0.0
        for u, weight in gauss_legendre(30):
            amplitude = sum(v*sqrt(w)*exp(-1j*c*x*u) for v,(x,w) in zip(psi,nodes))
            probability += weight * abs(amplitude)**2 * c/(2*pi)
        assert abs(probability-common) < 2e-12
    return common


def main():
    # π < 22/7 gives a rational certificate at B=2, independent of quadrature.
    residual = Fraction(22,7)**16 / (factorial(8)**2 * 17**2)
    lower = (1-residual)/4
    assert lower > Fraction(249951, 1_000_000)
    assert (Fraction(1,2) + Fraction(1,10))**2 == Fraction(9,25)
    for bandwidth in (0.5, 2, 6):
        first, refined = (readout(bandwidth, n) for n in (20, 36))
        assert abs(first-refined) < 2e-10
        if bandwidth == 2:
            assert float(lower) <= refined <= 0.25+1e-14
        print(f"B={bandwidth:g}  balanced probability {refined:.12f}")
    print(f"B=2 rigorous lower bound {float(lower):.12f}, upper bound 0.25")
    print("One-percent mean area leakage: worst-record probability <= 9/25")


if __name__ == "__main__":
    main()
