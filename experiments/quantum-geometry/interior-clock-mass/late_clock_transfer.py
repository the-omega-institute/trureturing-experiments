"""Reference/source Bell input, warm receiver, two conditional phases. Standard library."""
import cmath
import itertools
import math
from fractions import Fraction


def local_hadamard(state, bit):
    result = state.copy()
    for low in range(8):
        if low & bit:
            continue
        high = low | bit
        result[low] = (state[low] + state[high]) / math.sqrt(2)
        result[high] = (state[low] - state[high]) / math.sqrt(2)
    return result


def pulse(state, target, angle):
    state = local_hadamard(state, target)
    for index in (3, 7):  # R,A,B register: A=B=1
        state[index] *= cmath.exp(1j * angle)
    return local_hadamard(state, target)


def circuit_choi(theta, phi, s, b):
    output = [[0j] * 4 for _ in range(4)]
    for bit, population in enumerate((1-b, b)):
        for sign, prob in ((1, (1+s)/2), (-1, (1-s)/2)):
            state = [0j] * 8
            state[bit] = state[6+bit] = 1 / math.sqrt(2)
            state = pulse(state, 1, theta)
            for index in (2, 3, 6, 7):
                state[index] *= sign
            state = pulse(state, 2, phi)
            for source in range(2):
                amplitudes = [state[4*r + 2*source + clock]
                              for r in range(2) for clock in range(2)]
                for i, vi in enumerate(amplitudes):
                    for j, vj in enumerate(amplitudes):
                        output[i][j] += population * prob * vi * vj.conjugate()
    return output


def analytic_choi(theta, phi, s, b):
    cold = 1 - b
    a, v = (1+cmath.exp(1j*theta))/2, (1-cmath.exp(1j*theta))/2
    c, w = (1+cmath.exp(1j*phi))/2, (1-cmath.exp(1j*phi))/2
    e = cold * abs(a)**2 + b * abs(v)**2
    d = (cold*a*v.conjugate() + b*v*a.conjugate()) * c.conjugate()
    h = s * cold * (v*w).conjugate()
    k = s * b * v.conjugate() * w
    return [[z/2 for z in row] for row in (
        (cold, 0, 0, h), (0, b, k, 0),
        (0, k.conjugate(), e, d), (h.conjugate(), 0, d.conjugate(), 1-e))]


def schur(x, y, s, b):
    cold = 1-b
    e = cold*(1-x) + b*x
    weight = s*s*x*y
    first = e - weight*cold*cold/b
    second = 1-e - weight*b*b/cold
    det = first*second - (1-2*b)**2*x*(1-x)*(1-y)
    return first, second, det


def partial_transpose(matrix):
    return [[matrix[2*(j//2) + i%2][2*(i//2) + j%2]
             for j in range(4)] for i in range(4)]


def minor(matrix, indices):
    total = 0j
    for order in itertools.permutations(indices):
        inversions = sum(i > j for i, j in itertools.combinations(order, 2))
        term = math.prod(matrix[i][j] for i, j in zip(indices, order))
        total += (-1)**inversions * term
    assert abs(total.imag) < 1e-13
    return total.real


def main():
    cases = 0
    largest = 0
    for theta, phi, b, s in itertools.product(
            (0, 0.7, -1.8, math.pi/2, math.pi),
            (0, -0.91, math.pi/2, math.pi),
            (0, 1/12, 1/4, 3/11, 0.41, 0.5), (0, 0.375, 0.8, 1)):
        direct = circuit_choi(theta, phi, s, b)
        analytic = analytic_choi(theta, phi, s, b)
        error = max(abs(direct[i][j] - analytic[i][j])
                    for i in range(4) for j in range(4))
        largest = max(largest, error)
        assert error < 1e-14
        pt = partial_transpose(direct)
        determinants = [minor(pt, idx) for n in range(1, 5)
                        for idx in itertools.combinations(range(4), n)]
        x, y = math.sin(theta/2)**2, math.sin(phi/2)**2
        expected_ppt = (s*x*y == 0 if b == 0 else min(schur(x, y, s, b)) >= -1e-12)
        assert (min(determinants) >= -1e-14) == expected_ppt, (theta, phi, b, s)
        cold = 1-b
        u = x*y
        pop_product = b*cold
        optimal = (b*b-cold*cold*s*s*u)*(cold*cold-b*b*s*s*u)
        penalty = u*(1-2*b)**2*(1-x)*(pop_product+(1-pop_product)*s*s)
        assert abs(16*determinants[-1] - optimal - penalty) < 1e-13
        cases += 1
    print(f"{cases} full circuits; max Choi entry error {largest:.2g}")
    s = Fraction(3, 8)
    b = Fraction(1, 4)
    boundary = s/(1+s)
    minimum = (b-s*(1-b))/2
    fidelity = (1+s)*(1-b)/2
    print(f"pi pulses, s={s}: boundary b={boundary}; b={b}: PT minimum {minimum}, Bell fidelity {fidelity}")
    half = Fraction(1, 2)
    first, second, det = schur(half, half, s, Fraction(1, 12))
    assert first > 0 and second > 0 and det < 0
    print(f"pi/2 pulses, b=1/12: Schur diagonals {first}, {second}; determinant {det}")
    k = b/(s*(1-b))
    lower = 4*math.asin(math.sqrt(k))
    det = schur(math.sin(2.8/2)**2, math.sin(2.4/2)**2, s, b)[2]
    assert det < 0
    print(f"b={b}: required phase time > {lower:.5f}; pair (2.8, 2.4) determinant {det:.6f}")



if __name__ == "__main__":
    main()
