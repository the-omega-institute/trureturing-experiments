"""Exact rational witnesses for descent and phase averaging of spherical holonomy."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

loop = run_path(str(Path(__file__).with_name("ch39-finite-shortest-arc-holonomy.py")))["loop"]

ONE = (1, 0, 0, 0)
I = (0, 1, 0, 0)
J = (0, 0, 1, 0)
K = (0, 0, 0, 1)


def multiply(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conjugate(q):
    return q[0], -q[1], -q[2], -q[3]


def act(matrix, q):
    return tuple(sum(a*b for a, b in zip(row, q)) for row in matrix)


def hopf(q):
    return multiply(multiply(q, I), conjugate(q))


def dot(p, q):
    return sum(a*b for a, b in zip(p, q))


def phase_mean(matrix, q):
    # A quarter phase reverses the transverse part of the Hopf image.
    return tuple((a+b)/2 for a, b in zip(
        hopf(act(matrix, q)), hopf(act(matrix, multiply(q, I)))))


def certify(triangle, expected_cos, expected_alignment):
    holonomy = loop(*triangle)
    assert act(holonomy, ONE) == ONE
    plane_cos = (sum(holonomy[i][i] for i in range(4))-2)/2
    pole_alignment = dot(I, act(holonomy, I))
    assert plane_cos == expected_cos
    assert pole_alignment == expected_alignment

    for q in (ONE, I, J, K, (Q(3,5), 0, Q(4,5), 0)):
        q_phase = multiply(q, I)
        assert hopf(q) == hopf(q_phase)
        a, b = hopf(act(holonomy, q)), hopf(act(holonomy, q_phase))
        assert sum((x-y)**2 for x, y in zip(a,b)) == 4*(1-pole_alignment**2)
        # Closed transport fixing 1 acts by quaternion conjugation.
        expected = tuple(pole_alignment*x for x in act(holonomy, hopf(q)))
        assert phase_mean(holonomy, q) == expected

    # In the normalized Choi matrix, the Bell basis diagonalizes D_c.
    bell_vectors = ((1, 0, 0, 1), (1, 0, 0, -1),
                    (0, 1, 1, 0), (0, 1, -1, 0))
    choi = [[pole_alignment*Q(a*b,2) + (1-pole_alignment)*Q(i==j,4)
             for j, b in enumerate(bell_vectors[0])]
            for i, a in enumerate(bell_vectors[0])]
    eigenvalues = ((1+3*pole_alignment)/4, (1-pole_alignment)/4)
    for vector, value in zip(bell_vectors, (eigenvalues[0],)+(eigenvalues[1],)*3):
        assert act(choi, vector) == tuple(value*x for x in vector)
    print("angle cosine =", plane_cos, "pole alignment =", pole_alignment,
          "fibre diameter squared =", 4*(1-pole_alignment**2),
          "normalized Choi spectrum (simple, triple) =", eigenvalues)
    return holonomy, eigenvalues


def main():
    triangle = ((5,0,0,0), (3,4,0,0), (3,0,4,0))
    h, spectrum = certify(triangle, Q(15,17), Q(15,17))
    assert hopf(act(h, ONE)) == I
    assert hopf(act(h, I)) == (0,Q(161,289),Q(240,289),0)
    assert spectrum == (Q(31,34), Q(1,34))

    # Rotate the entire triangle, keeping the Hopf pole fixed.
    # The angle is identical, but now the holonomy axis equals the pole.
    _, spectrum = certify(((5,0,0,0), (3,0,4,0), (3,0,0,4)), Q(15,17), Q(1))
    assert spectrum == (1, 0)

    # A non-antipodal spherical triangle with D=0 and det G=16/225.
    # Its loop reverses the Hopf pole, so the averaged operation is not CP.
    half_turn = ((15,0,0,0), (9,12,0,0), (-10,-10,5,0))
    x, y, z = (Q(dot(half_turn[i], half_turn[(i+1)%3]),225) for i in range(3))
    assert min(x,y,z) > -1
    assert 1+x+y+z == 0
    assert 1+2*x*y*z-x*x-y*y-z*z == Q(16,225)
    _, spectrum = certify(half_turn, Q(-1), Q(-1))
    assert spectrum == (Q(-1,2), Q(1,2))


if __name__ == "__main__":
    main()
