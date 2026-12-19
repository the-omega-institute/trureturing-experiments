import json
from itertools import product

import sympy as s

I = s.I
Q = s.Rational
h, p, eps = s.symbols("h p eps", real=True)
identity = s.eye(4)
pairs = tuple(product(range(4), repeat=2))


def vec(matrix):
    return s.Matrix([matrix[o, r] for r, o in pairs])


def matrix_unit(a, b):
    matrix = s.zeros(4)
    matrix[a, b] = 1
    return matrix


def commutator(left, right):
    return left * right - right * left


X = s.Matrix([[0, 1], [1, 0]])
Y = s.Matrix([[0, -I], [I, 0]])
Z = s.diag(1, -1)
left = [s.kronecker_product(pauli, s.eye(2)) for pauli in (X, Y, Z)]
right = [s.kronecker_product(s.eye(2), pauli) for pauli in (X, Y, Z)]
singlet = s.Matrix([0, 1, -1, 0]) / s.sqrt(2)
frame = s.Matrix.hstack(singlet, *(pauli * singlet for pauli in left))
assert frame.H * frame == identity
rotation = (s.eye(2) - I * (X + Y + Z)) / 2
for before, after in zip((X, Y, Z), (Y, Z, X)):
    assert (rotation * before * rotation.H - after).applyfunc(s.expand) == s.zeros(2)

k = [1, 1, h]
g = s.Matrix([-2 - h, h, h, 2 - h])
ones = s.ones(4, 1)
B = (g * ones.T + ones * g.T) / 4
W = s.zeros(16)
for a, b in pairs:
    W[5*a, 5*b] = B[a, b]
for i, coeff in enumerate(k, 1):
    j, ell = [idx for idx in (1, 2, 3) if idx != i]
    plus = vec(matrix_unit(0, i) + matrix_unit(i, 0))
    skew = vec(matrix_unit(j, ell) - matrix_unit(ell, j))
    W += coeff * (plus * plus.T - skew * skew.T) / 2

# W = -4(J - I/16), with normalized reference-first Choi J.
choi_blocks = {}
for r, a in pairs:
    unit = matrix_unit(r, a)
    choi_blocks[r, a] = sum(
        (weight * commutator(l, commutator(rgt, unit))
         for weight, l, rgt in zip(k, left, right)), s.zeros(4)
    ) / 4
W_physical = s.Matrix(16, 16, lambda u, w:
                      choi_blocks[pairs[u][0], pairs[w][0]][pairs[u][1], pairs[w][1]])
transform = s.Matrix.hstack(
    *(vec(frame * matrix_unit(o, r) * frame.H) for r, o in pairs)
)
assert (transform.H * W_physical * transform - W).applyfunc(s.expand) == s.zeros(16)

h_of_p = (2*p**2 + 2*p - 1) / (3*p)
x = (2*p + 1)**2 / (6*p)
g_p = g.subs(h, h_of_p)
S = 2 + h_of_p
c = p + h_of_p / 2
delta = 2 + h_of_p**2 - x**2
u = x - S
D = s.diag(0, p, p, 1)
d = s.Matrix([0, p, p, 1])
B_p = B.subs(h, h_of_p)
H = x*s.eye(16) - W.subs(h, h_of_p)
assert s.factor(x - h_of_p - 1/(2*p)) == 0
assert s.factor(x - (p + 1 - h_of_p/2)) == 0
assert (H*vec(D) - c*vec(matrix_unit(0, 0))).applyfunc(s.factor) == s.zeros(16, 1)
assert s.factor(3*delta - u**2) == 0

shifted_g = x*ones + g_p
C = s.eye(4)/x - ones*ones.T/(4*x) - shifted_g*shifted_g.T/(4*x*delta)
assert ((x*identity - B_p)*C - identity).applyfunc(s.factor) == s.zeros(4)
assert (C[:, 0] - d/c).applyfunc(s.factor) == s.zeros(4, 1)
assert s.factor(x - 1 - (4*p**2 - 2*p + 1)/(6*p)) == 0
assert s.factor(c/p - (4*p - 1)*(2*p + 1)/(6*p**2)) == 0

lower_poly = 4*p**3 + 6*p**2 + 3*p - 1
upper_poly = 4*p**3 - 10*p**2 - p + 1
assert s.factor(6*p**2*(x - 1 + c/p) - lower_poly) == 0
assert s.factor(6*p**2*(x - 1 - c/p) - upper_poly) == 0
constraint = s.expand(3*p*(h - h_of_p))
upper_h_poly = 3*h**3 - 10*h**2 + 6*h + 3
assert s.factor(s.resultant(lower_poly, constraint, p) - 36*(3*h**3 + 1)) == 0
assert s.factor(s.resultant(upper_poly, constraint, p) + 36*upper_h_poly) == 0
assert s.Poly(upper_h_poly, h).count_roots(-Q(2, 5), -Q(3, 10)) == 1
assert upper_h_poly.subs(h, -Q(1, 3)) < 0
assert upper_h_poly.subs(h, -Q(3, 10)) > 0
assert s.Poly(upper_poly, p).count_roots(Q(1, 4), 1) == 1
assert s.factor(u - (1 - 4*p)/(2*p)) == 0

mid = Q(1, 4)
assert h_of_p.subs(p, mid) == -Q(1, 2)
assert x.subs(p, mid) == Q(3, 2)
assert delta.subs(p, mid) == 0
mid_spectrum = H.subs(p, mid).eigenvals()
assert mid_spectrum == {0: 1, Q(1, 2): 2, 1: 1, Q(3, 2): 8,
                        2: 1, Q(5, 2): 2, 3: 1}
assert (H.subs(p, mid) * vec(D.subs(p, mid))).is_zero_matrix
assert Q(1, 4) < Q(72, 125)**2
assert 4*(2 - Q(7, 25)**2)*Q(1, 4)**2 < Q(24, 25)**8

for phase in (s.S.One, I):
    A = D + phase*eps*(matrix_unit(0, 1) + matrix_unit(1, 0))
    A += phase**2 * eps**2/p * matrix_unit(0, 0)
    assert s.expand(A.det()) == 0
    assert A[1:, 1:].det() == p**2
    energy = (vec(A).H*H*vec(A))[0]
    expected = 2*(x - 1 + phase**2*c/p)*eps**2 + (x + S/2)*eps**4/p**2
    assert s.factor(energy - expected) == 0

fixtures = []
for p_value, phase in ((Q(2211, 10000), s.S.One), (Q(1421, 5000), I)):
    A = D + phase*eps*(matrix_unit(0, 1) + matrix_unit(1, 0))
    A += phase**2 * eps**2/p * matrix_unit(0, 0)
    deficit = -(x - 1 + phase**2*c/p)
    optimal_eps2 = s.factor(p**2*deficit/(x + S/2)).subs(p, p_value)
    # Use a rational perturbation smaller than the minimizer in eps^2.
    small_eps = Q(1, 1000)
    assert optimal_eps2 > small_eps**2
    A = A.subs({p: p_value, eps: small_eps})
    assert A.rank() == 3
    op = H.subs(p, p_value)
    energy = (vec(A).H*op*vec(A))[0]
    t = (1/(4*x)).subs(p, p_value)
    pairing = t*energy/4
    assert pairing < 0
    h_value = h_of_p.subs(p, p_value)
    expected_side = 3*h_value**3+1 if phase == 1 else upper_h_poly.subs(h, h_value)
    assert expected_side < 0 if phase == 1 else expected_side > 0
    fixtures.append(dict(p=str(p_value), h=str(h_value), eps=str(small_eps),
                         phase=str(phase), t=str(t), H_energy=str(energy),
                         normalized_choi_unnormalized_vector=str(pairing),
                         unit_rank_three_choi_pairing=str(pairing / (vec(A).H*vec(A))[0])))

print(json.dumps({"symbolic_choi_blocks": 16, "midpoint_shifted_spectrum":
                  {str(k): v for k, v in sorted(mid_spectrum.items())},
                  "exterior_controls": fixtures}, sort_keys=True, indent=2))
