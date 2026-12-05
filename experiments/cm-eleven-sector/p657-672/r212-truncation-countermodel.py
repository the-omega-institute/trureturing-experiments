"""Exact obstruction: Hermitian component truncation need not preserve positivity.

This is an abstract two-dimensional example, not a negative CM witness.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json

B = Path(__file__).parent
E = 4096
Q = [[F(3, 128), F(1, 128)], [F(1, 128), F(1, 128)]]


def mul(a, b):
    return [[sum((a[i][k]*b[k][j] for k in range(2)), F())
             for j in range(2)] for i in range(2)]


def trunc(x):
    return (1 if x >= 0 else -1)*(abs(x.numerator)//x.denominator)


A = mul(Q, Q)
EA = [[E*x for x in row] for row in A]
assert EA == [[F(5, 2), F(1)], [F(1), F(1, 2)]]
R = [[F(trunc(x)) for x in row] for row in EA]
assert R == [[F(2), F(1)], [F(1), F(0)]]
assert A[0][0] > 0 and A[0][0]*A[1][1]-A[0][1]**2 > 0
x = [F(1), F(-3)]
quadratic = sum((x[i]*R[i][j]*x[j] for i in range(2) for j in range(2)), F())
assert quadratic == -4
assert all(R[i][j] == R[j][i] for i in range(2) for j in range(2))
assert all(abs(A[i][j]-R[i][j]/E) < F(1, E)
           for i in range(2) for j in range(2))
family = []
for s in [1, 2, 4, 8, 16, 32, 64, 128, 1024]:
    Qs = [[F(3, 2*s), F(1, 2*s)], [F(1, 2*s), F(1, 2*s)]]
    As = mul(Qs, Qs)
    assert [[s*s*v for v in row] for row in As] == EA
    family.append(dict(s=s, E=s*s, operator_error=str(F(1, 2*s*s)),
                       negative_eigenvalue_scaled='1-sqrt(2)'))
report = dict(status='pass', scope='abstract exact truncation obstruction; not a CM witness',
              denominator=E, Q=[[str(v) for v in row] for row in Q],
              scaled_square=[[str(v) for v in row] for row in EA],
              truncated_square=[[str(v) for v in row] for row in R],
              witness=list(map(str, x)), negative_quadratic=str(quadratic),
              Q_squared_positive_definite=True, R_hermitian=True,
              R_positive_semidefinite=False, component_error_strictly_below=str(F(1, E)),
              arbitrarily_fine_square_denominators=family,
              source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(B/'r212-truncation-countermodel.json').write_text(json.dumps(report, indent=2)+'\n')
print('Exact E=4096 countermodel: Q^2 is positive definite, truncated R is Hermitian with x*R*x=-4.')
