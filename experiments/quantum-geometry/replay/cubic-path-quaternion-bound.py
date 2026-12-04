"""Certify the finite width-three path-power witness in Appendix E.8.1.9.4."""

from fractions import Fraction as F
from math import comb

def quaternion(vector):
    n = 10**9
    norm_squared = sum(component * component for component in vector)
    denominator = n * n + norm_squared
    return (F(n * n - norm_squared, denominator),
            *(F(2 * n * component, denominator) for component in vector))

def dot(left, right):
    return sum(x * y for x, y in zip(left, right))

def multiply(left, right):
    a, x, y, z = left
    b, u, v, w = right
    return (a*b - x*u - y*v - z*w,
            a*u + b*x + y*w - z*v,
            a*v + b*y + z*u - x*w,
            a*w + b*z + x*v - y*u)

def conjugate(value):
    return (value[0], *(-component for component in value[1:]))

A, B, C = (quaternion(vector) for vector in (
    (0, 0, 559674646), (140944875, 0, 1794074670),
    (15384930454, 0, -1143172749)))
w = F('.02201776238')
defect_upper = F('.109984552')
spectral_upper = F('.991804793')
face_cosines = (dot(multiply(A, A), B), dot(multiply(A, B), C),
                dot(multiply(B, A), C))

def cos_lower(t):
    return 1 - t**2/2 + t**4/24 - t**6/720

def cos_upper(t):
    return cos_lower(t) + t**8/40320

assert 0 < defect_upper < 1
defect_margin = min(face_cosines) - cos_upper(defect_upper)
assert min(face_cosines) < 1 and defect_margin > F('3.14e-11')

Ainv = conjugate(A)
Q = multiply(C, multiply(Ainv, multiply(Ainv, Ainv)))
Q_rotated = multiply(multiply(A, Q), Ainv)
noncommutation = dot(Q[1:], Q[1:])**2 - dot(Q[1:], Q_rotated[1:])**2
assert noncommutation > F('.00059925')

# Ascending power coefficients of D and of each coordinate of H.
D = [spectral_upper + w*B[0], 3*(1-w)*C[0], -2*w*B[0], -4*(1-w)*C[0]]
H = [[-(1-w)*C[j], 2*w*B[j], 4*(1-w)*C[j]] for j in (1, 2, 3)]
assert spectral_upper > w * abs(B[0]) + (1-w) * abs(C[0])
P = [F(0) for _ in range(7)]
for i, left in enumerate(D):
    for j, right in enumerate(D):
        P[i+j] += left * right
for coordinate in H:
    for i, left in enumerate(coordinate):
        for j, right in enumerate(coordinate):
            P[i+j] -= left * right
            P[i+j+2] += left * right

def bernstein_coefficients(lo, hi):
    local = [(hi-lo)**i * sum(P[j]*comb(j,i)*lo**(j-i) for j in range(i,7))
             for i in range(7)]
    return [sum(local[i]*F(comb(k,i),comb(6,i)) for i in range(k+1))
            for k in range(7)]

pending = [(F(-1), F(1), 0)]
leaves = []
while pending:
    lo, hi, depth = pending.pop()
    minimum = min(bernstein_coefficients(lo, hi))
    if minimum > F('1e-14'):
        leaves.append((depth, minimum))
    else:
        assert depth < 13
        mid = (lo + hi) / 2
        pending.extend([(lo, mid, depth+1), (mid, hi, depth+1)])

minimum = min(value for _, value in leaves)
assert len(leaves) == 25 and max(depth for depth, _ in leaves) == 13
assert minimum > F('1.9479e-12')

count = 150000
radius = F('.12811262')
cosine_bound = cos_lower(radius)
window_bound = 1 - (9-5*w)*F(22, 7)**2/(2*(count+1)**2)
assert 0 < radius < 1 and cosine_bound > 0 and window_bound > 0
radius_margin = cosine_bound * window_bound - spectral_upper
assert radius_margin > F('1.4485e-9')
assert radius / defect_upper == F(32028155, 27496138)
assert 3 * radius**2 > 4 * defect_upper**2
print("Certified lower bound for R/e:", radius / defect_upper)
print("Minimum Bernstein coefficient:", minimum)
