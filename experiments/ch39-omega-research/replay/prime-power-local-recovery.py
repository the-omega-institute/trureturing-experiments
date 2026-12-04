from fractions import Fraction as Q

def log_bounds(x):
    z = (x - 1) / (x + 1)
    lower = 2 * sum(z**(2*j + 1) / (2*j + 1) for j in range(20))
    return lower, lower + 2*z**41 / (41*(1 - z*z))

def response(u):
    return (1 - u*u)**4

h, T = Q(1, 10), 4096
log2_lo, log2_hi = log_bounds(Q(2))
log3_lo, _ = log_bounds(Q(3))
assert log2_lo > h and 12*log2_hi < Q(42, 5)
assert min(log_bounds(Q(3, 2))[0], log_bounds(Q(4, 3))[0]) > 2*h

variation = 2*(144 + 384 + 2*Q(1152, 7)) + 768
assert variation == Q(17376, 7)
for p, lower, amplitude, limit in (
    (2, log2_lo, Q(49, 100), Q(4, 10**6)),
    (3, log3_lo, Q(63, 100), Q(31, 10**7)),
):
    assert lower**2 > p*amplitude**2
    tail = 10*variation*(Q(42, 20) + Q(1, 16)) / (amplitude*h**4*T**4)
    assert tail < limit

r, e = Q(81, 256), Q(1004, 10**6)
lo, hi = Q(4994, 10000), Q(5006, 10000)
assert 0 < r - e < r + e < 1
assert response(lo) > r + e and response(hi) < r - e
v_min, v_max = lo*Q(999, 1001), hi*Q(1001, 999)
assert 0 < v_min < v_max < 1
left, right = response(v_max) - e, response(v_min) + e
assert Q(31270, 10**5) < left <= right < Q(32012, 10**5)
assert response(Q(1, 2)) == r and response(Q(3, 4)) == Q(2401, 65536)
assert response(Q(3, 4)) + e < Q(31270, 10**5)
assert response(Q(0)) == 1 and response(Q(1)) == 0
