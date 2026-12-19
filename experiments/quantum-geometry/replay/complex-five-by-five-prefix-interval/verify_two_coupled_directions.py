"""Replay signed latitude and harmonic bounds for two orthogonal slices."""

from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
import json

A = Q(167, 1250)
S_MARK = Q(5427, 20000)
Y0, Y1 = Q(3, 10), 4*A
K4, C4 = Q(100, 3033), Q(12500, 21231)
K, J = 2 + K4, 2 + K4*(1 + 2*S_MARK)
SCALE = 10**10
RHO_GRID = 10**7

def residual(y):
    return 1 - A - S_MARK - y

def budget(y):
    return Q(25, 24)*(Y1*Y1-y*y)

def sqrt_down(v):
    assert v >= 0
    return Q(isqrt(v.numerator*SCALE**2 // v.denominator), SCALE)

def sqrt_up(v):
    root = sqrt_down(v)
    return root if root*root == v else root + Q(1, SCALE)

def phase_coefficients(rho, n):
    return Q(n*n, 4) + Q(n, 4*(n-2)), n*(4-rho), 1-(2*n+1)*rho

def phase_upper(rho, n, g, D):
    a, b, constant = phase_coefficients(rho, n)
    M = (a*D+b)*D+constant
    if M < 0:
        return M

    determinant = M/(2*n*(1-D))
    denominator = 1+n*g/2-determinant
    if denominator <= 0:
        return M

    alpha = M/(sqrt_down(Q(2*n))*denominator)
    beta = (n+1)*sqrt_up(2*D)/((2-D)*denominator)
    t_upper = min(D, D/(n-2)+sqrt_up(4*M/(n*(n-2))))
    curvature = Q(n*n, 4)-n*beta*beta
    t_max = min(t_upper, n*alpha*beta/curvature) if curvature > 0 else t_upper
    harmonic = (1+n*D+Q(n*n, 4)*(D*D-t_max*t_max)-(1+n)*rho
                +n*(alpha+beta*t_max)**2+determinant**2)
    return min(M, harmonic)

@lru_cache(maxsize=8192)
def deficit(rho):
    assert 0 < rho <= S_MARK
    p = int(Q(14, 3)/rho-3+Q(1, 2))
    phases = (p-1, p, p+1)
    assert min(phases) > 2
    g = rho/(3-rho)
    for n in phases:
        a, b, constant = phase_coefficients(rho, n)
        if constant < 0:
            root = (-b+sqrt_down(b*b-4*a*constant))/(2*a)
            candidate = Q(int(root*SCALE), SCALE)
            assert candidate >= 0 and (a*candidate+b)*candidate+constant <= 0
            g = max(g, candidate)
    lower, upper = g, Q(1, 5)
    assert g < upper
    for _ in range(12):
        mid = (lower+upper)/2
        if any(phase_upper(rho, n, g, mid) < 0 for n in phases):
            lower = mid
        else:
            upper = mid
    return lower

def margin(yl, yh, ul, uh, zl, zh, ceiling, fmax):
    r = residual(yh)
    width = r/2+ceiling if fmax is None else fmax
    fa, fb = ul*width, uh*width
    assert 0 <= fa <= fb < r
    R = r+zl
    rho = max(fa, min(S_MARK, R-fb), min(S_MARK, R/2))
    D = deficit(Q(int(rho*RHO_GRID), RHO_GRID))
    marked_product = min(fa*(R-fa), fb*(R-fb))
    trace_loss = zh/2+sqrt_up(Q(5, 4)*zh*(2*yh-zh))
    e4_pair = (1-D)*max(0, -2*A+yl/2-trace_loss+2*D)
    marked_center = K*S_MARK*R+J*marked_product+C4*e4_pair
    e4_marked = S_MARK*R+(1+2*S_MARK)*marked_product
    witness_centers = C4*e4_marked+(K+C4)*e4_pair/2
    return max(marked_center, witness_centers)-budget(yl)

def cover(ylo, yhi, ceiling, fmax, threshold=Q(1, 10**6)):
    assert Y0 <= ylo < yhi <= Y1
    assert 0 < ceiling < residual(yhi)/2 and 2*ceiling < ylo
    assert fmax is None or 0 < fmax < residual(yhi)
    stack = [(ylo, yhi, Q(0), Q(1), Q(0), 2*ceiling, 0)]
    leaves, depth, minimum = 0, 0, None
    volume = Q(0)
    while stack:
        yl, yh, ul, uh, zl, zh, level = stack.pop()
        lower = margin(yl, yh, ul, uh, zl, zh, ceiling, fmax)
        if lower > threshold:
            leaves += 1
            volume += (yh - yl) * (uh - ul) * (zh - zl)
            depth = max(depth, level)
            minimum = lower if minimum is None else min(minimum, lower)
        else:
            assert level < 35, (str(ceiling), str(fmax), *(float(v) for v in (yl,yh,ul,uh,zl,zh,lower)))
            fscale = residual(yl)/2+ceiling if fmax is None else fmax
            spans = (yh-yl, fscale*(uh-ul), zh-zl)
            axis = spans.index(max(spans))*2
            ends = [yl, yh, ul, uh, zl, zh]
            left, right = ends.copy(), ends.copy()
            left[axis+1] = right[axis] = (ends[axis]+ends[axis+1])/2
            stack.extend(((*left, level+1), (*right, level+1)))
    assert volume == 2 * ceiling * (yhi - ylo)
    return dict(y=[str(ylo), str(yhi)], L_upper=str(ceiling),
                f_upper="all physical f" if fmax is None else str(fmax),
                closed_leaves=leaves, max_depth=depth, margin_floor_in_1e12=int(minimum*10**12))

def replay():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    reciprocal_v = Q(37, 200)
    reciprocal_cap = 2+3/reciprocal_v
    floors = []
    for units in range(6):
        remaining = 5-units
        t = Q(2-units, remaining-1) if units < 2 else remaining/(reciprocal_cap-units)
        floors.append(units*(units-1)-4*units+6+2*remaining*(units-2)*t+remaining*(remaining-1)*t*t)
    assert min(floors) == 6*reciprocal_v**2 > budget(Y0)
    reciprocal_factor = 6/(3+2*reciprocal_v)
    assert K4 == 24*reciprocal_factor*Q(1, 6)**4
    assert C4 == 24*reciprocal_factor*Q(5, 6)**4/35
    rho_test, D_test = Q(1, 4), Q(113, 1000)
    old_linear = (4-rho_test)*D_test-2*rho_test
    old_mean_floor = 1-rho_test-(old_linear/D_test)**2
    # Dropping the nonnegative n/(n-2) term and minimizing over real n
    # proves the mean-only selector cannot give D_test at this rho.
    assert old_mean_floor > 0 and rho_test/(3-rho_test) < D_test < deficit(rho_test)
    rectangles = [
        (Y0, Y1, Q(1, 25000), None),
        (Y0, Y1, Q(19, 10000), Q(1, 40)),
        (Q(67, 200), Q(89, 250), Q(7, 2500), Q(11, 2000)),
        (Y0, Q(8, 25), Q(7, 50000), None),
        (Q(21, 50), Y1, Q(1, 10000), None),
    ]
    rows = [cover(*region) for region in rectangles]
    return dict(trial="3583/250", marked_square=str(S_MARK), physical_q="0 <= q <= 1-f",
                closed_regions=rows, deficit_at_1_4=str(deficit(rho_test)),
                mean_only_floor_at_113_over_1000=str(old_mean_floor))

if __name__ == "__main__":
    print(json.dumps(replay(), sort_keys=True, indent=2))
