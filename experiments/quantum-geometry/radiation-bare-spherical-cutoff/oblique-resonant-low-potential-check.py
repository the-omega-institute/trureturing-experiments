"""Standalone arithmetic replay of the common-affine, low-band potential port."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import ceil, factorial, floor, isqrt

getcontext().prec = 72


def decimal(rational):
    return D(rational.numerator) / D(rational.denominator)


def log_bounds(z, count):
    lo = 2 * sum(z**(2*k+1) / (2*k+1) for k in range(count))
    return lo, lo + 2*z**(2*count+1) / ((2*count+1)*(1-z*z))


def atan_bounds(z, count):
    assert count % 2 == 0
    lo = sum((-1)**k * z**(2*k+1) / (2*k+1) for k in range(count))
    return lo, lo + z**(2*count+1) / (2*count+1)


a, b = atan_bounds(F(1, 5), 64)
c, d = atan_bounds(F(1, 239), 32)
pi_lo, pi_hi = 16*a - 4*d, 16*b - 4*c
assert 3 < pi_lo < pi_hi < F(10, 3)
pi = decimal((pi_lo + pi_hi)/2)
l32, u32 = log_bounds(F(1, 5), 8)
assert F(403256, 10**6) < 15-36*u32 < 15-36*l32 < F(403257, 10**6)
l2, u2 = log_bounds(F(1, 3), 4)
assert F(2, 3) < l2 < u2 < F(3, 4)

min_log, min_j0 = F(8, 3), F(1023, 1024)
assert min_j0 > F(5, 6)
assert (min_log-F(1, 3))*min_j0 - F(1, 1024) > F(5, 6)*min_log
assert F(1, 4)-1/min_log**2 == F(7, 64)
assert F(9, 64)-F(4, 9)*(F(1, 32)+F(3, 32)+F(9, 64)) == F(13, 576)
# Retain pi and B symbolically through their powers in each coefficient.
decay = F(1, 20)
K_coeff = F(64, 243)   # pi / B
slope = F(1, 3)
gap_coeff = -K_coeff*decay**2/4  # pi / B
baseline_coeff = F(2, 3)*decay**2  # pi
assert 4*decay == F(1, 5)
assert gap_coeff == -F(1, 6075)
assert gap_coeff/slope == -F(1, 2025)
assert gap_coeff/(slope*baseline_coeff) == -F(8, 27)
assert -gap_coeff/baseline_coeff == F(8, 81)
assert 3+decay == F(61, 20)
assert gap_coeff/(K_coeff/4) == -F(1, 400)  # 1/(pi^2 I_1)
print("exact guards: B>0, both Bessel signs and all normalizations")


def disk_count(cap):
    if cap < 0:
        return 0
    rim = isqrt(cap)
    return sum(2*isqrt(cap-y*y)+1 for y in range(-rim, rim+1))


def low(h, R):
    return h**20 < R**19


# The moving cutoff itself can hit an integer even though it is a strict inequality.
assert not low(2**19, F(2**20))
assert low(2**19-1, F(2**20))
for R in [F(3), F(5), F(25, 4), F(63, 8)]:
    coordinates = range(-floor(R), floor(R)+1)
    for strict in [False, True]:
        cap = ceil(R*R)-1 if strict else floor(R*R)
        by_rows = [0, 0]
        direct = [0, 0]
        for h in range(1, floor(R)+1):
            by_rows[not low(h, R)] += 2*disk_count(cap-h*h)
        for i in coordinates:
            if not i:
                continue
            for j in coordinates:
                for k in coordinates:
                    norm = i*i+j*j+k*k
                    inside = norm < R*R if strict else norm <= R*R
                    if inside:
                        direct[not low(abs(i), R)] += 1
        assert by_rows == direct
        print("signed lattice", R, "strict" if strict else "inclusive", by_rows)


def geometry(p, R):
    ell = p/R
    alpha = 3*ell/2
    nu = 1-alpha
    L = 1/nu
    y1 = (L*L+3).sqrt()
    z1 = (y1-L)/(y1+L)
    lam = nu*(1-z1)**(2*nu)
    return ell, nu, z1, lam


def phase(p, R):
    ell, nu, z1, _ = geometry(p, R)
    alpha = 3*ell/2
    partial = 1/alpha
    power = D(1)
    for k in range(1, 161):
        power *= z1
        partial += (k+1)*power/(k+alpha)
    prefactor = 3*nu*(1-z1)**2
    # Positive omitted terms, with (k+1)/(k+alpha) < 2 for k >= 1.
    tail = prefactor*2*power*z1/(1-z1)
    return prefactor*partial, tail


def charge(p, R):
    ell = p/R
    alpha = 3*ell/2
    return (4*alpha*(2-alpha)/(3*(1-alpha)**2)).sqrt()


def affine_primitive(u, delta):
    # Integral of [u(u+2)]**delta. The omitted binomial tail is negligible
    # at the displayed precision on 0 < u <= 1.
    factor = D(1)
    series = factor/(1+delta)
    for j in range(1, 201):
        factor *= (delta-j+1)*u/(2*j)
        series += factor/(1+delta+j)
    return D(2)**delta*u**(1+delta)*series


def bisect(lower, upper, value, descending=False, steps=184):
    for _ in range(steps):
        mid = (lower+upper)/2
        if (value(mid) > 0) == descending:
            lower = mid
        else:
            upper = mid
    return lower, upper


for R in map(D, ("256", "1024.25", "1048576")):
    winding = round(phase(D("1.5"), R)[0]/(2*pi))
    target = 2*pi*winding
    left, right = bisect(D(1), D(2), lambda p: phase(p, R)[0]-target, True, 160)
    lphase, _ = phase(left, R)
    rphase, rtail = phase(right, R)
    assert lphase > target > rphase+rtail
    p_minus = (left+right)/2
    dp = R**-3
    p_plus = p_minus+dp
    assert 1 < left < right < p_plus < 2
    phase_error = R*abs(phase(p_plus, R)[0]-target)
    rho_slope = (charge(p_plus, R)/charge(p_minus, R)-1)/dp
    assert 0 < phase_error*R < 1
    assert D(1)/4 < rho_slope < D(1)/2
    print(f"resonance R={R} N={winding} p_minus={p_minus:.18f}"
          f" rho_slope={rho_slope:.10f} R*phase_bound={R*phase_error:.6f}")
    for p in (p_minus, p_plus):
        ell, nu, _, lam = geometry(p, R)
        log_xc = (ell/(R*lam)).ln()/ell
        # For v <= 2, the exact density divided by the reduced one is
        # 1+O(x_c**(2/3)). Bound its effect below the inverse bracket.
        assert 128*(2*log_xc/3).exp() < D("1e-100")
        delta = ell/nu
        origin_u = D(2).sqrt()-1
        norm = affine_primitive(origin_u, delta)
        previous_b = D(1)
        for zeta in [D("1.5"), D(2)]:
            residual = lambda u: affine_primitive(u, delta)/norm-zeta
            u_lo, u_hi = bisect(origin_u, D(1), residual, steps=150)
            assert residual(u_lo) < -D("1e-55") < D("1e-55") < residual(u_hi)
            u = (u_lo+u_hi)/2
            v = (u*(u+2))**(1/(2*nu))
            b_R = v**ell
            assert 1 < v < 2 and previous_b < b_R < 1+2/R
            previous_b = b_R
        print(f"affine R={R} p={p:.18f} b_R(zeta=1)=1 b_R(zeta=2)={b_R:.12f}")


# Termwise integration of Bessel polynomials against log moments.
gamma = D("0.5772156649015328606065120900824024310421593359399235988057672348848677")
gamma_shift = D(2).ln()-gamma


def product(left, right):
    output = [D(0)]*(len(left)+len(right)-1)
    for i, first in enumerate(left):
        for j, second in enumerate(right):
            output[i+j] += first*second
    return output


def bessel_integral(a, weight, squared_sum, order):
    j0, offset = [], []
    harmonic = D(0)
    for k in range(order+1):
        if k:
            harmonic += D(1)/k
        j0.append(D((-1)**k)/(4**k*factorial(k)**2))
        offset.append(-(gamma_shift-harmonic)*j0[-1])
    jj, jo, oo = product(j0, j0), product(j0, offset), product(offset, offset)
    log_a = a.ln()
    result = D(0)
    sign = 1 if squared_sum else -1
    for k, (q, r, s) in enumerate(zip(jj, jo, oo)):
        power = weight+2*k+1
        m0 = a**power/power
        m1 = m0*(log_a-D(1)/power)
        m2 = m0*((log_a-D(1)/power)**2+D(1)/power**2)
        result += q*m0+sign*(2/pi)**2*(q*m2+2*r*m1+s*m0)
    return result


I1 = bessel_integral(D(1), 3, False, 20)
assert decimal(F(13, 576)) < I1 < D(1)/4
assert abs(I1-bessel_integral(D(1), 3, False, 18)) < D("1e-44")
fixed = D(1)/16
low_fixed = bessel_integral(fixed, 3, False, 20)
assert low_fixed < -decimal(F(7, 256))*fixed**4*fixed.ln()**2
assert I1-low_fixed > I1
print(f"Bessel I1={I1:.14f} fixed-band integral={low_fixed:.12E}")
for R in (D(10)**20, D(10)**60, D(10)**120, D(10)**600):
    a = R**-decimal(decay)
    m = -a.ln()
    g_int = (pi*pi/4)*bessel_integral(a, 3, False, 20)
    F_int = (pi*pi/4)*(bessel_integral(a, 2, True, 20)-bessel_integral(a, 4, True, 20))
    gap = g_int/(a**4*m**2)
    baseline = F_int/(a**3*m**2)
    assert gap < 0 and baseline > 0
    print(f"integral convergence R=1e{R.adjusted()} g={gap:.10f} baseline={baseline:.10f}")
assert abs(gap+D(1)/4) < D("0.01")
assert abs(baseline-D(1)/3) < D("0.01")
