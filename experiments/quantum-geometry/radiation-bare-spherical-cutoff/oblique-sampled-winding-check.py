"""Replay the sampled winding arithmetic and a finite affine oscillator spot check."""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from hashlib import sha256
from math import atan, ceil, cos, exp, floor, fsum, gcd, hypot, isqrt, log, pi, sin, sqrt
from pathlib import Path
from runpy import run_path


CONTINUOUS_CHECKER = "oblique-first-harmonic-rate-check.py"
CONTINUOUS_SHA256 = "c1afa55ddc6cb6b7dfb746be3ba48346ee983d41f5201c2fac920b8193e40b50"


def tick_count(radius):
    """Find floor(R - cbrt(R)) by testing the defining cubic over Q."""
    low, high = 0, floor(radius) + 1
    assert radius >= 1
    while high - low > 1:
        middle = (low + high) // 2
        if (radius - middle) ** 3 >= radius:
            low = middle
        else:
            high = middle
    return low


def ticks_from_squared_radius(radius_squared):
    """Find floor(R - cbrt(R)) when the exact input is R squared."""
    assert radius_squared >= 1
    low, high = 0, isqrt(floor(radius_squared)) + 1
    while high - low > 1:
        middle = (low + high) // 2
        # Both sides of (R^2 + 3k^2 - 1) R >= k (3R^2 + k^2) are nonnegative.
        left_squared = radius_squared * (radius_squared + 3 * middle**2 - 1)**2
        right_squared = (middle * (3 * radius_squared + middle**2))**2
        if left_squared >= right_squared:
            low = middle
        else:
            high = middle
    return low


def eligible_windings(lower_phase_upper, upper_phase_lower, anchor_lower, anchor_upper):
    """Inclusive integer bounds certified by phase enclosures in turns."""
    first = ceil(max(lower_phase_upper, anchor_upper - 2))
    last = floor(min(upper_phase_lower, anchor_lower + 2)) - 1
    return first, last


def dyadic_denominator(radius_floor):
    return 1 << ((radius_floor + 1)**3 - 1).bit_length()


def rounded_phase_turn(node, ticks, denominator):
    """Round the exact phase in turns to a dyadic fraction, with ties upward."""
    numerator = (2 * denominator * node + ticks) // (2 * ticks)
    return Fraction(numerator, denominator)


def extra_aliases(last_row, ticks):
    return {
        (h, sign)
        for h in range(1, last_row + 1)
        for sign in (1, -1)
        if (h, sign) != (1, 1) and (sign * h - 1) % ticks == 0
    }


def check_caps_and_aliases():
    cases = 0
    squared_radii = (
        n * n + offset
        for n in range(16, 81)
        for offset in (Fraction(-1, 2), 0, Fraction(1, 2), 1)
    )
    for radius_squared in squared_radii:
        inclusive, strict = floor(radius_squared), ceil(radius_squared) - 1
        assert inclusive - strict == int(radius_squared.denominator == 1)
        for cap in (inclusive, strict):
            last_row = isqrt(cap)
            cone_last_row = isqrt(cap // 10)
            for ticks in range((last_row + 1) // 2 + 1, last_row + 4):
                expected = {(h, sign) for h, sign in
                            ((ticks - 1, -1), (ticks + 1, 1)) if h <= last_row}
                assert extra_aliases(last_row, ticks) == expected
                assert (not expected) == (ticks >= last_row + 2)
                assert not extra_aliases(cone_last_row, ticks)
                for h, _ in expected:
                    transverse_cap = cap - h * h
                    # Each admitted disk lies inside its integer bounding square.
                    assert (2 * isqrt(transverse_cap) + 1) ** 2 <= 9 * (1 + transverse_cap)
                cases += 1
    for radius in range(16, 81):
        # The inclusive cap admits its axial row at an integer radius.
        assert extra_aliases(radius, radius + 1) == {(radius, -1)}
        assert not extra_aliases(radius - 1, radius + 1)
    print(f"sharp cap, signed alias and cone fixtures: {cases}")


def check_tick_count_and_witness():
    radii = {Fraction(n) + offset for n in range(32, 161)
             for offset in (0, Fraction(1, 3), Fraction(3, 4))}
    radii.update(Fraction(cube + offset) for cube in (64, 125, 216, 1000, 4096)
                 for offset in (-1, 0, 1))
    witness_cases = 0
    for radius in sorted(radii):
        ticks = tick_count(radius)
        assert ticks_from_squared_radius(radius**2) == ticks
        distance = radius - ticks
        assert distance >= 1 and distance**3 >= radius > (distance - 1)**3
        whole = floor(radius)
        if radius.denominator == 1:
            assert distance == next(n for n in range(1, whole) if n**3 >= whole)
        cap = ceil(radius * radius) - 1
        for grid_size in sorted({ticks, whole, whole - isqrt(whole)}):
            row = grid_size - 1
            distance = radius - grid_size
            width_argument = radius * (distance + 1) / 8
            width = isqrt(floor(width_argument))
            assert row > 0 and row**4 >= radius
            assert radius**2 - row**2 == (distance + 1) * (radius + row)
            assert row**2 + 2 * width**2 <= cap
            assert (2 * width + 1)**2 >= width_argument
            assert (-row - 1) % grid_size == 0 and (row - 1) % grid_size != 0
            witness_cases += 1
    print(f"exact tick rounding: {len(radii)} radii, strict-interior witness: {witness_cases} fixtures")


def check_squared_radius_rounding():
    # Both caps and the grid change at the exact cube. These flank it with
    # rational squared radii whose positive square roots are irrational.
    for root in (2, 4, 17, 2**17):
        radius = root**3
        for offset, tick_offset, cap_offsets in (
            (Fraction(-1, 2), -1, (-1, -1)),
            (0, 0, (0, -1)),
            (Fraction(1, 2), 0, (0, 0)),
        ):
            squared = radius**2 + offset
            assert ticks_from_squared_radius(squared) == radius - root + tick_offset
            assert (floor(squared) - radius**2, ceil(squared) - 1 - radius**2) == cap_offsets
        assert ticks_from_squared_radius((radius + 1)**2) == radius - root
    # The exact subtraction is just below an integer at this off-cube input.
    radius = 2**51 + 1
    assert ticks_from_squared_radius(radius**2) == radius - (2**17 + 1)
    print("squared-radius rounding: 16 cap/cube fixtures and an off-cube large integer")


def check_winding_and_phase_rounding():
    fixtures = (
        (10, 20, 10, 10, (10, 11)),
        (10, 20, 20, 20, (18, 19)),
        (Fraction(41, 4), Fraction(83, 4), Fraction(41, 4), Fraction(41, 4), (11, 11)),
        (-20, -10, Fraction(-27, 2), -13, (-15, -13)),
        (Fraction(41, 4), Fraction(47, 4), 11, 11, (11, 10)),
        (10, 20, Fraction(53, 4), Fraction(55, 4), (12, 14)),
    )
    for lower, upper, anchor_lower, anchor_upper, expected in fixtures:
        first, last = eligible_windings(lower, upper, anchor_lower, anchor_upper)
        assert (first, last) == expected
        certified = range(first, last + 1)
        direct = [n for n in range(floor(lower), ceil(upper) + 1)
                  if lower <= n and n + 1 <= upper
                  and anchor_upper - n <= 2 and n + 1 - anchor_lower <= 2]
        assert list(certified) == direct

    cases = 0
    for radius in range(16, 81):
        ticks = ticks_from_squared_radius(radius**2)
        denominator = dyadic_denominator(radius)
        previous = Fraction(-1)
        for node in range(ticks):
            rounded = rounded_phase_turn(node, ticks, denominator)
            assert 0 <= rounded < 1 and previous < rounded
            assert abs(rounded - Fraction(node, ticks)) <= Fraction(1, 2 * denominator)
            previous = rounded
            cases += 1
        assert rounded_phase_turn(0, ticks, denominator) == 0
    assert rounded_phase_turn(1, 8, 4) == Fraction(1, 4)
    print(f"integer winding enclosures: {len(fixtures)} fixtures, dyadic phase rounding: {cases} nodes")


def check_cyclic_identity():
    cases = 0
    for ticks in range(3, 29):
        data = [Fraction((-1)**j * (j + 1), j + 2) for j in range(ticks)]
        for frequency in range(-2 * ticks, 2 * ticks + 1):
            # Compare coefficients in Q[X]/(X^K-1) before taking X at a root.
            lhs, rhs = [Fraction(0)] * ticks, [Fraction(0)] * ticks
            for j, value in enumerate(data):
                exponent = frequency * j
                lhs[exponent % ticks] += value
                lhs[(exponent + frequency) % ticks] -= value
                rhs[exponent % ticks] += value - data[j - 1]
            assert lhs == rhs
            # The geometric sum follows the complete orbit of the step n mod K.
            orbit = {frequency * j % ticks for j in range(ticks)}
            order = ticks // gcd(ticks, frequency)
            assert len(orbit) == order
            assert (order == 1) == (frequency % ticks == 0)
            cases += 1
    print(f"cyclic summation by parts and character orders: {cases}")


def check_rate_powers():
    rate, split, saving = Fraction(2, 3), Fraction(1, 4), Fraction(1, 3)
    assert 1 - split - rate == Fraction(1, 12)
    assert 1 - rate == saving
    assert 2 * split < 1
    # Alternating-series lower bounds give the nonvanishing test at t=1.
    j0 = 1 - Fraction(1, 4)
    j1 = Fraction(1, 2) - Fraction(1, 16)
    assert j0**2 + j1**2 == Fraction(193, 256) > Fraction(2, 3)
    print("rate powers, fixed-deadline weight and Hankel nonvanishing inequalities")


# One cone mode and charge box for the affine oscillator spot check.
SPOT_RADIUS = 64
ANCHOR = 1
AFFINE_LABEL = 1.5
MODE = (1, 3, 0)
TRANSVERSE_SQUARED = MODE[1]**2 + MODE[2]**2


def atan_bounds(inverse):
    # The even partial sum of the alternating arctan series is a lower bound.
    terms = 72
    partial = sum(
        (Fraction((-1)**k, (2*k + 1)*inverse**(2*k + 1)) for k in range(terms)),
        Fraction(),
    )
    return partial, partial + Fraction(1, (2*terms + 1)*inverse**(2*terms + 1))


def pi_bounds():
    a_lo, a_hi = atan_bounds(5)
    b_lo, b_hi = atan_bounds(239)
    return 16*a_lo - 4*b_hi, 16*a_hi - 4*b_lo


def phase_bounds(p):
    """Outward bounds on Theta for the dyadic charges in this fixture."""
    def evaluate(upper):
        rounding = ROUND_CEILING if upper else ROUND_FLOOR
        reverse = ROUND_FLOOR if upper else ROUND_CEILING
        with localcontext(prec=80, rounding=rounding) as ctx:
            ell = p / SPOT_RADIUS
            nu = 1 - 3*ell / 2
            assert Fraction(ell) == Fraction(p) / SPOT_RADIUS
            assert Fraction(nu) == 1 - 3*Fraction(ell) / 2
            # Reverse bounds on terms that enter with a minus sign.
            # Decimal sqrt, ln and exp round to nearest. One adjacent value
            # in the required direction encloses each rounded result.
            with localcontext(rounding=reverse) as negated:
                metric = 1 + 3*nu*nu
                outward = negated.next_minus if upper else negated.next_plus
                root = outward(metric.sqrt())
                log_base = outward(((1 + root) / 2).ln())
                exponent_magnitude = 2*nu*log_base
                # 3 log(2/3) - log(R) = -log(27 R / 8).
                penalty = 4*outward((Decimal(27*SPOT_RADIUS) / 8).ln()) / 9
            power = (-exponent_magnitude).exp()
            power = ctx.next_plus(power) if upper else ctx.next_minus(power)
            return Fraction(2*(nu*power/ell - penalty))

    return evaluate(False), evaluate(True)


def inverse_bracket(turns, pi_enclosure):
    pi_lo, pi_hi = pi_enclosure

    def relation(p):
        phase_lo, phase_hi = phase_bounds(p)
        if phase_lo > 2*pi_hi*turns:
            return 1
        if phase_hi < 2*pi_lo*turns:
            return -1
        raise AssertionError("Phase enclosure overlaps the target at a bisection boundary")

    with localcontext(prec=80):
        lo, hi = Decimal(1), Decimal(2)
        assert relation(lo) == 1 and relation(hi) == -1
        for _ in range(43):
            mid = (lo + hi) / 2
            if relation(mid) > 0:
                lo = mid
            else:
                hi = mid
    return Fraction(lo), Fraction(hi)


def params(p):
    """Clock and geometry constants of the fixed affine fixture."""
    ell = p / SPOT_RADIUS
    nu = 1 - 1.5*ell
    m = sqrt(1+3*nu**2)
    return ell, nu, m, (m-1)/(m+1)


def geometry(p, panels):
    """Invert the rescaled affine primitive after substituting v = w²."""
    ell, nu, m, z1 = params(p)
    lam = nu * ((m+1)/2)**(-2*nu)
    s_c = log(ell/(SPOT_RADIUS*lam)) / ell

    def metric(s):
        return sqrt(1 + 3*nu**2*exp(2*s/3))

    m_c = metric(s_c)

    def density_after_substitution(w):
        if w == 0:
            return 0.0
        v = w*w
        m_x = metric(s_c+log(v))
        f = ((1+m_x)/2)**nu
        beta_ratio = v**nu*((1+m_c)/(1+m_x))**(3*nu)
        return 2*w*v**(1-ell)/m_x/f**2/hypot(1, beta_ratio)

    def primitive(v):
        step = sqrt(v)/panels
        return step/3 * (
            density_after_substitution(panels*step)
            + sum((4 if j % 2 else 2)*density_after_substitution(j*step)
                  for j in range(1, panels))
        )

    reference = primitive(1)
    target = AFFINE_LABEL * reference
    lo, hi = 1.0, 3.0
    assert primitive(lo) < target < primitive(hi)
    for _ in range(42):
        mid = (lo+hi)/2
        if primitive(mid) < target:
            lo = mid
        else:
            hi = mid
    v = (lo+hi)/2
    s_a = s_c + log(v)
    m_a = metric(s_a)
    z_a = 3*nu**2*exp(2*s_a/3)/(m_a+1)**2
    time = s_a+3*log((1-z_a)/(1-z1))
    ray_slope = v**nu*((1+m_c)/(1+m_a))**(3*nu)
    return v, time, ell*log(v), atan(ray_slope), primitive(v)/reference


def coefficients(p, time):
    """Frequency and charge derivatives at fixed T, plus the Q time derivative."""
    ell, nu, m, z1 = params(p)
    nu_p = -1.5/SPOT_RADIUS
    z1_p = 2*z1*nu_p/(nu*m)
    z = z1*exp(2*time/3)
    prefactor = nu**2*((1-z1)/(1-z))**4
    log_prefactor_p = 2*nu_p/nu + 4*z1_p*(-1/(1-z1) + exp(2*time/3)/(1-z))
    q = prefactor*exp(2*ell*time)
    transverse = prefactor*exp((2-ell)*time)
    omega2 = MODE[0]**2*q + TRANSVERSE_SQUARED*transverse
    q_log_p = log_prefactor_p + 2*time/SPOT_RADIUS
    transverse_log_p = log_prefactor_p - time/SPOT_RADIUS
    omega2_p = MODE[0]**2*q*q_log_p + TRANSVERSE_SQUARED*transverse*transverse_log_p
    q_log_t = 2*ell + 8*z/(3*(1-z))
    return omega2, omega2_p, q, q_log_p, q_log_t


def oscillator(p, time, maximum_step):
    """Advance the current-one state and its fixed-T charge tangent by RK4."""
    _, nu, _, _ = params(p)
    omega = sqrt(MODE[0]**2+TRANSVERSE_SQUARED)*nu
    u = 1/sqrt(2*omega)
    velocity = -1j*omega*u
    log_omega_p = -1.5/(SPOT_RADIUS*nu)
    initial = (u, velocity, -log_omega_p*u/2, log_omega_p*velocity/2)

    def derivative(t, state):
        u, velocity, y, y_velocity = state
        omega2, omega2_p, *_ = coefficients(p, t)
        return velocity, -omega2*u, y_velocity, -omega2*y-omega2_p*u

    def shift(state, slope, factor):
        return tuple(x+factor*dx for x, dx in zip(state, slope))

    count = ceil(abs(time)/maximum_step)
    dt = time/count
    state = initial
    for i in range(count):
        t = i*dt
        k1 = derivative(t, state)
        k2 = derivative(t + dt/2, shift(state, k1, dt/2))
        k3 = derivative(t + dt/2, shift(state, k2, dt/2))
        k4 = derivative(t + dt, shift(state, k3, dt))
        state = tuple(x + dt*(a + 2*b + 2*c + d)/6
                      for x, a, b, c, d in zip(state, k1, k2, k3, k4))
    return state


def profile(argument):
    """Evaluate F and z F′ from the small-argument J₀ and Y₀ series."""
    gamma = 0.5772156649015328606065120900824024
    term, harmonic = 1.0, 0.0
    j0, j0_prime, correction, correction_prime = 1.0, 0.0, 0.0, 0.0
    for n in range(1, 12):
        term *= -(argument/2/n)**2
        harmonic += 1/n
        j0 += term
        j0_prime += 2*n*term/argument
        correction -= harmonic*term
        correction_prime -= 2*n*harmonic*term/argument
    scaled_log = log(argument/2)+gamma
    y0 = 2/pi*(scaled_log*j0+correction)
    y0_prime = 2/pi*(j0/argument+scaled_log*j0_prime+correction_prime)
    return (pi*argument/2)**2*(j0*j0+y0*y0+j0_prime*j0_prime+y0_prime*y0_prime), (
        (pi*argument)**2/2*(j0*j0+y0*y0)
    )

def affine_readout(p, dp, maximum_step, panels):
    """Compare the moving-event charge tangent to direct energy differences."""
    v, time, log_b, ray_angle, ratio = geometry(p, panels)
    plus = geometry(p + dp, panels)
    minus = geometry(p - dp, panels)
    time_p = (plus[1] - minus[1]) / (2*dp)
    log_b_p = (plus[2] - minus[2]) / (2*dp)
    ell = p / SPOT_RADIUS
    h_squared = MODE[0]**2
    u, velocity, tangent, tangent_velocity = oscillator(p, time, maximum_step)
    omega2, _, q, q_log_p, q_log_t = coefficients(p, time)
    energy = pi/ell * (abs(velocity)**2 + h_squared*q*abs(u)**2)
    _, profile_log_derivative = profile(MODE[0]/SPOT_RADIUS * exp(log_b))

    prefactor = -energy / p
    fixed_state = 2*pi/ell * (
        velocity.conjugate()*tangent_velocity + h_squared*q*u.conjugate()*tangent
    ).real
    moving_kinetic = -2*pi/ell * time_p * (velocity.conjugate()*omega2*u).real
    moving_longitudinal = 2*pi/ell * time_p * h_squared*q * (u.conjugate()*velocity).real
    fixed_potential = pi/ell * h_squared*q*abs(u)**2 * q_log_p
    moving_potential = pi/ell * h_squared*q*abs(u)**2 * time_p*q_log_t
    centering = -profile_log_derivative * log_b_p
    pieces = (prefactor, fixed_state, moving_kinetic, moving_longitudinal,
              fixed_potential, moving_potential, centering)
    raw_p = fsum(pieces[:-1])

    def direct(charge, event):
        _, event_time, event_log_b, _, _ = event
        state, speed, *_ = oscillator(charge, event_time, maximum_step)
        longitudinal = coefficients(charge, event_time)[2]
        raw = pi*SPOT_RADIUS/charge * (abs(speed)**2 + h_squared*longitudinal*abs(state)**2)
        center, _ = profile(MODE[0]/SPOT_RADIUS * exp(event_log_b))
        return raw, raw - center

    differences = tuple(
        (a - b) / (2*dp) for a, b in zip(direct(p + dp, plus), direct(p - dp, minus))
    )
    assert abs(-2*(u.conjugate()*velocity).imag - 1) < 1e-6
    assert abs(ratio - AFFINE_LABEL) < 1e-10
    event = (v, time, log_b, time_p, log_b_p)
    return (raw_p, raw_p + centering), differences, pieces, event, ray_angle


def check_affine_spot():
    h, m, k = MODE
    assert h >= 1 and m >= 1 and 0 <= k < m and TRANSVERSE_SQUARED >= 9*h*h
    assert h*h + TRANSVERSE_SQUARED < SPOT_RADIUS**2
    ticks = ticks_from_squared_radius(SPOT_RADIUS**2)
    denominator = dyadic_denominator(SPOT_RADIUS)
    assert (ticks, denominator) == (60, 524288)

    pi_lo, pi_hi = pi_bounds()

    def turns_at(p):
        lo, hi = phase_bounds(Decimal(p))
        assert 0 < lo <= hi
        return lo/(2*pi_hi), hi/(2*pi_lo)

    lower = turns_at(2)
    upper = turns_at(1)
    anchor = turns_at(ANCHOR)
    # Check eligibility with inward bounds and maximality with outward bounds.
    first, terminal = eligible_windings(lower[1], upper[0], *anchor)
    _, possible_last = eligible_windings(lower[0], upper[1], anchor[1], anchor[0])
    assert first <= terminal == possible_last == 7
    exact_turns = [Fraction(j, ticks) for j in range(ticks + 1)]
    rounded_turns = [rounded_phase_turn(j, ticks, denominator) for j in range(ticks)]
    exact = [inverse_bracket(terminal + turn, (pi_lo, pi_hi)) for turn in exact_turns]
    rounded = [inverse_bracket(terminal + turn, (pi_lo, pi_hi)) for turn in rounded_turns]
    assert exact[0] == rounded[0]
    for brackets in (exact, rounded + [exact[-1]]):
        assert all(a[0] > b[1] for a, b in zip(brackets, brackets[1:]))

    # With m = sqrt(1+3*nu²), d_nu log(lambda) is
    # 1/nu - 2 log((1+m)/2) - 2(m-1)/m. On [1,2], nu >= 61/64
    # and m <= 2, giving |d_p log(lambda)| < 5/R.
    # Thus Theta decreases, and |Theta'| < 2 R (1+5/R) < 160.
    eta = max(hi - lo for lo, hi in exact + rounded)
    slope_bound = 160
    assert eta < Fraction(12, 10**14)
    assert all(abs(actual - target) <= Fraction(1, 2*denominator)
               for actual, target in zip(rounded_turns, exact_turns))
    assert slope_bound*eta < pi_lo/denominator

    node = 17
    sample_lo, sample_hi = rounded[node]
    sample = float((sample_lo + sample_hi) / 2)
    assert sample_lo <= Fraction(sample) <= sample_hi
    target = terminal + exact_turns[node]
    phase_lo, phase_hi = phase_bounds(Decimal.from_float(sample))
    residual_lo = phase_lo - 2*pi_hi*target
    residual_hi = phase_hi - 2*pi_lo*target
    angle_error = max(abs(residual_lo), abs(residual_hi))
    assert angle_error <= pi_hi/denominator + slope_bound*eta < 2*pi_lo/denominator

    theta = 2*pi*float(exact_turns[node])
    weight = complex(cos(theta), -sin(theta))
    ell, nu, _, z1 = params(sample)
    alpha = 1.5*ell
    carrier = 3*nu*(1 - z1)**2 * fsum(
        (n + 1)*z1**n/(n + alpha) for n in range(81)
    )
    carrier_gap = carrier - float((phase_lo + phase_hi) / 2)
    assert abs(carrier_gap) > 1e-3

    coarse, *_ = affine_readout(sample, 2e-5, 0.04, 96)
    fine, differences, pieces, event, ray_angle = affine_readout(sample, 1e-5, 0.02, 192)
    tangent_gap = max(abs(a - b) for a, b in zip(fine, differences))
    resolution_drift = max(abs(a - b) for a, b in zip(coarse, fine))
    assert tangent_gap < 3e-4 and resolution_drift < 3e-4
    assert abs(pieces[-1]) > 1e-5
    assert abs(pieces[-2]) > 1e-4 and abs(pieces[-3]) > 1e-4
    assert abs(pieces[2]) > 1e-4 and abs(pieces[3]) > 1e-4
    assert abs((differences[1] - differences[0]) - pieces[-1]) < 3e-7

    # Round the displayed upper bound upward to a whole femtoradian.
    shown_bound = Decimal(ceil(angle_error * 10**15)).scaleb(-15)
    print("finite affine fixture R=64, p0=1, zeta=3/2, mode=(1,3,0), K=60, B=524288")
    print("phase image endpoints in turns",
          *(f"{float(sum(bounds)/2):.12f}" for bounds in (lower, upper)))
    print(f"last anchor-eligible full turn N={terminal}, 61 exact and 60 rounded inverses, "
          f"maximum bracket width {float(eta):.6g}")
    print("first, final sampled and excluded endpoint charges (exact phase)",
          *(f"{float(sum(exact[j])/2):.12f}" for j in (0, ticks - 1, ticks)))
    print(f"final sampled charge (rounded phase) {float(sum(rounded[-1])/2):.12f}")
    print(f"node {node} p={sample:.12f}, theta={theta:.12f} rad, "
          f"weight={weight:.12f}, phase residual <= {shown_bound:.9E} rad")
    print(f"node {node} ray angle={ray_angle:.12g} rad, Lambda - Theta={carrier_gap:.12g} rad")
    print("numerical affine event v, T_a, log(b), T_a,p, log(b)_p",
          *(f"{value:.12g}" for value in event))
    print("per-mode derivative pieces in order: prefactor, fixed-time state, "
          "moving kinetic, moving longitudinal, fixed and moving potential, centering")
    print(*(f"{value:.12g}" for value in pieces))
    print("per-mode raw and centered charge derivatives via tangent",
          *(f"{value:.12g}" for value in fine))
    print("per-mode raw and centered charge derivatives via differences",
          *(f"{value:.12g}" for value in differences))
    print(f"numerical diagnostics: maximum tangent gap {tangent_gap:.6g}, "
          f"coarse-to-fine drift {resolution_drift:.6g}")


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    continuous = Path(__file__).resolve().with_name(CONTINUOUS_CHECKER)
    if sha256(continuous.read_bytes()).hexdigest() != CONTINUOUS_SHA256:
        raise SystemExit("Continuous checker differs from the pinned #3349 source.")
    run_path(str(continuous), run_name="__main__")
    check_caps_and_aliases()
    check_tick_count_and_witness()
    check_cyclic_identity()
    check_rate_powers()
    check_squared_radius_rounding()
    check_winding_and_phase_rounding()
    check_affine_spot()


if __name__ == "__main__":
    main()
