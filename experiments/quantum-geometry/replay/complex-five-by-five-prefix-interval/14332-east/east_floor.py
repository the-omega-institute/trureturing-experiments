"""Latitude floors on the closed eastern panels of the 14.332 trial."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

from core_floor import A, B, G, H, S, ZERO, ONE, SCALE, hi, lo, rho, tile, floor

TRIAL = F(3583, 250)
EAST = (F(89, 250), F(77, 200), F(1, 125), F(7, 20), F(49, 100))
PIVOT = F(1, 2000)
D = F(1, 20)
C_PRE = S * (2 + 1 / (9 * (3 + F(9, 20))))
N = F(1, 8) + 2 * S
N_PLUS = F(25, 8) * F(99, 100) * S
D0 = 3 + F(7, 40) + B / F(21, 20)
A2 = G / F(21, 20)
EXTRA = (1 + (2 - D) * S) / 5


def box_guards(box, band):
    yl, yu, fl, fu, ql, qu = box
    lower, upper = band
    if fl < 0:
        raise ValueError("f is a squared singular value and must be nonnegative")
    ymin, ymax, fmax, qmin, qmax = EAST
    assert ymin <= yl <= yu <= ymax and 0 <= fl <= fu <= fmax
    assert qmin <= ql <= qu <= qmax < 1 - fu
    assert 0 <= lower <= upper <= F(21, 2000)
    wl = H-yu-fu
    rhi = H-yl-fl+2*upper
    assert fu < min(S, wl) and S+rhi < 1 and 1-upper > max(S, rhi)
    assert 2*upper < yl and upper < D and 5*upper/4 < F(51, 1000)
    assert D0-A2*yu**2 > 0 and (1+4*fu)/9 <= 1
    low, high = F(2097, 10000), F(3727, 10000)
    moving = ((1-A-yu)/2, (1-A-yl)/2)
    assert low <= moving[0] <= moving[1] <= high
    for a, b in ((low, low), (high, high), moving, (S, S)):
        assert 0 < a <= b < F(1, 2)
        assert min(1-A-A/a, 1-A*(1/a-1), 1-A-yu-b) > 0


def trace_lower(box):
    return (1-A-box[1]-box[3]-box[5])/2


def mixed_credit(box, upper, t, refined, *, lo=lo, hi=hi):
    """Use the best projection signal and pay one RMS remainder (R272/R274)."""
    yl, yu, fl, fu, ql, qu = box
    zhi, spread_hi = 2*upper, 5*upper/4
    sigma = hi(F(15, 16)*(2*yu-zhi)*zhi)
    m = TRIAL/5
    kernel_lo = m+(yl-zhi)/4-sigma/3
    kernel_hi = m+zhi+yu/4+sigma/3
    axis_hi = kernel_hi+2*sigma/3
    shift_lo, shift_hi = t['bl']-ql, t['bu']-qu
    cap_lo, cap_hi = 1-t['bu'], 1-t['bl']
    spectral_gap = min(S, t['wl'])-fu
    assert spectral_gap > 0 and 0 < cap_lo <= cap_hi
    spread_debit = F(2, 5)*spread_hi/yl
    kernel_mass = 2*(m-1-yu-fu+shift_lo)-spread_debit
    axis_trace = m+2-F(5, 4)*yu-sigma-spread_debit-2*shift_hi
    side_trace = m+zhi+hi(yu**2+F(4, 5)*spread_hi)-fl-ql
    trace_k, trace_e = t['trace_cap'], t['trace_cap']+t['shift']
    assert kernel_lo > 2 and t['weight'] > 0 and 0 <= trace_k <= trace_e

    def evaluate(deficits):
        sum_lo, sum_hi = map(sum, zip(*deficits, strict=True))
        g_lo = tuple(max(ZERO, cap_lo-u) for _, u in deficits)
        g_hi = tuple(cap_hi-l for l, _ in deficits)
        mass_lo = max(ZERO, 2*cap_lo-sum_hi)
        if refined:
            ratios = tuple(g/(qu+g) for g in g_lo)
            assert all(g <= ratio <= 1 for g, ratio in zip(g_lo, ratios, strict=True))
            loss = spectral_gap*sum(ratios)
            spectral_debit = F(3, 4)*zhi
        else:
            loss = spectral_gap*mass_lo
            spectral_debit = zhi
        east = (axis_trace-spectral_debit-sum_hi+2*fl+loss)/3
        tau_u, tau_v = (min(F(3), side_trace-g) for g in g_lo)
        sin_u, sin_v = (hi(g/(ql+g)) for g in g_hi)
        signal = max(kernel_lo-2, kernel_lo-1-tau_u/3-sin_v, kernel_lo-1-tau_v/3-sin_u, east)
        kernel_norm = min(F(2), hi(kernel_hi-(kernel_mass+sum_lo)/3))
        axis_norm = min(F(2), hi(axis_hi-ql-mass_lo))
        debit = t['ku']*((2*t['inv']+trace_e)*kernel_norm+trace_k*axis_norm)
        return F(3, 4)*t['weight']*max(ZERO, lo(ql*signal)-debit)**2

    return evaluate


def retained_credit(box, t):
    """The twelve off-diagonal retained linear cofactor entries."""
    yl, yu, fl, fu, ql, _ = box
    assert 0 <= fl <= fu < t['rlo'] and fu+t['rhi'] < 1 and t['c'] > 0
    if fl == 0:
        return ZERO
    zhi = t['z'][1]
    spread = t['spread'][1]
    marginal = hi(yu**2+4*spread/5)
    two_dim = hi(F(3, 2)*yu**2+F(6, 5)*spread)
    off_diag = max(ZERO, 2*(3-A)+yl-zhi+2*fl+ql-2*marginal-(2-S-t['wl']))
    low_side = max(ZERO, 2*(3-A)-two_dim-4)
    low_square = max(S, t['rhi'])
    return t['weight']*fl*(off_diag+2*(1/low_square-1)*low_side)/4


def signed_evaluator(box, band, *, refined):
    box_guards(box, band)
    lower, upper = band
    t = tile(box, upper, domain=EAST)
    mixed = mixed_credit(box, upper, t, refined)
    first = retained_credit(box, t) if refined else ZERO

    def evaluate(ordered):
        physical = tuple(((1-t['bu'])*l, (1-t['bl'])*u) for l, u in ordered)
        signed = floor(box, ordered, upper, slack_lower=lower, domain=EAST)
        return signed+mixed(physical)+first

    return ONE, evaluate


@lru_cache(maxsize=8192)
def tiny_lo(x):
    assert x >= 0
    return F(isqrt(x.numerator*SCALE**2//x.denominator), SCALE)


def tiny_hi(x):
    lower = tiny_lo(x)
    return lower if lower**2 == x else lower+F(1, SCALE)


def tiny_scalar(yl, yu, fl, fu):
    """The lower-w scalar branch and the published quadratic support bound."""
    assert H-yl-fl < S and F(9, 4)*fu < N_PLUS-N
    denominator = lambda y: D0-A2*y**2
    # The cleared numerator has second derivative at least five.
    curvature = (
        2*G*denominator(yu)
        -4*A2*yu*max(0, 2*G*yu-2*S)
        -2*A2*max(0, G*yu**2+2*(S+F(1, 10))*(H-yl)-B)
    )
    assert curvature > 5
    anchor = (yl+yu)/2
    bounds = []
    for f in {fl, fu}:
        w = H-anchor-f
        scalar = G*anchor**2+2*S*(H-anchor)-B+2*f*w
        scalar_derivative = 2*G*anchor-2*(S+f)
        reciprocal = S*(H-anchor)/5+EXTRA*f*w+S*w+w*(w+S)/2
        reciprocal_derivative = -S/5-EXTRA*f-S-w-S/2
        value = denominator(anchor)*scalar+F(5, 9)*reciprocal
        derivative = denominator(anchor)*scalar_derivative-2*A2*anchor*scalar+F(5, 9)*reciprocal_derivative
        step = max(yl-anchor, min(yu-anchor, -derivative/5))
        bounds.append(value+derivative*step+F(5, 2)*step**2)
    bound = min(bounds)
    return bound/denominator(yl if bound >= 0 else yu)


def tiny_slack_coefficients(box, rhi):
    """Central scalar slab coefficients specialized to the tiny East domain."""
    yl, yu, fl, fu, ql, qu = box
    wl = H-yu-fu
    t = F(1, 8)+S+H-yl+F(5, 4)*fu
    retained = N_PLUS*max(1, wl/S)
    surplus = retained/t-1
    m = min(S, wl)
    assert surplus > 0 and m > S*D and N+9*fu/4+D < N_PLUS
    delta_debit = S/2+99*9*S*fu/(32*(1-D))+(S*surplus+15*m*retained/(16*t**2))*qu/2
    z_debit = m*retained*qu/(2*t**2)
    return (
        tiny_scalar(yl, yu, fl, fu)+rho(yl)*m*surplus*ql/2,
        2*(1-rhi+fl-D)-rho(yu)*delta_debit,
        2*(S+fl)+rho(yl)*(S/5+EXTRA*fl)-rho(yu)*z_debit,
        F(5, 6)-rho(yu)*S/(5*yl),
    )


def quadratic_min(c, d, xmax):
    assert c > 0 and d >= 0 and xmax >= 0
    x = min(d/(2*c), xmax)
    return c*x*x-d*x


def joint_allocation(channel, minimum, rate, debit, weight, slope):
    difference = weight*rate-slope
    turning = rate*(weight*debit)**2
    if slope == 0:
        return weight*max(0, tiny_lo(rate*minimum)-debit)**2
    if difference <= 0 or channel*difference**2 <= turning:
        return weight*max(0, tiny_lo(rate*channel)-debit)**2
    if minimum*difference**2 >= turning:
        return weight*max(0, tiny_lo(rate*minimum)-debit)**2+slope*(channel-minimum)
    return slope*(channel-weight*debit**2/difference)


def tiny_evaluator(box, band):
    """R268's cofactor floor over physical deficits, with optional R272 credit."""
    box_guards(box, band)
    yl, yu, fl, fu, ql, qu = box
    lower, upper = band
    assert F(12, 25) <= ql and 0 <= lower <= upper <= PIVOT
    # Dropping the lower slack endpoint preserves the bound on the whole cap.
    cap_lo, cap_hi = 1-qu/(1-fu), 1-ql/(1-fl)
    shift_lo, shift_hi = fl*ql/(1-fl), fu*qu/(1-fu)
    wl, wu = H-yu-fu, H-yl-fl
    rhi = min(F(13, 25), (B-G*yl**2)/C_PRE)
    weight = rho(yl)
    zero_x = 2-A-yu-fu
    trace_drop = F(2, 5)/yl*5*upper/4
    inv = tiny_hi(1/min(S, wl))
    k = tiny_hi(fu)
    trace_discrepancy = tiny_hi((1-wl)/wl)/S
    trace_const = trace_discrepancy*max(abs(S-wl), abs(S-wu))
    trace_delta = tiny_hi(F(2))*(1/S-1)
    trace_z = tiny_hi(5*yu/4)/S
    delta_root, z_root = tiny_hi(upper), tiny_hi(2*upper)
    trace_max = trace_const+trace_delta*delta_root+trace_z*z_root+trace_discrepancy*2*upper
    sigma = tiny_hi(F(3, 5))
    theta_max = k*(inv+sigma*trace_max)
    assert theta_max <= 1
    base, cd, cz, cs = tiny_slack_coefficients(box, rhi)
    assert min(cd, cz, cs) > 0
    endpoint_weight = weight*min(S*(1-D-rhi), (1-S)*wl)
    assert endpoint_weight > 0
    # Trace gain for negative t uses an upper bound for the mass multiplier.
    gain = endpoint_weight*max(0, ql+A+yl+fl-1)/2
    assert 1/(2*(1+tiny_lo(1-D))) <= F(13, 50)
    endpoint_base = endpoint_weight*tiny_lo(fl)
    endpoint_root = endpoint_weight*tiny_hi(F(13, 25)*(1-fl))
    endpoint_delta = endpoint_base*F(13, 50)
    low_max = max(S, wu+2*upper)
    eta = F(1, 10)
    assert 2+S+wu+2*upper+fu <= 3
    assert 2*eta*low_max+eta**2 >= F(5, 81)
    c = 1-low_max-eta
    assert 0 < c < 1
    normalization = 1+5*upper**2/3
    kernel_weight = 3*weight*S*wl/normalization
    bottom_weight = weight*S*wl/(2*normalization)
    axis_shift = k*tiny_hi(qu)/S
    axis_debit = k*(trace_max-trace_const)
    mixed = None
    if trace_lower(box) > 0:
        mixed = mixed_credit(box, upper, tile(box, upper, domain=EAST), refined=False)

    def evaluate(ordered):
        (al, au), (bl, bu) = ordered
        assert 0 <= al <= au <= cap_hi and 0 <= bl <= bu <= cap_hi
        trace_u = min(F(2), zero_x+shift_lo+al)
        trace_v = min(F(2), zero_x+shift_lo+bl)
        trace_min = min(trace_u, trace_v)-trace_drop
        assert trace_min >= 1
        moment = (trace_u*trace_v+(trace_u-1)*(trace_v-1))/12
        complement = moment+1-(trace_u+trace_v)/3
        assert complement > 0 and theta_max**2*moment <= complement
        comp_u, comp_v = 3-trace_u, 3-trace_v
        small, large = sorted((comp_u, comp_v))
        overlap = (comp_u-1)*(comp_v-1)
        third = (12*complement+large+(small+2)*(2*overlap+F(1, 8)))/60
        small_full, large_full = small+trace_drop, large+trace_drop
        overlap_full = (small_full-1)*(large_full-1)
        third_slope = (1+2*(small_full+2))/5
        ratio_c = tiny_hi(max(1, moment/complement))
        ratio_3 = tiny_hi(max(third_slope, third_slope**2*moment/third))
        assert k*(inv*ratio_c+trace_max*ratio_3) <= 1
        third_lip = (
            2*(small_full+large_full-1)+1+2*overlap_full+F(1, 8)
            +2*(small_full+2)*(small_full+large_full-2)
        )/(120*tiny_lo(third))
        kernel = max(0, tiny_lo(moment)-k*(inv*tiny_hi(complement)+trace_const*tiny_hi(third)))
        trace_root = tiny_hi(third)+trace_drop*third_lip
        spread_lip = F(5, 12)*(1+k*inv)+k*trace_const*third_lip

        axis_u_lo, axis_v_lo = max(0, cap_lo-au), max(0, cap_lo-bu)
        axis_u_hi, axis_v_hi = cap_hi-al, cap_hi-bl
        disk_radius = tiny_hi((au+shift_hi)*(bu+shift_hi))
        disk = max(0, tiny_lo(axis_u_lo*axis_v_lo)-tiny_hi(qu*(au+shift_hi)*(bu+shift_hi)))/(1-ql)
        product_loss = tiny_hi((1-axis_u_lo)*(1-axis_v_lo))
        modulus = min(1, product_loss, (tiny_hi(qu*axis_u_hi*axis_v_hi)+disk_radius)/(1-qu))
        bottom = max(0, disk-k*(inv*product_loss+(trace_const+axis_shift)*modulus))
        kernel_tangent, bottom_tangent = 2*kernel_weight*kernel, 2*bottom_weight*bottom
        variable = k*(kernel_tangent*trace_root+bottom_tangent*modulus)
        root_d, root_z = variable*trace_delta, variable*trace_z
        d_credit, z_credit = cd-variable*trace_discrepancy, cz-variable*trace_discrepancy
        sp_credit = cs-kernel_tangent*F(2, 5)/yl*spread_lip
        assert min(d_credit-endpoint_delta, z_credit, sp_credit) > 0

        core = base+kernel_weight*kernel**2+bottom_weight*bottom**2
        z_floor = quadratic_min(z_credit, root_z, z_root)
        baseline = max(
            base+gain,
            core+gain+z_floor+quadratic_min(d_credit, root_d, delta_root),
            core+endpoint_base+z_floor+quadratic_min(d_credit-endpoint_delta, root_d+endpoint_root, delta_root),
        )
        if baseline > F(1, SCALE):
            return baseline+(mixed(ordered) if mixed is not None else ZERO)

        common = 3-trace_min
        same = (common**2+1+(common-1)**2)/12
        a_full, b_full = comp_u+trace_drop, comp_v+trace_drop
        complement_cap = (a_full*b_full+tiny_hi((1+(a_full-1)**2)*(1+(b_full-1)**2)))/12
        third_cap = complement_cap/5+(a_full+b_full+2)/60
        debit = min(theta_max*tiny_hi(same), k*(inv*tiny_hi(complement_cap)+trace_max*tiny_hi(third_cap)))
        bottom_min = max(0, bottom-axis_debit*modulus)
        axial = bottom_weight*bottom_min**2
        kernel_surplus_weight = kernel_weight*c

        # The two per-channel reciprocal increments share no square terms.
        # A capacity-only bound applies also when a channel saturates.
        joint = ZERO
        for deficit_hi, mass_hi, other_trace in ((au, axis_u_hi, trace_v), (bu, axis_v_hi, trace_u)):
            channel = max(ZERO, zero_x-trace_drop+shift_lo-1-(1-cap_lo)*deficit_hi/cap_lo)
            if channel == 0:
                continue
            rate = (other_trace-trace_drop)/12
            minimum = max(ZERO, channel-mass_hi/cap_lo)
            best = joint_allocation(channel, minimum, rate, debit, kernel_surplus_weight, ZERO)
            if mass_hi > 0 and axial > 0:
                for center in (ZERO, F(1, 16), F(1, 8), F(1, 4)):
                    slope = axial*c*cap_lo/(mass_hi*(1-center)**2)
                    offset = -axial*center**2/(1-center)**2
                    best = max(best, offset+joint_allocation(channel, minimum, rate, debit, kernel_surplus_weight, slope))
            joint += best
        return baseline+joint+(mixed(ordered) if mixed is not None else ZERO)

    return cap_hi, evaluate
