"""Exact lower-tail comparisons at trial 14.29."""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from math import isqrt
import ast
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Replay requires assertions.")

TRIAL = Q(1429, 100)
A = 3 - TRIAL / 5
MARGIN = Q(1, 100000)
SCALE, GRID, OFFSET = 10**12, 10000, Q(1, 10000)
TRACE_CUT = Q(39, 100)
ALPHA, GAMMA, OMEGA = Q(5, 2), Q(125, 16), Q(2125, 64)
HALF, EDGE, CUT = Q(1, 2), Q(249, 1000), Q(1, 50)
BRANCHES = ("R >= u", "R <= u")
BASE_PRICES = tuple(map(Q, "3 7/2 29/8 15/4 13/4 27/8 4 5 9/2 11/4 5/2 2".split()))
NEW_PRICES = tuple(map(Q, "115/32 51/16 57/16 25/8 13/4".split()))
SHARP_PRICES = NEW_PRICES + tuple(price for price in BASE_PRICES if price not in NEW_PRICES)



# Published 14.30 dependency closure

CANONICAL_SOURCES = {
    'verify_full_spread.py': (
        '131811a02dd8b14839973dd8b1d7a6d1d7856f2a9380add61a3482737f611967',
        (
            'root_floor',
            'root_ceiling',
            'extreme',
            'minimum',
            'split',
            'closed_partition',
            'reciprocal_value',
            'phase_with_ratio',
            'budget',
        ),
    ),
    'full-spread-1432/replay_1432.py': (
        '268980f0458cf66cee7c1cc1609788c76492a49258a5382a97724a7a6a6bf899',
        (
            'grid_floor',
            'signed_pair',
        ),
    ),
    'full-spread-1431/west.py': (
        '63975d94c71d16fe45a89296e1a0617c537bf70a7b30f82af05a8656a67c5547',
        (
            'verify_moments',
        ),
    ),
    'full-spread-1430/low_comparisons.py': (
        'a63743adc07fdbd89c2e2f719e7acaeb1f97f571c867cf737642fa1589362785',
        (
            'perpendicular_first_order_gap',
            'perpendicular_restart_gap',
            'enhanced_gap',
            'scaled_completion_floor',
            'witness_cubic',
            'verify_mixed_weights',
            'verify_atom_moments',
        ),
    ),
}

def load_canonical_functions(root):
    for relative, (expected, names) in CANONICAL_SOURCES.items():
        path = root / relative
        raw = path.read_bytes()
        assert sha256(raw).hexdigest() == expected, relative
        module = ast.parse(raw, filename=str(path))
        methods = {node.name: node for node in module.body if isinstance(node, ast.FunctionDef)}
        selected = ast.Module([methods[name] for name in names], type_ignores=[])
        exec(compile(selected, str(path), "exec"), globals())


load_canonical_functions(Path(__file__).resolve().parent.parent)























def base_deficit(rho):
    return grid_floor((Q(".501")+Q(".117")*rho)*rho, 100000)-OFFSET


@lru_cache(maxsize=None)
def base_phase(rho):
    D = base_deficit(rho)
    assert 0 < D < Q(1, 5)
    for n in range(8, 61):
        if (2*n+1)*rho > 1:
            result = phase_with_ratio(rho, D, n)
            if result is not None:
                ceiling, tiles = result
                assert ceiling < 0
                return n, ceiling, tiles
    raise AssertionError(("phase", str(rho), str(D)))




















@lru_cache(maxsize=None)
def first_order_gap(*bounds):
    return (
        perpendicular_first_order_gap(*bounds)
        or perpendicular_restart_gap(*bounds, root_ceiling)
        or enhanced_gap(*bounds, root_ceiling)
    )


# R364 fixed edge and the R365 spectral dispatch.



def endpoint_reserves(edge, trace, k, budget):
    return tuple((2+k)*t*(trace-2-t)-budget for t in (edge, HALF))


@lru_cache(maxsize=8192)
def spectral_rank(trace, k, budget, side, lo, first_order):
    assert 0 < budget < HALF and k > 0
    if trace > 2 + 3*EDGE and min(endpoint_reserves(EDGE, trace, k, budget)) > 0:
        return 'fixed_endpoints', EDGE
    if trace <= Q(27,10):
        return None
    edge = min(Q(3,10), (trace-2)/3-MARGIN)
    assert 0 < edge <= Q(3,10) and trace > 2+3*edge
    if min(endpoint_reserves(edge, trace, k, budget)) > 0:
        return 'variable_endpoints', edge
    if first_order(trace, edge, HALF, k, budget, side, lo):
        return 'first_order_restart', edge
    return None


# R380 checks upward adjustments to the harmonic deficit at the same erasure.
@lru_cache(maxsize=None)
def sharp_phase_row(rho):
    original = base_deficit(rho)
    if rho >= Q(29, 100):
        for gain in (Q(1, 10000), Q(1, 20000), Q(1, 50000)):
            deficit = original + gain
            for ratio in (8, 9, 10, 11, 12):
                if (2*ratio+1)*rho > 1:
                    proof = phase_with_ratio(rho, deficit, ratio)
                    if proof is not None:
                        ceiling, tiles = proof
                        assert ceiling < 0 < tiles
                        return deficit, (ratio, ceiling, tiles)
    return original, None


def sharp_deficit(rho):
    return sharp_phase_row(rho)[0]


def sharp_phase(rho):
    return sharp_phase_row(rho)[1] or base_phase(rho)



# R370–R375 completion refinement and perpendicular witness floors.
CUTOFF = Q(1, 10)
STEPS = 160
EDGES = tuple(i * CUTOFF / STEPS for i in range(STEPS + 1))
STEP = Q(1, 25600)
CUTOFFS = tuple(Q(n,1000) for n in (1,2,3,4,5,6,8,10,12,16,20,30,40))



@lru_cache(maxsize=65536)
def coefficient(rho, price, right):
    p = 1 - right
    m = ALPHA*p**2/(p+3*ALPHA*right/GAMMA)
    q = OMEGA*p-price
    e = right*(1/p**2+Q(3,2)/p)
    v = max(Q(0), rho-2*right/p)
    assert m > 0 and q > 0
    return m*q*v*v/(q+m*e*e)


@lru_cache(12288)
def completion_coefficients(rho, price):
    values = []
    for right in EDGES[1:]:
        h = 1 - right
        m = ALPHA*h*h/(h + 3*ALPHA*right/GAMMA)
        q = OMEGA*h-price
        e = right*(1/h**2 + Q(3,2)/h)
        v = max(Q(0),rho-2*right/h)
        assert m > 0 and q > 0
        values.append(m*q*v*v/(q+m*e*e))
    tail = [(price*CUTOFF, None)]
    for i in range(STEPS-1,-1,-1):
        tail.append(min((price*EDGES[i]+values[i],(EDGES[i],EDGES[i+1])), tail[-1], key=lambda t: t[0]))
    return values, tuple(reversed(tail))


def coarse_completion(rho, price, lower):
    if lower >= CUTOFF:
        return price*lower,None
    index = bisect_right(EDGES, lower)-1
    values, tail = completion_coefficients(rho,price)
    partial = price*lower+values[index],(lower,EDGES[index+1])
    return min(partial,tail[index+1],key=lambda row:row[0])


@lru_cache(maxsize=32768)
def completion(rho, price, lower):
    if lower >= CUTOFF:
        return price*lower, None
    coarse, _ = completion_coefficients(rho, price)
    start = bisect_right(EDGES, lower)-1
    best = price*CUTOFF, None
    # The tail and processed intervals store certified lower bounds. An
    # interval with a lower bound above their minimum can be dropped.
    tiles = sorted((price*max(lower, EDGES[i])+coarse[i],
                    max(lower, EDGES[i]), EDGES[i+1])
                   for i in range(start, STEPS))
    for floor, a, h in tiles:
        if floor >= best[0]:
            break
        pending = [(floor, a, h)]
        while pending:
            floor, a, h = pending.pop()
            if floor >= best[0]:
                continue
            if h-a <= STEP:
                best = floor, (a,h)
                continue
            mid = (a+h)/2
            pending.append((price*mid+coefficient(rho, price, h), mid, h))
            pending.append((price*a+coefficient(rho, price, mid), a, mid))
    assert best[0] >= coarse_completion(rho, price, lower)[0]
    return best


def witness(f_lower, top, hi, deficit, edge, price, root_up):
    if not f_lower:
        return Q(0)
    overlap = root_up(Q(5,8)*top*(2*hi-top))
    best = Q(0)
    for d1 in (Q(1,4),Q(3,10),Q(2,5)):
        assert deficit < d1
        r = OMEGA*(1-d1)-price
        c = GAMMA*(1-d1)
        assert r > 0 and price < OMEGA*edge
        loss = root_up(d1**3/(1-d1))
        for b0 in (Q(1,100),Q(1,25),Q(1,10)):
            eta2 = min((root_up(b0*f_lower)+overlap+loss)**2,3*d1/(1-d1))
            best = max(best,min(price*(d1-deficit),r*b0,r*c*f_lower/(r+c*eta2)))
    return best


@lru_cache(65536)
def enhanced_witness(fl, top, hi, D, edge, price, root_up):
    old = witness(fl,top,hi,D,edge,price,root_up)
    if not fl or price != 3:
        return old
    assert 0 < price < OMEGA*edge and 0 < D < Q(1,5)
    overlap = root_up(Q(5,8)*top*(2*hi-top))
    end = Q(2,5)
    step = Q(1,160)
    best = price*(end-D)
    left = D
    while left < end:
        right = min(end,left+step)
        q = OMEGA*(1-right)-price
        c = GAMMA*(1-right)
        assert q > 0
        correction = root_up(right**3/(1-right))
        base = price*(left-D)
        if base >= best:
            break
        tile = max(min(q*b0,q*c*fl/(q+c*min(
                    (root_up(b0*fl)+overlap+correction)**2,3*right/(1-right))))
                   for b0 in (Q(1,1000),Q(1,500),Q(1,250),Q(1,125),Q(1,100),Q(1,50),Q(1,25)))
        best = min(best,base+tile)
        left = right
    return max(old,best)


@lru_cache(32768)
def tiled_witness(fl, hi, D, price, overlap, root_up):
    # Charge the cubic and fourth-minor coefficients on each deficit tile.
    tail = Q(2,5)
    best = price*(tail-D)
    left = D
    beta_data = [(beta,root_up(beta*fl)) for beta in CUTOFFS]
    while left < tail:
        base = price*(left-D)
        if base >= best:
            break
        right = min(tail,left+Q(1,320))
        q = OMEGA*(1-right)-price
        c = GAMMA*(1-right)
        assert q>0 and c>0
        eta = overlap + root_up(right**3/(1-right))
        eta_cap = 3*right/(1-right)
        # The first argument of the min strictly increases with beta
        # and the second weakly decreases. Only the two neighbors matter.
        tile = Q(0)
        for beta, amplitude in beta_data:
            x = q*beta
            y = q*c*fl/(q+c*min((amplitude+eta)**2,eta_cap))
            tile = max(tile,min(x,y))
            if x>=y:
                break
        best = min(best,base+tile)
        left = right
    return best


@lru_cache(32768)
def two_witness(fl, top, hi, D, edge, price, root_up):
    if not fl:
        return Q(0)
    assert price < OMEGA*edge and 0<D<Q(1,5)
    old = enhanced_witness(fl,top,hi,D,edge,price,root_up)
    overlap = root_up(Q(5,8)*top*(2*hi-top))
    kernel = max(old,tiled_witness(fl,hi,D,price,Q(0),root_up))
    other = max(old,tiled_witness(fl,hi,D,price,overlap,root_up))
    return (kernel+other)/2


def checked_root_floor(x):
    root = Q(isqrt((x * SCALE**2).numerator // (x * SCALE**2).denominator), SCALE)
    assert root**2 <= x < (root + Q(1, SCALE))**2
    return root


def affine_square_min(q, m, v, e):
    assert q > 0 and m > 0 and e > 0
    if v <= 0:
        return Q(0)
    if q >= 2 * m * e * v:
        return m * v**2
    return (q / e) * (v - q / (4 * m * e))


@lru_cache(32768)
def tangent_witness(fl, D, price, overlap, root_up):
    tail = Q(2, 5)
    best = price * (tail - D)
    left = D
    s = checked_root_floor(fl)
    assert s > 0
    while left < tail:
        base = price * (left - D)
        if base >= best:
            break
        right = min(tail, left + Q(1, 640))
        q = OMEGA * (1 - right) - price
        m = GAMMA * (1 - right)
        correction = right**3 / (1 - right)
        error = overlap + root_up(correction)
        assert q > 0 and m > 0 and error > 0 and (error - overlap)**2 >= correction
        beta = m * error * s / (q + m * error**2 + 2 * m * s**2)
        assert beta > 0
        v = s - error * beta / 2
        e = s + error / (2 * beta)
        floor = affine_square_min(q, m, v, e)
        best = min(best, base + floor)
        left = right
    return Q(best * SCALE // 1, SCALE)


@lru_cache(32768)
def witness_floor(fl, top, hi, D, edge, price, root_up):
    if not fl:
        return Q(0)
    old = two_witness(fl, top, hi, D, edge, price, root_up)
    overlap = root_up(Q(5, 8) * top * (2 * hi - top))
    assert 0 <= top <= 2 * hi and overlap**2 >= Q(5, 8) * top * (2 * hi - top)
    assert 0 < price < OMEGA * edge and 0 < D < Q(1, 5)
    base = enhanced_witness(fl, top, hi, D, edge, price, root_up)
    kernel = max(base, tangent_witness(fl, D, price, Q(0), root_up))
    other = max(base, tangent_witness(fl, D, price, overlap, root_up))
    return max(old, (kernel + other) / 2)


# Closed roots independently reconstructed by R368.


def roots(lo, hi, u):
    assert 0 < lo < hi < 4*A
    assert 0 < u < Q(1,2)
    count_reserves = 1-A-A/u, 1+A-A/u
    assert min(count_reserves) > 0
    scale = 10**12
    b = budget(lo)
    scaled = b*scale**2/6
    v = Q(isqrt(scaled.numerator//scaled.denominator)+1, scale)
    assert 0 < v < Q(1,4) and 6*v*v > b
    k = 1/(9*(3+2*v))
    p, j, g = (2+k)*u, 2+k*(1+2*u), 5*k*u
    sl, sh = 1-A-lo, 1-A-hi
    r, r_max = sh-u, b/p
    assert 0 < r <= r_max < 1
    f_cap = next(f for i in range(100,201) for f in (Q(i,1000),)
                 if 2*p*f+j*f*f > b+MARGIN)
    assert 0 < f_cap < min(u,r,Q(1,3))

    def minimum(rate, extra):
        vertex = min(hi,max(lo,Q(12,25)*(rate+extra)))
        return rate*(1-A-vertex-u)+extra*(1-A-vertex)-budget(vertex)

    large, small = p+g, p+g*(1+sh/(2*u))
    bounds = {
        'R >= u': (max(Q(0),2*u-sl), min(r_max-r,(MARGIN-minimum(large,g/2))/large)),
        'R <= u': (Q(0),min(u-r,r_max-r,(MARGIN-minimum(small,Q(0)))/small)),
    }
    return {name:(zl,zh,Q(0),f_cap) for name,(zl,zh) in bounds.items()}


# Marked, pair, cofactor and mixed comparisons from the effective 14.30 band,
# specialized with the R365 fixed guard and R370–R380 lower-tail changes.


def band(lo, hi, u, *, strengthened=False, sharpened=False, audit=None, accepted=None):
    deficit = sharp_deficit if sharpened else base_deficit
    prices = SHARP_PRICES if sharpened else BASE_PRICES
    assert 0 < lo <= hi < 4*A and 0 < u < Q(1, 2)
    counts = (1-A-A/u, 1+A-A/u)
    assert min(counts) > 0
    B = budget(lo)
    v = root_floor(B/6)+Q(1, SCALE)
    assert 0 < v < Q(1,4) and 6*v*v > B
    assert min(reciprocal_value(v, i) for i in range(6)) == 6*v*v
    k = 1/(9*(3+2*v))
    c0 = Q(2125,64)*k
    c_pair0 = Q(555,16)*k
    P, J, G = (2+k)*u, 2+k*(1+2*u), 5*k*u

    def s(y):
        return 1-A-y

    def r0(y):
        return s(y)-u

    bare = minimum(lambda y: P*r0(y)-budget(y), lo, hi)
    assert bare <= MARGIN
    r, Rmax = r0(hi), B/P
    coarse = next(Q(i, 1000) for i in range(100, 201)
                  if 2*P*Q(i,1000)+J*Q(i,1000)**2 > B+MARGIN)
    assert 0 < coarse < min(u,r,Q(1,3)) and r <= Rmax < 1
    assert 2*(u+2*coarse-1)+k*(coarse**2*(1+u)+2*u*coarse) < 0
    assert s(hi) > coarse
    top_cap = next(d for i in range(50, 101) for d in (Q(i,1000),)
                   if Rmax+2*d < 1 and P > 2*d and
                   minimum(lambda y: P*r0(y)+2*d*(1-r0(y)-d)-budget(y),lo,hi)>MARGIN)
    Xmax = Rmax+top_cap
    assert Rmax+2*top_cap < 1 and P > 2*top_cap
    assert Xmax+u < 2
    top_reserve = minimum(
        lambda y: P*r0(y)+2*top_cap*(1-r0(y)-top_cap)-budget(y), lo, hi)
    assert top_reserve > MARGIN
    young = Q(".65")
    cross_factor = Xmax/(u+Xmax)
    cross_penalty = G**2*cross_factor**2/young
    gamma = 1+coarse/3
    leverage = (2*G/3)*(1/max(u,Rmax)-1)
    assert leverage > 0
    debit = G*((s(lo)/2+coarse/6)/r+(1-r)*gamma)
    delta_credit = 2*(1-Xmax)-young-debit
    side_debit = G/(5*lo)
    assert delta_credit > 0 and side_debit < Q(5, 6)

    # For R >= u, retain the positive f-squared term with a directed R cap.
    large = P+G
    small = P+G*(1+s(hi)/(2*u))
    branches = [
        (large, J-G/(2*max(u,Rmax)),
         G*(Q(3,2)+s(lo)/(2*max(u,r)))+cross_penalty,
         MARGIN-minimum(lambda y: large*r0(y)+G*s(y)/2-budget(y), lo, hi),
         max(Q(0),u-r0(lo)), Rmax-r),
        (small, J-G/(2*u), G*(1+s(hi)/(2*u))+cross_penalty,
         MARGIN-minimum(lambda y: small*r0(y)-budget(y), lo, hi),
         Q(0), min(u-r,Rmax-r)),
    ]

    assert Q(4,5)**2+TRACE_CUT**2+(Q(4,5)+TRACE_CUT)**2/3 > Q(5,4)
    cut = min(Q(1,4), grid_floor((1-A-TRACE_CUT*hi)/3,1000)-Q(".001"))
    assert 0 < cut <= Q(1,4) and 3-A-TRACE_CUT*hi > 2+3*cut and B < Q(1,2)
    cut_reserve = min(minimum(lambda y: (2+k)*t*(1-A-t-TRACE_CUT*y)-budget(y),
                              lo, hi) for t in (cut, Q(1,2)))


    evaluated = {}

    def visit_branch(branch_index, branch_values):
        rate, curvature, penalty, slack, branch_lo, branch_hi = branch_values
        branch_name = ("R >= u", "R <= u")[branch_index]
        assert curvature > 0
        pack_slope = (J if rate == large else curvature)+leverage
        curvature += leverage
        # f times (pack_slope*(r+z) - penalty - curvature*f).
        def packing(f):
            return f*(pack_slope*r-penalty-curvature*f)

        assert packing(coarse) > 0
        branch_hi = min(branch_hi, slack/rate)
        assert 0 <= branch_lo <= branch_hi
        witness_guard = branch_hi < lo/5 and cut_reserve > 0
        def trace_floor(upper_z):
            if upper_z >= lo:
                return Q(0)
            return 3-A+(lo-upper_z)/4-root_ceiling(Q(15,16)*upper_z*(2*hi-upper_z))
        def local_guard(T_perp):
            return spectral_rank(T_perp, k, B, s(hi), lo, first_order_gap)
        def cubic_floor(f_lower, T_perp, pure_share, cubic_weight, top):
            # Lower bound for two witnesses using only pure cubic coefficients
            # and the allocated part of the pure fourth powers.
            w = 3-T_perp
            best = Q(0)
            for d0 in (Q(1,5),Q(3,10),Q(2,5)):
                q = 3*d0/(1-d0)
                if top <= lo:
                    witness_overlap = root_ceiling(Q(5,8)*top*(2*hi-top))
                    correction = root_ceiling(d0**3/(1-d0))
                    high = pure_share*min((1-d0)*(d0-w), Q(3,10)*(Q(7,10)-w), (Q(7,10)-w)/8)
                    joint = Q(0)
                    # Choose the first coefficient direction in the kernel of
                    # the overlap with the marked matrix. Restart in its
                    # coefficient orthogonal complement to choose the second.
                    for overlap in (Q(0), witness_overlap):
                        one = Q(0)
                        for beta in (Q(1,50), Q(1,20), Q(1,10), Q(1,4), Q(1,2)):
                            eta = root_ceiling(beta*f_lower)+overlap+correction
                            qb = min(q,eta**2)
                            low = (1-d0)*min(pure_share*beta,
                                cubic_weight*pure_share*f_lower/(pure_share+cubic_weight*qb))
                            one = max(one,min(low,high))
                        joint += one
                    best = max(best,joint)
                low = (1-d0)*cubic_weight*pure_share*f_lower/(pure_share+cubic_weight*q)
                high = pure_share*min((1-d0)*(d0-w), Q(3,10)*(Q(7,10)-w), (Q(7,10)-w)/8)
                best = max(best, 2*min(low,high))
            return best

        def cofactor(zl, zh, fl, fh, extra_side_debit=0, local_k=k):
            Wlo, Whi = r+zl-fh, min(Rmax,r0(lo)+zh)-fl
            if Wlo > Whi:
                return None
            x = 2-A-hi-fh
            assert 1 < x < 2 and Wlo > 0
            p_lo = u*Wlo
            signal = p_lo*(x*x+(x-1)**2)/20
            mu = 3+Q(3,4)*hi
            trace = 5+3*hi+2*fh
            g = Q(3,160)*(2+u+Whi+root_ceiling(2*(u+Whi+top_cap)))
            signal_amp = root_floor(signal)
            residual_amp = root_ceiling(g*fh*trace*(trace+mu))
            if signal_amp <= residual_amp:
                return Q(0)
            assert mu < trace
            debit = p_lo*(4*x-2)/(50*lo)+2*root_ceiling(signal)*root_ceiling(g*fh)*Q(6,5)/lo
            if side_debit+extra_side_debit+25*local_k*debit >= Q(5, 6):
                return Q(0)
            return 25*local_k*(signal_amp-residual_amp)**2

        def compare(zl, zh, fl, fh):
            if 2*fl > min(Rmax,r0(lo)+zh)+top_cap:
                return "empty", None, None, None
            # The secant lower bound uses z >= zl on the change in f.
            left = packing(fl)
            secant = pack_slope*(r+zl)-penalty-curvature*(fl+fh)
            left += min(Q(0),secant)*(fh-fl)
            z_rate = rate+pack_slope*fl
            delta_floor = max(Q(0),2*fl-r0(lo)-zh)
            Rl, Rh = r+zl, min(Rmax,r0(lo)+zh)
            if Rl > Rh:
                return "empty", None, None, None
            q_hi = max(u,Rh)
            Wlo = Rl-fh
            assert Wlo > 0 and q_hi < 1
            credit = delta_credit*delta_floor
            gain = Q(2,3)*fl
            cap_baseline = G*Wlo*(1/q_hi-1)*gain
            h = 1+(s(hi)-fh)/(2*q_hi)
            direct = P*Rl+J*min(fl*(Rl-fl),fh*(Rl-fh))+G*h*Wlo
            direct += credit+cap_baseline-cross_penalty*fh-B-MARGIN
            direct_rate = P+J*fl+G*h
            local_base = G*Wlo*(1/q_hi-1/max(u,Rmax))*gain
            left += credit+local_base-slack
            if direct > left+z_rate*zl:
                left, z_rate = direct-direct_rate*zl, direct_rate
            extra = Q(0)
            for t in (Q(1,40), Q(7,200), Q(1,20), Q(3,40), Q(1,10), Q(3,20), Q(1,4)):
                gain_lo = min(root_floor(f)-(1-f)*t/2-2*f/3 for f in (fl,fh))
                if gain_lo <= 0:
                    continue
                gain_hi = root_ceiling(fh)-(1-fh)*t/2-2*fl/3
                gamma_joint = root_ceiling(fh)/2+1/(4*t)
                debit_extra = G*(gain_hi/r+(1-r)*max(Q(0),gamma_joint-gamma))
                if debit_extra <= delta_credit:
                    extra = max(extra, G*Wlo*(1/q_hi-1)*gain_lo-debit_extra*delta_floor)
            left += extra
            # The packed marked cost spends part of the common Haar budget.
            R_lower = r+zl
            pack_floor = min(f*(R_lower-f) for f in (fl,fh))
            mark_floor = 2*u*R_lower + 2*pack_floor
            gain_defect = max(Q(0), B-mark_floor)
            mean_v = root_ceiling(gain_defect/48)
            if mean_v < v:
                left += (1/(9*(3+2*mean_v))-k)*(u*R_lower+(1+2*u)*pack_floor)
            k_aug = k
            c, c_pair = c0, c_pair0
            extra_side_debit = Q(0)
            # On this latitude, every direction can be made a cubature
            # atom of mass 1/16 before the circle phase average.
            atom_v = root_ceiling(gain_defect/3)
            k_aug = max(k, 1/(9*(3+2*atom_v)))
            c = c0*k_aug/k
            c_pair = c_pair0*k_aug/k
            assert 2+u+Rmax+8*coarse < 8
            R_upper = min(Rmax,r0(lo)+zh)
            alpha = min(1/max(u,R_upper+top_cap)-1, 8/(2+u+R_upper+8*fh)-1)
            assert alpha >= 0
            H_lower = 1+(1+alpha)*(s(hi)-fh)/2
            extra_side_debit = (k_aug-k)*u*(1+alpha)*R_upper/lo
            assert side_debit+extra_side_debit < Q(5,6)
            G_extra = 5*(k_aug-k)*u*H_lower
            left += G_extra*(r-fh)
            z_rate += G_extra
            mark_sign = left+z_rate*zl
            if mark_sign > 0:
                return "marked", mark_sign, None, None
            # A comparison may retain the orthogonal degree-two coefficient.
            for j2 in (Q(0), None):
                if j2 is None:
                    j2 = cofactor(zl, zh, fl, fh, extra_side_debit, k_aug)
                    if j2 is None:
                        return "empty", None, None, None
                    if not j2:
                        break
                if mark_sign+j2 > 0:
                    return "cofactor", mark_sign+j2, None, None
                erased = min(u,r+zl-fh)
                rho = grid_floor(erased)
                if rho <= 0:
                    continue
                assert rho <= erased < rho+Q(1,GRID)
                D = max(deficit(rho), min(Q(19999,100000),(rho+fl)/(2*(1-fl)+rho)))
                assert 0 < D < Q(1,5)
                completion_deficit = min(D, fl/(2-fl))
                weight = c*(1-D)
                # Only the part with insufficient marked cost needs a witness.
                top = min(zh, -(left+j2)/z_rate)
                assert zl <= top <= zh
                T_perp = trace_floor(top)
                local_rank = local_guard(T_perp)
                if not witness_guard and local_rank is None:
                    continue
                route, edge = local_rank or ('branch_trace', cut)
                sign4 = min(left+j2+weight*(-4*A+lo+2*D+2*completion_deficit)+(z_rate-weight)*z
                            for z in (zl,top))
                if strengthened and not j2 and local_rank is not None and edge >= Q(1,8):
                    charge = cofactor(zl, zh, fl, fh, extra_side_debit, k_aug)
                    if charge is None:
                        return "empty", None, None, None
                    for price in prices:
                        if price >= OMEGA*edge:
                            continue
                        c_floor, interval = completion(rho,price,completion_deficit)
                        assert OMEGA*edge - price >= 0
                        w_floor = witness_floor(fl,top,hi,D,edge,price,root_ceiling)
                        g = k_aug*price
                        mixed = min(left+2*k_aug*(c_floor+w_floor)+g*(-4*A+lo+2*D)+(z_rate-g)*z
                                    for z in (zl,top))
                        reserve = mixed+charge/3
                        if audit is not None:
                            audit.append(dict(branch=branch_name,B=B,k=k,k_aug=k_aug,top=top,T=T_perp,
                                rho=rho,D=D,edge=edge,route=route,roots=(branch_lo,branch_hi,coarse),
                                left=left,rate=z_rate,price=price,c_floor=c_floor,w_floor=w_floor,interval=interval,
                                marked=mark_sign,mixed=mixed,full=charge,new=reserve))
                        if reserve > 0 and audit is None:
                            accepted[branch_name,(zl,zh,fl,fh)] = (price,c_floor,w_floor,charge,mixed,completion_deficit,k_aug,interval,rho,D,edge,top,left,z_rate,T_perp)
                            return "mixed_exchange", reserve, None, rho
                if not j2 and local_rank is not None:
                    b_cap = 2*edge
                    for slope_fraction in (1-D, b_cap, Q(11,20), Q(3,5), Q(13,20), Q(7,10), Q(3,4), Q(4,5)):
                        if not b_cap <= slope_fraction <= 1-D:
                            continue
                        completion_charge = scaled_completion_floor(rho, D, completion_deficit, slope_fraction, b_cap, root_ceiling)
                        witness_charge = witness_cubic(fl, top, hi, D, slope_fraction, b_cap, root_ceiling)
                        g = c*slope_fraction
                        sign_mixed = min(left+2*k_aug*(completion_charge+witness_charge)+g*(-4*A+lo+2*D)+(z_rate-g)*z
                                         for z in (zl,top))
                        if sign4 <= 0 < sign_mixed:
                            return "four_completion", sign_mixed, None, rho
                if sign4 > 0:
                    return ("four_cofactor" if j2 else "four"), sign4, None, rho
                weight = c_pair*(1-D)
                pair = signed_pair(left+j2+weight*(-2*A+lo/2+2*D),
                                   z_rate-weight/2, weight, hi, zl, top)
                if pair is not None:
                    return ("pair_cofactor" if j2 else "pair"), *pair, rho
                if fl == 0 or T_perp <= Q(11,4):
                    continue
                for share in (Q(1), Q(1,2), Q(1,4)):
                    cub = cubic_floor(fl,T_perp,share*c,Q(125,16)*k_aug,top)
                    if mark_sign+j2+cub > 0:
                        return "cubic_cofactor" if j2 else "cubic", mark_sign+j2+cub, None, None
                    weight = (1-share)*c*(1-D)
                    sign4 = min(left+j2+cub+weight*(-4*A+lo+2*D+2*completion_deficit)+(z_rate-weight)*z
                                for z in (zl,top))
                    if sign4 > 0:
                        return "four_cubic_cofactor" if j2 else "four_cubic", sign4, None, rho
                    cub = cubic_floor(fl,T_perp,share*c_pair,Q(65,8)*k_aug,top)
                    weight = (1-share)*c_pair*(1-D)
                    pair = signed_pair(left+j2+cub+weight*(-2*A+lo/2+2*D),
                                       z_rate-weight/2,weight,hi,zl,top)
                    if pair is not None:
                        return ("pair_cubic_cofactor" if j2 else "pair_cubic"), *pair, rho
            return None

        evaluated[branch_name] = ((branch_lo,branch_hi,Q(0),coarse), compare)
    for branch_index, branch_values in enumerate(branches):
        visit_branch(branch_index, branch_values)
    return evaluated



def encode(value):
    return (json.dumps(value, default=str, sort_keys=True, separators=(",", ":"),
                       allow_nan=False) + "\n").encode()


def digest(value):
    return sha256(encode(value)).hexdigest()


def bisect_box(box):
    zl, zh, fl, fh = box
    if 2*(zh-zl) >= fh-fl:
        mid = (zl+zh)/2
        return (zl, mid, fl, fh), (mid, zh, fl, fh)
    mid = (fl+fh)/2
    return (zl, zh, fl, mid), (zl, zh, mid, fh)


def full_union(intervals, start, stop):
    frontier = start
    for lo, hi in sorted(intervals):
        assert start <= lo <= hi <= stop and lo <= frontier
        frontier = max(frontier, hi)
    assert frontier == stop


def check_face(boxes, left, right, cap):
    clipped = [(max(a, left), min(b, right), f, g)
               for a, b, f, g in boxes if a <= right and left <= b]
    edges = sorted({z for a, b, _, _ in clipped for z in (a, b)})
    assert edges[0] == left and edges[-1] == right
    stripes = list(zip(edges, edges[1:])) if left < right else [(left, right)]
    for lo, hi in stripes:
        full_union([(f, g) for a, b, f, g in clipped if a <= lo <= hi <= b], Q(0), cap)
    return len(clipped), len(stripes)


def mixed_terms(saved, box, reserve, lo, rho):
    price, c, w, charge, mixed, dc, k, tile, r, d, edge, top, left, rate, trace = saved
    zl, zh, fl, fh = box
    assert r == rho and zl <= top <= zh and trace > 2+3*edge
    assert 0 < price < OMEGA*edge and k > 0 and charge >= 0
    assert d == max(sharp_deficit(rho), min(Q(19999,100000),(rho+fl)/(2*(1-fl)+rho)))
    assert dc == min(d, fl/(2-fl)) and c > 0 and (w > 0) == (fl > 0)
    assert (c, tile) == completion(rho, price, dc)
    ends = [left+rate*z+2*k*(c+w)+k*price*(-4*A+lo+2*d-z)+charge/3 for z in (zl, top)]
    assert min(ends) == mixed+charge/3 == reserve > 0
    return dict(price=price, completion=c, witness=w, cofactor=charge, completion_deficit=dc,
                completion_tile=tile, D=d, edge=edge, T=trace, active_z=(zl,top), left=left,
                rate=rate, k_aug=k, reserves=ends)
