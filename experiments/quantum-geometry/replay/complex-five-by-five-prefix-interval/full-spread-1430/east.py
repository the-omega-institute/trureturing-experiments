"""Exact R364–R366 east comparisons for the fixed trial 14.30 pencil."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("The replay requires assertions.")

TRIAL = Q(143, 10)
A = 3 - TRIAL/5
LO, HI = Q(7, 25), Q(31, 100)
MARGIN = Q(1, 100000)
SCALE, GRID = 10**12, 10000
TRACE_CUT = Q(39, 100)
ALPHA, GAMMA, OMEGA = Q(5, 2), Q(125, 16), Q(2125, 64)
WITNESS_TESTS = {
    "four", "pair", "four_cofactor", "pair_cofactor", "four_cubic",
    "pair_cubic", "four_cubic_cofactor", "pair_cubic_cofactor", "four_completion",
}
SOLVER_PINS = {
    "verify_full_spread.py": "131811a02dd8b14839973dd8b1d7a6d1d7856f2a9380add61a3482737f611967",
    "full-spread-1431/west.py": "63975d94c71d16fe45a89296e1a0617c537bf70a7b30f82af05a8656a67c5547",
}
SHARED = run_path(str(Path(__file__).with_name("low_comparisons.py")))
verify_mixed_weights = SHARED["verify_mixed_weights"]
verify_atom_moments = SHARED["verify_atom_moments"]
perpendicular_first_order_gap = SHARED["perpendicular_first_order_gap"]
perpendicular_restart_gap = SHARED["perpendicular_restart_gap"]
enhanced_gap = SHARED["enhanced_gap"]


def encode(value):
    return json.dumps(value, default=str, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value):
    return sha256(encode(value).encode()).hexdigest()


def budget(y):
    return Q(25, 24)*((4*A)**2-y*y)


def grid_floor(x, size=GRID):
    return Q(x*size//1, size)


def floor_scaled(x):
    return x*SCALE//1


def deficit(rho):
    return grid_floor((Q(501, 1000)+Q(117, 1000)*rho)*rho, 100000)-Q(1, 10000)


def check_phase_row(rho, d, ratio, ceiling, tiles):
    assert 0 < rho and (GRID*rho).denominator == 1
    assert d == deficit(rho) and 0 < d < Q(1, 5)
    assert 8 <= ratio <= 60 and (2*ratio+1)*rho > 1
    assert ceiling < 0 and tiles > 0


def phase_cover(rho, guards):
    d = deficit(rho)
    assert 0 < d < Q(1, 5)
    for ratio in range(8, 61):
        if (2*ratio+1)*rho > 1:
            result = guards["phase_with_ratio"](rho, d, ratio)
            if result is not None:
                row = (rho, d, ratio, *result)
                check_phase_row(*row)
                return row
    raise ValueError(("open phase cover", rho, d))


@lru_cache(maxsize=8192)
def first_order_gap(*parameters):
    *args, root_ceiling = parameters
    return (
        perpendicular_first_order_gap(*args)
        or perpendicular_restart_gap(*args, root_ceiling)
        or enhanced_gap(*args, root_ceiling)
    )

def root_up(x):
    assert x >= 0
    scale = 10**10
    y = Q(isqrt(x.numerator*scale**2//x.denominator),scale)
    return y if y*y == x else y+Q(1,scale)

def pure(g, beta, low, high=Q(3,2)):
    endpoints = {low, high} | {x for x in (Q(1,2),Q(1)) if low <= x <= high}
    return min(g*d+beta*min(Q(0),OMEGA*max(1-d,Q(3,4)-d/2,Q(1,2)-d/4)-g)
               for d in endpoints)

@lru_cache(maxsize=8192)
def completion(rho, fl, g, beta):
    cut = Q(1,25) if g < 15 else Q(1,50)
    ell = 2/(1-cut)+(1/(1-cut)**2+Q(3,2)/(1-cut))*root_up(beta)
    loss = ALPHA*(2*rho*ell+(1+3*ALPHA/GAMMA)*rho*rho)
    assert 0 < g <= OMEGA*(1-cut)
    low = min(cut,fl/(2-fl))
    near = ALPHA*rho*rho+min((g-loss)*low,(g-loss)*cut)
    return min(near,pure(g,beta,cut))

def witness(fl, top, hi, D, g, beta):
    if not fl:
        return Q(0)
    overlap = root_up(Q(5,8)*top*(2*hi-top))
    best = Q(0)
    for d in (D+Q(1,40), D+Q(1,16)):
        r = OMEGA*(1-d)-g
        if r <= 0:
            continue
        w = GAMMA*(1-d)
        error = overlap+root_up(d**3/(1-d))
        for b in (Q(1,50),Q(1,20)):
            eta2 = min((root_up(b*fl)+error)**2,3*d/(1-d))
            best = max(best,min(pure(g,beta,d)-g*D,r*b,r*w*fl/(r+w*eta2)))
    return best

def exchange_sign(left, rate, lo, hi, zl, top, fl, rho, D, k, trace):
    assert 0 <= zl <= top < lo < hi and 0 < D < Q(1,5)
    # Same local spectral guard as R358. Its edge is at most 3/10.
    cut = min(Q(3,10),(trace-2)/3-Q(1,100000))
    beta = 2*cut
    assert 0 < beta <= Q(3,5)
    g_low, g_high = OMEGA*beta, OMEGA*(1-D)
    trace_offset = -Q(14,25)+lo+2*D
    for g in (Q(6), Q(8), Q(10), g_low, g_high):
        assert pure(g,beta,D) >= g*D
        base = min(left+rate*z+k*g*(trace_offset-z) for z in (zl,top))
        comp = completion(rho,fl,g,beta)
        if base+2*k*comp > 0:
            return base+2*k*comp, g, False
        with_cubic = base+2*k*(comp+witness(fl,top,hi,D,g,beta))
        if with_cubic > 0:
            return with_cubic, g, True
    return Q(0), None, False


def signed_pair(beta, slope, weight, upper, zl, zh, extreme):
    sign = min(beta+slope*zl, beta+slope*zh)
    if sign <= 0:
        return None
    radical = Q(5, 4)*weight**2
    gap = extreme(slope*slope+radical, 2*beta*slope-2*radical*upper,
                  beta*beta, zl, zh)
    return (sign, gap) if gap > 0 else None


def band(lo, hi, u, depth_limit, guards, exchange_counts):
    minimum, root_floor, root_ceiling = (
        guards[key] for key in ("minimum", "root_floor", "root_ceiling")
    )
    closed_partition, split = guards["closed_partition"], guards["split"]
    assert 0 < lo < hi < 4*A and 0 < u < Q(1, 2)
    counts = (1-A-A/u, 1+A-A/u)
    assert min(counts) > 0
    B = budget(lo)
    v = root_floor(B/6)+Q(1, SCALE)
    assert 0 < v < Q(1,4) and 6*v*v > B
    assert min(guards["reciprocal_value"](v, i) for i in range(6)) == 6*v*v
    k = 1/(9*(3+2*v))
    c0 = Q(2125,64)*k
    c_pair0 = Q(555,16)*k
    P, J, G = (2+k)*u, 2+k*(1+2*u), 5*k*u

    def s(y):
        return 1-A-y

    def r0(y):
        return s(y)-u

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


    used, counts_by_test = set(), Counter()
    reserves, gaps = [], []
    trees, empty_branches, open_cells = [], [], []
    for branch_index, (rate, curvature, penalty, slack, branch_lo, branch_hi) in enumerate(branches):
        branch_name = ("R >= u", "R <= u")[branch_index]
        assert curvature > 0
        pack_slope = (J if rate == large else curvature)+leverage
        curvature += leverage
        # f times (pack_slope*(r+z) - penalty - curvature*f).
        def packing(f):
            return f*(pack_slope*r-penalty-curvature*f)

        assert packing(coarse) > 0
        branch_hi = min(branch_hi, slack/rate)
        if branch_lo > branch_hi:
            empty_branches.append([branch_name, str(branch_lo), str(branch_hi)])
            continue
        assert 0 <= branch_lo <= branch_hi
        witness_guard = branch_hi < lo/5 and cut_reserve > 0
        def trace_floor(upper_z):
            if upper_z >= lo:
                return Q(0)
            return 3-A+(lo-upper_z)/4-root_ceiling(Q(15,16)*upper_z*(2*hi-upper_z))
        def local_guard(T_perp):
            if T_perp <= Q(27,10):
                return False
            edge = min(Q(3,10), (T_perp-2)/3-Q(1,100000))
            assert 0 < edge <= Q(3,10) and T_perp > 2+3*edge
            if all((2+k)*t*(T_perp-2-t)>B for t in (edge,Q(1,2))):
                return True
            return first_order_gap(T_perp, edge, Q(1,2), k, B, s(hi), lo, root_ceiling)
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
                if not witness_guard and not local_guard(T_perp):
                    continue
                sign4 = min(left+j2+weight*(-4*A+lo+2*D+2*completion_deficit)+(z_rate-weight)*z
                            for z in (zl,top))
                if not j2 and sign4 <= 0 and local_guard(T_perp):
                    sign, slope, cubic = exchange_sign(left, z_rate, lo, hi, zl, top, fl,
                                                       rho, D, k_aug, T_perp)
                    if sign > 0:
                        beta = 2*min(Q(3,10), (T_perp-2)/3-Q(1,100000))
                        exchange_counts["total"] += 1
                        exchange_counts["slope_below_monotonicity_range"] += slope < OMEGA*beta
                        exchange_counts["below_original_trace_cutoff"] += T_perp <= Q(11,4)
                        exchange_counts["witness_cubic_used"] += cubic
                        return "four_completion", sign, None, rho
                if sign4 > 0:
                    return ("four_cofactor" if j2 else "four"), sign4, None, rho
                weight = c_pair*(1-D)
                pair = signed_pair(left+j2+weight*(-2*A+lo/2+2*D),
                                   z_rate-weight/2, weight, hi, zl, top, guards["extreme"])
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
                                       z_rate-weight/2,weight,hi,zl,top,guards["extreme"])
                    if pair is not None:
                        return ("pair_cubic_cofactor" if j2 else "pair_cubic"), *pair, rho
            return None

        def cover(zl, zh, fl, fh, depth):
            outcome = compare(zl, zh, fl, fh)
            if outcome is not None:
                name, sign, gap, rho = outcome
                counts_by_test[name] += 1
                if sign is not None:
                    reserves.append(sign)
                if gap is not None:
                    gaps.append(gap)
                if name in WITNESS_TESTS:
                    erased = min(u,r+zl-fh)
                    assert rho is not None and 0 < rho <= erased < rho+Q(1,GRID), "terminal witness floor"
                    assert (rho*GRID).denominator == 1, "terminal witness floor grid"
                    used.add(rho)
                else:
                    assert rho is None
                return [name, *(str(x) if x is not None else None for x in (sign,gap,rho))]
            if depth == depth_limit or (zl == zh and fl == fh):
                open_cells.append((zl,zh,fl,fh))
                return ["unresolved"]
            if 2*(zh-zl) >= fh-fl:
                faces = split(zl,zh)
                completed = []
                for a,b in faces:
                    completed.append(cover(a,b,fl,fh,depth+1))
                closed_partition(faces,zl,zh)
                return ["z",*completed]
            else:
                faces = split(fl,fh)
                completed = []
                for a,b in faces:
                    completed.append(cover(zl,zh,a,b,depth+1))
                closed_partition(faces,fl,fh)
                return ["f",*completed]

        trees.append([branch_name, str(branch_lo), str(branch_hi), "0", str(coarse),
                      cover(branch_lo, branch_hi, Q(0), coarse, 0)])

    return {
        "closed_y": list(map(str,(lo,hi))),
        "reference_mark": str(u),
        "coarse_f_cap": str(coarse),
        "cells": dict(counts_by_test),
        "affine_reserve_e12": floor_scaled(min(reserves)) if reserves else None,
        "min_exact_affine_reserve": str(min(reserves)) if reserves else None,
        "min_exact_squared_gap": str(min(gaps)) if gaps else None,
        "trees": trees,
        "empty_branches": empty_branches,
        "unresolved_zf_boxes": [list(map(str, b)) for b in open_cells],
        "squared_gap_e12": floor_scaled(min(gaps)) if gaps else None,
        "phase_floors": list(map(str,sorted(used))),
    }, used


def branch_boxes(lo, hi, u, guards):
    """Recompute both directed z-by-f roots from the panel inputs."""
    minimum = guards["minimum"]
    B = budget(lo)
    step = Q(1, SCALE)
    v = guards["root_floor"](B/6) + step
    assert (v-step)**2 <= B/6 < v*v
    k = 1/(9*(3+2*v))
    p, j, g = (2+k)*u, 2+k*(1+2*u), 5*k*u
    coarse = next(f for f in (Q(i, 1000) for i in range(100, 201))
                  if 2*p*f+j*f*f > B+MARGIN)
    s = lambda y: 1-A-y
    r = s(hi)-u
    r_max = B/p
    large, small = p+g, p+g*(1+s(hi)/(2*u))
    large_min = minimum(lambda y: large*(s(y)-u)+g*s(y)/2-budget(y), lo, hi)
    small_min = minimum(lambda y: small*(s(y)-u)-budget(y), lo, hi)
    return {
        "R >= u": (max(Q(0), u-(s(lo)-u)),
                   min(r_max-r, (MARGIN-large_min)/large), Q(0), coarse),
        "R <= u": (Q(0), min(u-r, r_max-r, (MARGIN-small_min)/small), Q(0), coarse),
    }


def check_roots(panel, expected):
    # Both marked branches are populated on every scheduled east panel.
    assert panel["empty_branches"] == [], "unexpected empty branch"
    roots = {}
    for branch, zl, zh, fl, fh, tree in panel["trees"]:
        assert branch in expected and branch not in roots, "unknown or duplicate branch"
        box = tuple(map(Q, (zl, zh, fl, fh)))
        assert box == expected[branch], ("branch root", branch, box, expected[branch])
        assert 0 <= box[0] <= box[1] and box[2] == 0 < box[3]
        roots[branch] = box, tree
    assert roots.keys() == expected.keys(), "missing populated branch"
    assert all(Q(panel["coarse_f_cap"]) == box[3] for box in expected.values())
    return roots


def check_erasure(u, r, zl, fh, rho):
    erased = min(u, r+zl-fh)
    assert (GRID*rho).denominator == 1 and 0 < rho <= erased < rho+Q(1, GRID)


def leaves(tree, box):
    label, *data = tree
    if label in ("z", "f"):
        assert len(data) == 2
        axis = 0 if label == "z" else 2
        lo, hi = box[axis:axis+2]
        assert lo < hi
        mid = (lo+hi)/2
        yield from leaves(data[0], box[:axis]+(lo, mid)+box[axis+2:])
        yield from leaves(data[1], box[:axis]+(mid, hi)+box[axis+2:])
    else:
        yield label, data, box


def check_panel(panel, used, lo, hi, u, guards):
    assert panel["closed_y"] == [str(lo), str(hi)]
    assert Q(panel["reference_mark"]) == u and 0 < u < Q(1, 2)
    assert min(1-A-A/u, 1+A-A/u) > 0 and (r := 1-A-hi-u) > 0
    roots = check_roots(panel, branch_boxes(lo, hi, u, guards))
    counts, faces, floors = Counter(), Counter(), set()
    reserves, gaps = [], []
    assert not panel["unresolved_zf_boxes"]
    for branch, (root, tree) in roots.items():
        for label, data, box in leaves(tree, root):
            assert label != "unresolved", (lo, hi, branch, box)
            counts[label] += 1
            faces[branch] += box[2] == 0
            sign, gap, rho = data
            if label == "empty":
                assert data == [None, None, None]
                continue
            assert label in WITNESS_TESTS or label in ("marked", "cofactor", "cubic", "cubic_cofactor")
            reserves.append(Q(sign))
            assert reserves[-1] > 0
            if label.startswith("pair"):
                gaps.append(Q(gap))
                assert gaps[-1] > 0
            else:
                assert gap is None
            if label in WITNESS_TESTS:
                rho = Q(rho)
                check_erasure(u, r, box[0], box[3], rho)
                floors.add(rho)
            else:
                assert rho is None
    assert min(faces.values()) > 0
    assert counts == panel["cells"] and floors == used == set(map(Q, panel["phase_floors"]))
    affine, signed = min(reserves), min(gaps)
    assert affine == Q(panel["min_exact_affine_reserve"]) > 0
    assert signed == Q(panel["min_exact_squared_gap"]) > 0
    return {
        "branch_boxes": {name: box for name, (box, _) in roots.items()},
        "f_zero_terminal_cells": faces,
        "terminal_counts": counts,
        "min_exact_affine_reserve": affine,
        "min_exact_signed_squared_reserve": signed,
    }


def panel_schedule(schedule, partition):
    rows = []
    for group in schedule["bands"]:
        panels = []
        for lo, hi, u, depth, full_digest in group["panels"]:
            panels.append((Q(lo), Q(hi), Q(u), depth, full_digest))
        rows.append((group, panels))
    intervals = [(lo, hi) for _, panels in rows for lo, hi, *_ in panels]
    assert all(lo < hi for lo, hi in intervals)
    partition(intervals, LO, HI)
    return rows


def load_helpers(root):
    for name, expected in SOLVER_PINS.items():
        if sha256((root/name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"SHA-256 mismatch for {name}")
    guards = run_path(str(root/"verify_full_spread.py"))
    west = run_path(str(root/"full-spread-1431/west.py"))
    west["verify_moments"]()
    verify_atom_moments()
    verify_mixed_weights()
    return guards


def replay(root, schedule):
    guards = load_helpers(Path(root))
    assert (Q(schedule["trial"]), Q(schedule["cap_A"]), Q(schedule["strict_budget_excess_lower"])) == (TRIAL, A, MARGIN)
    bands = []
    phase_cache = {}
    for group, scheduled in panel_schedule(schedule, guards["closed_partition"]):
        band_floors, panel_rows = set(), []
        for lo, hi, u, depth, expected_digest in scheduled:
            comparison_counts = Counter()
            panel, floors = band(lo, hi, u, depth, guards, comparison_counts)
            summary = check_panel(panel, floors, lo, hi, u, guards)
            actual_digest = digest(panel)
            assert actual_digest == expected_digest, (lo, hi, "native panel mismatch", actual_digest)
            assert comparison_counts["total"] == summary["terminal_counts"]["four_completion"] > 0
            band_floors.update(floors)
            panel_rows.append(dict(summary, closed_y=[lo, hi], reference_mark=u, depth=depth,
                                   full_panel_sha256=actual_digest, phase_floor_count=len(floors),
                                   exchange_counts=comparison_counts))
        phase_rows = []
        for rho in sorted(band_floors):
            if rho not in phase_cache:
                phase_cache[rho] = phase_cover(rho, guards)
            phase_rows.append(phase_cache[rho])
        phase = {
            "floors": len(phase_rows),
            "tiles": sum(row[-1] for row in phase_rows),
            "maximum_exact_ceiling": str(max(row[-2] for row in phase_rows)),
            "ledger_sha256": digest(phase_rows),
        }
        assert phase == group["phase"], (group["id"], "native phase mismatch", phase)
        bands.append({"id": group["id"], "panels": panel_rows, "phase": phase})
    return {"trial": TRIAL, "cap_A": A, "strict_budget_excess_lower": MARGIN,
            "closed_y": [LO, HI], "unresolved_cells": 0, "bands": bands,
            "panel_count": sum(len(group["panels"]) for group in bands),
            "distinct_phase_floors": len(phase_cache),
            "distinct_phase_tiles": sum(row[-1] for row in phase_cache.values())}
