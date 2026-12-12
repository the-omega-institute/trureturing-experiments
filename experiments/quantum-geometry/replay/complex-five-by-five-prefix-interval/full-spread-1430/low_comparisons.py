"""Low-spread comparisons adapted from the exact 14.30 regional replays."""
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from inspect import getsource
from runpy import run_path

TRIAL, A, MARGIN = Q(143, 10), Q(7, 50), Q(1, 100000)
ALPHA, GAMMA, OMEGA = Q(5, 2), Q(125, 16), Q(2125, 64)
CUT = Q(1, 50)

SOLVER_PINS = {'full-spread-1431/west.py': '63975d94c71d16fe45a89296e1a0617c537bf70a7b30f82af05a8656a67c5547',
 'full-spread-1432/replay_1432.py': '268980f0458cf66cee7c1cc1609788c76492a49258a5382a97724a7a6a6bf899',
 'verify_full_spread.py': '131811a02dd8b14839973dd8b1d7a6d1d7856f2a9380add61a3482737f611967',
 'verify_reference_secant.py': 'dc1e121c94e8c83d7f6c002c2f6e91874725f9ae4c622da652a2c50474bddb19'}


def perpendicular_first_order_gap(trace, edge, upper, k, budget, s_min, spread_lo):
    # A marked spectrum in this interval has R >= trace - 2 - t.
    # Verify uniform caps on each of three closed intervals of t.
    faces = [edge, Q(7,20), Q(17,40), upper]
    assert faces == sorted(set(faces))
    for a, b in zip(faces, faces[1:]):
        r = trace-2-b
        P = (2+k)*a
        Rmax = budget/P
        J = 2+k*(1+2*a)
        f_cap = next((Q(i,1000) for i in range(100,241)
                      if 2*P*Q(i,1000)+J*Q(i,1000)**2 > budget), None)
        if f_cap is None or not 0 < f_cap < min(a,r,Q(1,3)) or Rmax >= 1:
            return False
        if 2*(b+2*f_cap-1)+k*(f_cap**2*(1+b)+2*b*f_cap) >= 0:
            return False
        H_floor = 1+(s_min-f_cap)/2
        G_hi = 5*k*b
        if (2+b+Rmax+8*f_cap >= 8 or H_floor <= 0
                or J*(r-f_cap) < G_hi*H_floor or G_hi/(5*spread_lo) >= Q(5,6)):
            return False
        if any(((2+k)+5*k*H_floor)*t*(trace-2-t) <= budget for t in (a,b)):
            return False
    return True


def perpendicular_restart_gap(trace, edge, upper, base_k, budget, s_min, spread_lo, root_ceiling):
    # Restart the same Haar budget with this perpendicular slice as center.
    for left, right in zip((edge,Q(7,20),Q(17,40)), (Q(7,20),Q(17,40),upper)):
        assert left < right
        minimum_product = min(t*(trace-2-t) for t in (left,right))
        if minimum_product <= 0:
            return False
        residual = budget-2*minimum_product
        if residual < 0:
            continue
        v = root_ceiling(residual/3)
        k = max(base_k, 1/(9*(3+2*v)))
        r, P, J = trace-2-right, (2+k)*left, 2+k*(1+2*left)
        Rmax = budget/P
        fc = next((Q(i,1000) for i in range(100,241)
                   if 2*P*Q(i,1000)+J*Q(i,1000)**2 > budget), None)
        if fc is None or not 0 < fc < min(left,r,Q(1,3)) or Rmax >= 1:
            return False
        if 2*(right+2*fc-1)+k*(fc**2*(1+right)+2*right*fc) >= 0:
            return False
        H = 1+(s_min-fc)/2
        G = 5*k*right
        if 2+right+Rmax+8*fc >= 8 or H <= 0 or J*(r-fc) < G*H or G/(5*spread_lo) >= Q(5,6):
            return False
        if (2+k+5*k*H)*minimum_product <= budget:
            return False
    return True


def enhanced_gap(trace, edge, upper, base_k, budget, s_min, spread_lo, root_ceiling):
    # Tighten the forbidden-mark interval mechanically when one of its coarse
    # comparisons is insufficient. Every child interval is closed.
    def check(left, right, depth):
        r = trace - 2 - right
        product = min(t*(trace-2-t) for t in (left,right))
        if product <= 0:
            return False
        residual = budget - 2*product
        if residual < 0:
            return True
        v = root_ceiling(residual/3)
        k = max(base_k, 1/(9*(3+2*v)))
        P, J = (2+k)*left, 2+k*(1+2*left)
        Rmax = budget/P
        if r > Rmax:
            return True
        fc = next((Q(i,1000) for i in range(70,241)
                   if 2*P*Q(i,1000)+J*Q(i,1000)**2 > budget), None)
        if (fc is not None and 0 < fc < min(left,r,Q(1,3)) and Rmax < 1
                and 2*(right+2*fc-1)+k*(fc**2*(1+right)+2*right*fc) < 0):
            top = next((d for i in range(1,31) for d in (Q(i,200),)
                        if Rmax+2*d < 1 and P > 2*d
                        and P*r+2*d*(1-r-d) > budget), None)
            tcap = 2+right+Rmax+8*fc
            alpha = Q(0)
            if top is not None:
                alpha = min(1/right-1, 1/(Rmax+top)-1, 8/tcap-1)
            if tcap <= 8:
                for gain in (alpha, Q(0)):
                    H = 1+(1+gain)*(s_min-fc)/2
                    G = 5*k*right
                    if (H > 0 and J*(r-fc) >= G*H
                            and G*(1+gain)*Rmax/(5*spread_lo) <= Q(5,6)
                            and (2+k+5*k*H)*product > budget):
                        return True
        middle = (left+right)/2
        return depth > 0 and check(left,middle,depth-1) and check(middle,right,depth-1)

    return check(edge, upper, 5)


def mixed_completion_floor(rho, deficit):
    alpha, gamma, omega = Q(5, 2), Q(125, 16), Q(2125, 64)
    charges = []
    for cut in (Q(1, 180), Q(1, 160), Q(1, 145), Q(1, 130), Q(1, 115)):
        assert 0 < cut < deficit < Q(1, 5)
        # T >= 3 implies b is not bounded by d. The local spectral gap
        # gives both bottom squares <= 3/10, hence sqrt(b) <= 4/5.
        lam = 3*cut/(1-cut)
        residual = rho-2*cut/(1-cut)-(cut/(1-cut)**2+lam/2)*Q(4, 5)
        mixed = (1-cut)*alpha*gamma*max(Q(0), residual)**2/(gamma+alpha*lam)
        # Off the near branch use the pure fourth minor after trace transfer.
        pure = omega*(1-deficit)*cut
        charges.append(min(mixed, pure))
    return max(charges)


def joint_completion_floor(rho, deficit):
    assert 0 < CUT < deficit < Q(1,5) and 0 < rho <= Q(1,2)
    loss = 2/(1-CUT) + Q(4,5)*(1/(1-CUT)**2 + Q(3,2)/(1-CUT))
    factor_loss = 1 + 3*ALPHA/(GAMMA*(1-CUT))
    pure_slope = OMEGA*(1-deficit)
    assert factor_loss*CUT < 1
    assert pure_slope >= ALPHA*(2*rho*loss + factor_loss*rho*rho)
    return min(ALPHA*rho*rho, pure_slope*CUT)


def scaled_completion_floor(rho, D, d_min, slope_fraction, b_cap, root_up):
    assert Q(0) < rho <= Q(1, 2)
    assert 0 <= d_min <= D and 0 < CUT < D < Q(1, 5)
    assert 0 < b_cap <= Q(3, 5) and b_cap <= slope_fraction <= 1-D
    g = OMEGA*slope_fraction
    beta = root_up(b_cap)
    assert beta >= 0 and beta*beta >= b_cap
    loss = 2/(1-CUT)+beta*(1/(1-CUT)**2+Q(3, 2)/(1-CUT))
    factor_loss = 1+3*ALPHA/(GAMMA*(1-CUT))
    assert factor_loss*CUT < 1
    remaining_slope = g-ALPHA*(2*rho*loss+factor_loss*rho*rho)
    assert remaining_slope >= 0
    return min(ALPHA*rho*rho+remaining_slope*d_min, g*CUT)


def witness_cubic(fl, top, hi, D, slope_fraction, b_cap, root_up):
    assert b_cap <= slope_fraction <= 1-D and 0 <= top < hi
    if fl == 0:
        return Q(0)
    g = OMEGA*slope_fraction
    overlap = root_up(Q(5, 8)*top*(2*hi-top))
    best = Q(0)
    for portion in (Q(1, 4), Q(1, 2), Q(3, 4)):
        d1 = D+portion*(1-slope_fraction-D)
        r = OMEGA*(1-d1)-g
        if r <= 0 or d1 <= D:
            continue
        assert D < d1 < 1
        c3 = GAMMA*(1-d1)
        correction = root_up(d1**3/(1-d1))
        far = g*(d1-D)
        for b0 in (Q(1, 100), Q(1, 25), Q(1, 10)):
            eta2 = min((root_up(b0*fl)+overlap+correction)**2, 3*d1/(1-d1))
            best = max(best, min(r*b0, r*c3*fl/(r+c3*eta2), far))
    return best


def verify_mixed_weights():
    flat = (Q(1, 4),)*4
    axes = [tuple(Q(i == j) for i in range(4)) for j in range(4)]
    rule = [(Q(1, 20), row) for row in axes] + [(Q(4, 5), flat)]
    assert sum(w for w, _ in rule) == 1
    for i in range(4):
        assert sum(w*x[i] for w, x in rule) == Q(1, 4)
        for j in range(4):
            assert sum(w*x[i]*x[j] for w, x in rule) == Q(1+(i == j), 20)
        expected = (Q(5, 2), Q(125, 16), Q(2125, 64))
        assert tuple(5**d*sum(w*x[i]**d for w, x in rule)
                     for d in (2, 3, 4)) == expected
    assert Q(3, 5) <= Q(4, 5)**2
    for n in range(5):
        for bottom in (0, 1):
            squares = [Q(1)]*n + [Q(1,2)]*(4-n) + [Q(bottom)]
            assert (sum(squares)-2)**2+2-sum(x*x for x in squares) >= Q(1, 2)
    for units, choose_four in enumerate((0, 0, 0, 0, 1, 5)):
        assert choose_four-units+3 >= 0


def verify_atom_moments():
    # Conditional squared coordinates in the side space C^4.
    atom = (Q(1), Q(0), Q(0), Q(0))
    rest_axes = [tuple([Q(1,5)] + [Q(4,5)*(j == i) for j in range(3)])
                 for i in range(3)]
    flat = (Q(1,5),) + (Q(4,15),)*3
    rule = [(Q(1,16), atom), (Q(45,64), flat)]
    rule += [(Q(5,64), row) for row in rest_axes]
    assert sum(p for p,_ in rule) == 1
    assert all(p > 0 and min(row) >= 0 and sum(row) == 1 for p,row in rule)
    for i in range(4):
        assert sum(p*row[i] for p,row in rule) == Q(1,4)
        for j in range(4):
            assert sum(p*row[i]*row[j] for p,row in rule) == Q(1+(i == j),20)
    # t=1/6 mixed latitude and t=1 center reproduce the full balanced moments.
    t, center, mixed = Q(1,6), Q(1,25), Q(24,25)
    assert center + mixed*t*t == Q(1,15)
    assert mixed*t*(1-t)/4 == Q(1,30)
    assert mixed*(1-t)**2/10 == Q(1,15)
    assert mixed*(1-t)**2/20 == Q(1,30)
    assert 3/(25*mixed*rule[0][0]) == 2


MARKED_PATCHES = (('TRIAL = Q(1431, 100)\n', 'TRIAL = Q(143, 10)\n'),
 ('OFFSET = Q(".00030")\n', 'OFFSET = Q(".00010")\n'),
 ('    for n in range(8, 33):\n', '    for n in range(8, 61):\n'),
 ('                return n, -floor_scaled(-ceiling), tiles\n',
  '                return n, ceiling, tiles\n'),
 ('        return s(y)-u\n\n',
  '        return s(y)-u\n'
  '\n'
  '    bare = minimum(lambda y: P*r0(y)-budget(y), lo, hi)\n'
  '    if bare > MARGIN:\n'
  '        return dict(closed_y=list(map(str,(lo,hi))), reference_mark=str(u),\n'
  "                    reciprocal_mark_excess=str(bare), cells={'reciprocal_mark': 1},\n"
  '                    phase_floors=[], empty_branches=[], trees=[], unresolved_zf_boxes=[]), '
  'set()\n'),
 ('    top_cap = Q(".05")\n',
  '    top_cap = next(d for i in range(50, 101) for d in (Q(i,1000),)\n'
  '                   if Rmax+2*d < 1 and P > 2*d and\n'
  '                   minimum(lambda y: P*r0(y)+2*d*(1-r0(y)-d)-budget(y),lo,hi)>MARGIN)\n'),
 ('    young = Q(".75")\n', '    young = Q(".65")\n'),
 ('    delta_credit = 2*(1-Xmax)-young-G*s(lo)/(2*r)\n',
  '    gamma = 1+coarse/3\n'
  '    leverage = (2*G/3)*(1/max(u,Rmax)-1)\n'
  '    assert leverage > 0\n'
  '    debit = G*((s(lo)/2+coarse/6)/r+(1-r)*gamma)\n'
  '    delta_credit = 2*(1-Xmax)-young-debit\n'),
 ('        pack_slope = J if rate == large else curvature\n',
  '        pack_slope = (J if rate == large else curvature)+leverage\n'
  '        curvature += leverage\n'),
 ('            return T_perp > Q(11,4) and all(\n'
  '                (2+k)*t*(T_perp-2-t)>B for t in (Q(1,4),Q(1,2)))\n',
  '            if T_perp <= Q(11,4):\n'
  '                return False\n'
  '            edge = min(Q(3,10), (T_perp-2)/3-Q(1,100000))\n'
  '            assert 0 < edge <= Q(3,10) and T_perp > 2+3*edge\n'
  '            if all((2+k)*t*(T_perp-2-t)>B for t in (edge,Q(1,2))):\n'
  '                return True\n'
  '            return first_order_gap(T_perp,edge,Q(1,2),k,B,s(hi),lo)\n'),
 ('            mu = 3+hi\n            trace = 5+Q(13,4)*hi+2*fh\n',
  '            mu = 3+Q(3,4)*hi\n            trace = 5+3*hi+2*fh\n'),
 ('            left += delta_credit*delta_floor-slack\n',
  '            Rl, Rh = r+zl, min(Rmax,r0(lo)+zh)\n'
  '            if Rl > Rh:\n'
  '                return "empty", None, None, None\n'
  '            q_hi = max(u,Rh)\n'
  '            Wlo = Rl-fh\n'
  '            assert Wlo > 0 and q_hi < 1\n'
  '            credit = delta_credit*delta_floor\n'
  '            gain = Q(2,3)*fl\n'
  '            cap_baseline = G*Wlo*(1/q_hi-1)*gain\n'
  '            h = 1+(s(hi)-fh)/(2*q_hi)\n'
  '            direct = P*Rl+J*min(fl*(Rl-fl),fh*(Rl-fh))+G*h*Wlo\n'
  '            direct += credit+cap_baseline-cross_penalty*fh-B-MARGIN\n'
  '            direct_rate = P+J*fl+G*h\n'
  '            local_base = G*Wlo*(1/q_hi-1/max(u,Rmax))*gain\n'
  '            left += credit+local_base-slack\n'
  '            if direct > left+z_rate*zl:\n'
  '                left, z_rate = direct-direct_rate*zl, direct_rate\n'
  '            extra = Q(0)\n'
  '            for t in (Q(1,40), Q(7,200), Q(1,20), Q(3,40), Q(1,10), Q(3,20), Q(1,4)):\n'
  '                gain_lo = min(root_floor(f)-(1-f)*t/2-2*f/3 for f in (fl,fh))\n'
  '                if gain_lo <= 0:\n'
  '                    continue\n'
  '                gain_hi = root_ceiling(fh)-(1-fh)*t/2-2*fl/3\n'
  '                gamma_joint = root_ceiling(fh)/2+1/(4*t)\n'
  '                debit_extra = G*(gain_hi/r+(1-r)*max(Q(0),gamma_joint-gamma))\n'
  '                if debit_extra <= delta_credit:\n'
  '                    extra = max(extra, G*Wlo*(1/q_hi-1)*gain_lo-debit_extra*delta_floor)\n'
  '            left += extra\n'),
 ('                if (name in WITNESS_TESTS or name.startswith("cubic")) and compare(zl, zh, '
  'fl, fh, haar=True) is None:\n'
  '                    counts_by_test["finite_latitude_only_at_same_cell"] += 1\n',
  ''))


RESTART_PATCHES = (('    c = Q(2125,64)*k\n    c_pair = Q(555,16)*k\n',
  '    c0 = Q(2125,64)*k\n    c_pair0 = Q(555,16)*k\n'),
 ('        def cubic_floor(f_lower, T_perp, pure_share, cubic_weight):\n',
  '        def cubic_floor(f_lower, T_perp, pure_share, cubic_weight, top):\n'),
 ('                low = '
  '(1-d0)*cubic_weight*pure_share*f_lower/(pure_share+3*cubic_weight*d0/(1-d0))\n',
  '                q = 3*d0/(1-d0)\n'
  '                if top <= lo:\n'
  '                    witness_overlap = root_ceiling(Q(5,8)*top*(2*hi-top))\n'
  '                    correction = root_ceiling(d0**3/(1-d0))\n'
  '                    high = pure_share*min((1-d0)*(d0-w), Q(3,10)*(Q(7,10)-w), '
  '(Q(7,10)-w)/8)\n'
  '                    joint = Q(0)\n'
  '                    # Choose the first coefficient direction in the kernel of\n'
  '                    # the overlap with the marked matrix. Restart in its\n'
  '                    # coefficient orthogonal complement to choose the second.\n'
  '                    for overlap in (Q(0), witness_overlap):\n'
  '                        one = Q(0)\n'
  '                        for beta in (Q(1,50), Q(1,20), Q(1,10), Q(1,4), Q(1,2)):\n'
  '                            eta = root_ceiling(beta*f_lower)+overlap+correction\n'
  '                            qb = min(q,eta**2)\n'
  '                            low = (1-d0)*min(pure_share*beta,\n'
  '                                '
  'cubic_weight*pure_share*f_lower/(pure_share+cubic_weight*qb))\n'
  '                            one = max(one,min(low,high))\n'
  '                        joint += one\n'
  '                    best = max(best,joint)\n'
  '                low = (1-d0)*cubic_weight*pure_share*f_lower/(pure_share+cubic_weight*q)\n'),
 ('        def cofactor(zl, zh, fl, fh):\n',
  '        def cofactor(zl, zh, fl, fh, extra_side_debit=0):\n'),
 ('            if side_debit+25*k*debit >= Q(5, 6):\n',
  '            if side_debit+extra_side_debit+25*k*debit >= Q(5, 6):\n'),
 ('            left += extra\n',
  '            left += extra\n'
  '            # The packed marked cost spends part of the common Haar budget.\n'
  '            R_lower = r+zl\n'
  '            pack_floor = min(f*(R_lower-f) for f in (fl,fh))\n'
  '            mark_floor = 2*u*R_lower + 2*pack_floor\n'
  '            gain_defect = max(Q(0), B-mark_floor)\n'
  '            if use_jensen:\n'
  '                mean_v = root_ceiling(gain_defect/48)\n'
  '                if mean_v < v:\n'
  '                    left += (1/(9*(3+2*mean_v))-k)*(u*R_lower+(1+2*u)*pack_floor)\n'
  '            k_aug = k\n'
  '            c, c_pair = c0, c_pair0\n'
  '            extra_side_debit = Q(0)\n'
  '            if use_restart:\n'
  '                # On this latitude, every direction can be made a cubature\n'
  '                # atom of mass 1/16 before the circle phase average.\n'
  '                atom_v = root_ceiling(gain_defect/3)\n'
  '                k_aug = max(k, 1/(9*(3+2*atom_v)))\n'
  '                c = c0*k_aug/k\n'
  '                c_pair = c_pair0*k_aug/k\n'
  '                if not use_jensen:\n'
  '                    left += (k_aug-k)*(u*R_lower+(1+2*u)*pack_floor)\n'
  '                assert 2+u+Rmax+8*coarse < 8\n'
  '                H_lower = 1+(s(hi)-fh)/2\n'
  '                extra_side_debit = (k_aug-k)*u/lo\n'
  '                assert side_debit+extra_side_debit < Q(5,6)\n'
  '                left += 5*(k_aug-k)*u*(R_lower-fh)*H_lower\n'),
 ('                    j2 = cofactor(zl, zh, fl, fh)\n',
  '                    j2 = cofactor(zl, zh, fl, fh, extra_side_debit)\n'),
 ('                D = deficit(rho)\n',
  '                D = max(deficit(rho), min(Q(19999,100000),(rho+fl)/(2*(1-fl)+rho)))\n'),
 ('                    cub = cubic_floor(fl,T_perp,share*c,Q(125,16)*k)\n',
  '                    cub = cubic_floor(fl,T_perp,share*c,Q(125,16)*k_aug,top)\n'),
 ('                    cub = cubic_floor(fl,T_perp,share*c_pair,Q(65,8)*k)\n',
  '                    cub = cubic_floor(fl,T_perp,share*c_pair,Q(65,8)*k_aug,top)\n'))


MIXED_PATCHES = (('WITNESS_TESTS = {"four", "pair", "four_cofactor", "pair_cofactor", "four_cubic", '
  '"pair_cubic", "four_cubic_cofactor", "pair_cubic_cofactor"}\n',
  'WITNESS_TESTS = {"four_completion", "four", "pair", "four_cofactor", "pair_cofactor", '
  '"four_cubic", "pair_cubic", "four_cubic_cofactor", "pair_cubic_cofactor"}\n'),
 ('        def cofactor(zl, zh, fl, fh, extra_side_debit=0):\n',
  '        def cofactor(zl, zh, fl, fh, extra_side_debit=0, local_k=k):\n'),
 ('            if side_debit+extra_side_debit+25*k*debit >= Q(5, 6):\n',
  '            if side_debit+extra_side_debit+25*local_k*debit >= Q(5, 6):\n'),
 ('            return 25*k*(signal_amp-residual_amp)**2\n',
  '            return 25*local_k*(signal_amp-residual_amp)**2\n'),
 ('                H_lower = 1+(s(hi)-fh)/2\n'
  '                extra_side_debit = (k_aug-k)*u/lo\n',
  '                R_upper = min(Rmax,r0(lo)+zh)\n'
  '                alpha = min(1/max(u,R_upper+top_cap)-1, 8/(2+u+R_upper+8*fh)-1)\n'
  '                assert alpha >= 0\n'
  '                H_lower = 1+(1+alpha)*(s(hi)-fh)/2\n'
  '                extra_side_debit = (k_aug-k)*u*(1+alpha)*R_upper/lo\n'),
 ('                left += 5*(k_aug-k)*u*(R_lower-fh)*H_lower\n',
  '                G_extra = 5*(k_aug-k)*u*H_lower\n'
  '                left += G_extra*(r-fh)\n'
  '                z_rate += G_extra\n'),
 ('                    j2 = cofactor(zl, zh, fl, fh, extra_side_debit)\n',
  '                    j2 = cofactor(zl, zh, fl, fh, extra_side_debit, k_aug)\n'),
 ('                assert 0 < D < Q(1,5)\n',
  '                assert 0 < D < Q(1,5)\n'
  '                completion_deficit = min(D, fl/(2-fl))\n'),
 ('                sign4 = min(left+j2+weight*(-4*A+lo+2*D)+(z_rate-weight)*z\n'
  '                            for z in (zl,top))\n',
  '                sign4 = '
  'min(left+j2+weight*(-4*A+lo+2*D+2*completion_deficit)+(z_rate-weight)*z\n'
  '                            for z in (zl,top))\n'
  '                if use_mixed and not haar and not j2 and local_guard(T_perp):\n'
  '                    mixed = 2*k_aug*completion_floor(rho, D)\n'
  '                    # Each completion transfer absorbs both its fourth-minor\n'
  '                    # mass and the positive deficit already used by R361.\n'
  '                    g = c*(1-D)\n'
  '                    sign_mixed = min(left+mixed+g*(-4*A+lo+2*D)+(z_rate-g)*z\n'
  '                                     for z in (zl,top))\n'
  '                    if sign4 <= 0 < sign_mixed:\n'
  '                        return "four_completion", sign_mixed, None, rho\n'),
 ('                    sign4 = min(left+j2+cub+weight*(-4*A+lo+2*D)+(z_rate-weight)*z\n',
  '                    sign4 = '
  'min(left+j2+cub+weight*(-4*A+lo+2*D+2*completion_deficit)+(z_rate-weight)*z\n'))


SCALED_PATCHES = (('            if T_perp <= Q(11,4):\n', '            if T_perp <= Q(27,10):\n'),
 ('                    mixed = 2*k_aug*completion_floor(rho, D)\n'
  '                    # Each completion transfer absorbs both its fourth-minor\n'
  '                    # mass and the positive deficit already used by R361.\n'
  '                    g = c*(1-D)\n'
  '                    sign_mixed = min(left+mixed+g*(-4*A+lo+2*D)+(z_rate-g)*z\n'
  '                                     for z in (zl,top))\n'
  '                    if sign4 <= 0 < sign_mixed:\n'
  '                        return "four_completion", sign_mixed, None, rho\n',
  '                    b_cap = 2*min(Q(3,10), (T_perp-2)/3-Q(1,100000))\n'
  '                    for slope_fraction in (1-D, b_cap, Q(11,20), Q(3,5), Q(13,20), Q(7,10), '
  'Q(3,4), Q(4,5)):\n'
  '                        if not b_cap <= slope_fraction <= 1-D:\n'
  '                            continue\n'
  '                        completion = completion_joint_floor(rho, D, completion_deficit, '
  'slope_fraction, b_cap)\n'
  '                        witness = witness_cubic(fl, top, hi, D, slope_fraction, b_cap)\n'
  '                        g = c*slope_fraction\n'
  '                        sign_mixed = '
  'min(left+2*k_aug*(completion+witness)+g*(-4*A+lo+2*D)+(z_rate-g)*z\n'
  '                                         for z in (zl,top))\n'
  '                        if sign4 <= 0 < sign_mixed:\n'
  '                            record_joint(T_perp, b_cap, rho, D, slope_fraction, '
  'completion_deficit,\n'
  '                                         completion, witness, sign_mixed)\n'
  '                            return "four_completion", sign_mixed, None, rho\n'))


# These digests bind the comparison code to the respective effective sources
# from R358, R359, R362 and R364 (as used on the two selected R365 panels).
PATCH_LAYERS = (
    (MARKED_PATCHES, "a46de298c4c6bf6e56286bf56ddfb807e2233e8e1156f62e9730e1c1547132e5"),
    (RESTART_PATCHES, "7b39c0be5f75f8199408986a74a196c1461f8ea2a8770c9cb348e0ba9f19cad8"),
    (MIXED_PATCHES, "b32db2c1ffe8f17446c1d3b02164173704a0f41e8c8bfc0d3d13f356a084c5f3"),
    (SCALED_PATCHES, "3dbc01be74a167254c46dea9e8e0431af8baa662d005eab350388a6da2032ecf"),
)
FAMILY_LAYERS = {
    "r358-low": 1, "r359-low": 2, "r362-low": 3,
    "r363-low-joint": 3, "r365-low-choices": 4,
}


def replace_once(source, before, after):
    assert source.count(before) == 1, before
    return source.replace(before, after, 1)


def load_landed(root):
    for relative, expected in SOLVER_PINS.items():
        assert sha256((root / relative).read_bytes()).hexdigest() == expected, relative
    west = run_path(str(root / "full-spread-1431/west.py"))
    west["verify_moments"]()
    verify_atom_moments()
    verify_mixed_weights()
    return west


def load_family(west, family):
    layer = FAMILY_LAYERS[family]

    def apply_patches(source):
        for patches, expected in PATCH_LAYERS[:layer]:
            for before, after in patches:
                source = replace_once(source, before, after)
            assert sha256(source.encode()).hexdigest() == expected
        return source

    loader = getsource(west["load_regional"])
    marker = '    scope = {"__name__": "regional", "__file__": str(DONOR)}'
    loader = replace_once(loader, marker, '    source = apply_patches(source)\n' + marker)
    namespace = dict(west, apply_patches=apply_patches)
    exec(compile(loader, "<low-spread comparison loader>", "exec"), namespace)
    solver = namespace["load_regional"]()
    assert (solver["TRIAL"], solver["A"], solver["MARGIN"]) == (TRIAL, A, MARGIN)
    root_up = solver["root_ceiling"]

    @lru_cache(maxsize=None)
    def first_order_gap(*bounds):
        return (
            perpendicular_first_order_gap(*bounds)
            or layer >= 2 and perpendicular_restart_gap(*bounds, root_up)
            or layer >= 3 and enhanced_gap(*bounds, root_up)
        )

    completion = joint_completion_floor if family == "r363-low-joint" else mixed_completion_floor
    solver.update(first_order_gap=first_order_gap, use_jensen=True, use_restart=True,
                  use_mixed=True, completion_floor=completion,
                  completion_joint_floor=lambda *args: scaled_completion_floor(*args, root_up),
                  witness_cubic=lambda *args: witness_cubic(*args, root_up),
                  record_joint=lambda *row: None)
    return solver
