"""Exact regional replay for 14.31 with rational finite-latitude witnesses."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

DONOR = Path(__file__).resolve().parents[1] / "full-spread-1432/replay_1432.py"
DONOR_SHA = "268980f0458cf66cee7c1cc1609788c76492a49258a5382a97724a7a6a6bf899"

def load_regional():
    data = DONOR.read_bytes()
    assert sha256(data).hexdigest() == DONOR_SHA
    source = data.decode()
    changes = [
        ('TRIAL = Q(358, 25)', 'TRIAL = Q(1431, 100)'),
        ('def band(lo, hi, u, depth_limit=22):',
         'def band(lo, hi, u, depth_limit=10):'),
        ('    guards["reciprocal"](v, B)',
         '    assert 0 < v < Q(1,4) and 6*v*v > B\n'
         '    assert min(guards["reciprocal_value"](v, i) for i in range(6)) == 6*v*v'),
        ('    c = Q(125, 7)*k', '    c = Q(2125,64)*k\n    c_pair = Q(555,16)*k\n    c_haar = Q(125,7)*k'),
        ('    assert cut_reserve > 0', ''),
        ('    reserves, gaps = [], []',
         '    reserves, gaps = [], []\n'
         '    trees, empty_branches, open_cells = [], [], []'),
        ('    for rate, curvature, penalty, slack, branch_lo, branch_hi in branches:',
         '    for branch_index, (rate, curvature, penalty, slack, branch_lo, branch_hi) in enumerate(branches):\n'
         '        branch_name = ("R >= u", "R <= u")[branch_index]'),
        ('        if branch_lo > branch_hi:\n            continue',
         '        if branch_lo > branch_hi:\n'
         '            empty_branches.append([branch_name, str(branch_lo), str(branch_hi)])\n'
         '            continue'),
        ('        assert 0 <= branch_lo <= branch_hi < lo/5',
         '        assert 0 <= branch_lo <= branch_hi\n'
         '        witness_guard = branch_hi < lo/5 and cut_reserve > 0\n'
         '        def trace_floor(upper_z):\n'
         '            if upper_z >= lo:\n'
         '                return Q(0)\n'
         '            return 3-A+(lo-upper_z)/4-root_ceiling(Q(15,16)*upper_z*(2*hi-upper_z))\n'
         '        def local_guard(T_perp):\n'
         '            return T_perp > Q(11,4) and all(\n'
         '                (2+k)*t*(T_perp-2-t)>B for t in (Q(1,4),Q(1,2)))\n'
         '        def cubic_floor(f_lower, T_perp, pure_share, cubic_weight):\n'
         '            # Lower bound for two witnesses using only pure cubic coefficients\n'
         '            # and the allocated part of the pure fourth powers.\n'
         '            w = 3-T_perp\n'
         '            best = Q(0)\n'
         '            for d0 in (Q(1,5),Q(3,10),Q(2,5)):\n'
         '                low = (1-d0)*cubic_weight*pure_share*f_lower/(pure_share+3*cubic_weight*d0/(1-d0))\n'
         '                high = pure_share*min((1-d0)*(d0-w), Q(3,10)*(Q(7,10)-w), (Q(7,10)-w)/8)\n'
         '                best = max(best, 2*min(low,high))\n'
         '            return best'),
        ('            assert side_debit+25*k*debit < Q(5,6)',
         '            if side_debit+25*k*debit >= Q(5, 6):\n'
         '                return Q(0)'),
        ('        def compare(zl, zh, fl, fh):',
         '        def compare(zl, zh, fl, fh, haar=False):\n'
         '            if 2*fl > min(Rmax,r0(lo)+zh)+top_cap:\n'
         '                return "empty", None, None, None'),
        ('                assert 0 < rho <= erased < rho+Q(1,GRID)',
         '                if rho <= 0:\n'
         '                    continue\n'
         '                assert rho <= erased < rho+Q(1,GRID)'),
        ('                weight = c*(1-D)', '                weight = (c_haar if haar else c)*(1-D)'),
        ('                assert zl <= top <= zh',
         '                assert zl <= top <= zh\n'
         '                T_perp = trace_floor(top)\n'
         '                if not witness_guard and not local_guard(T_perp):\n'
         '                    continue'),
        ('                pair = signed_pair(',
         '                weight = (c_haar if haar else c_pair)*(1-D)\n'
         '                pair = signed_pair('),
        ('                if pair is not None:\n                    return ("pair_cofactor" if j2 else "pair"), *pair, rho',
         '                if pair is not None:\n                    return ("pair_cofactor" if j2 else "pair"), *pair, rho\n'
         '                if haar or fl == 0 or T_perp <= Q(11,4):\n'
         '                    continue\n'
         '                for share in (Q(1), Q(1,2), Q(1,4)):\n'
         '                    cub = cubic_floor(fl,T_perp,share*c,Q(125,16)*k)\n'
         '                    if mark_sign+j2+cub > 0:\n'
         '                        return "cubic_cofactor" if j2 else "cubic", mark_sign+j2+cub, None, None\n'
         '                    weight = (1-share)*c*(1-D)\n'
         '                    sign4 = min(left+j2+cub+weight*(-4*A+lo+2*D)+(z_rate-weight)*z\n'
         '                                for z in (zl,top))\n'
         '                    if sign4 > 0:\n'
         '                        return "four_cubic_cofactor" if j2 else "four_cubic", sign4, None, rho\n'
         '                    cub = cubic_floor(fl,T_perp,share*c_pair,Q(65,8)*k)\n'
         '                    weight = (1-share)*c_pair*(1-D)\n'
         '                    pair = signed_pair(left+j2+cub+weight*(-2*A+lo/2+2*D),\n'
         '                                       z_rate-weight/2,weight,hi,zl,top)\n'
         '                    if pair is not None:\n'
         '                        return ("pair_cubic_cofactor" if j2 else "pair_cubic"), *pair, rho'),
        ('WITNESS_TESTS = {"four", "pair", "four_cofactor", "pair_cofactor"}',
         'WITNESS_TESTS = {"four", "pair", "four_cofactor", "pair_cofactor", "four_cubic", "pair_cubic", "four_cubic_cofactor", "pair_cubic_cofactor"}'),
        ('                counts_by_test[name] += 1',
         '                counts_by_test[name] += 1\n'
         '                if (name in WITNESS_TESTS or name.startswith("cubic")) and compare(zl, zh, fl, fh, haar=True) is None:\n'
         '                    counts_by_test["finite_latitude_only_at_same_cell"] += 1'),
        ('                return zl, zh, fl, fh\n            if depth == depth_limit:',
         '                return [name, *(str(x) if x is not None else None for x in (sign,gap,rho))]\n'
         '            if depth == depth_limit or (zl == zh and fl == fh):'),
        ('                raise ValueError(("unresolved cell", *(str(x) for x in (lo,hi,u,zl,zh,fl,fh))))',
         '                open_cells.append((zl,zh,fl,fh))\n'
         '                return ["unresolved"]'),
        ('                    a_done, b_done, fl_done, fh_done = cover(a,b,fl,fh,depth+1)\n'
         '                    assert (fl_done, fh_done) == (fl, fh)\n'
         '                    completed.append((a_done,b_done))',
         '                    completed.append(cover(a,b,fl,fh,depth+1))'),
        ('                closed_partition(completed,zl,zh)',
         '                closed_partition(faces,zl,zh)\n'
         '                return ["z",*completed]'),
        ('                    zl_done, zh_done, a_done, b_done = cover(zl,zh,a,b,depth+1)\n'
         '                    assert (zl_done, zh_done) == (zl, zh)\n'
         '                    completed.append((a_done,b_done))',
         '                    completed.append(cover(zl,zh,a,b,depth+1))'),
        ('                closed_partition(completed,fl,fh)\n            return zl, zh, fl, fh',
         '                closed_partition(faces,fl,fh)\n'
         '                return ["f",*completed]'),
        ('        assert cover(branch_lo, branch_hi, Q(0), coarse, 0) == (branch_lo, branch_hi, Q(0), coarse)',
         '        trees.append([branch_name, str(branch_lo), str(branch_hi), "0", str(coarse),\n'
         '                      cover(branch_lo, branch_hi, Q(0), coarse, 0)])'),
        ('    assert reserves\n    return {', '    return {'),
        ('        "affine_reserve_e12": floor_scaled(min(reserves)),',
         '        "affine_reserve_e12": floor_scaled(min(reserves)) if reserves else None,\n'
         '        "min_exact_affine_reserve": str(min(reserves)) if reserves else None,\n'
         '        "min_exact_squared_gap": str(min(gaps)) if gaps else None,\n'
         '        "trees": trees,\n'
         '        "empty_branches": empty_branches,\n'
         '        "unresolved_zf_boxes": [list(map(str, b)) for b in open_cells],'),
    ]
    for old, new in changes:
        assert source.count(old) == 1, old
        source = source.replace(old, new, 1)
    scope = {"__name__": "regional", "__file__": str(DONOR)}
    exec(compile(source, str(DONOR), "exec"), scope)
    return scope

def verify_moments():
    axes = [tuple(Q(i == j) for j in range(4)) for i in range(4)]
    equal = [(Q(1,20), row) for row in axes] + [(Q(4,5), (Q(1,4),)*4)]
    pair = [
        (Q(1,20), axes[0]), (Q(1,20), axes[1]),
        (Q(1,15), (Q(1,2), Q(1,2), Q(0), Q(0))),
        (Q(5,9), (Q(1,5), Q(1,5), Q(3,10), Q(3,10))),
        (Q(5,36), (Q(1,5), Q(1,5), Q(3,5), Q(0))),
        (Q(5,36), (Q(1,5), Q(1,5), Q(0), Q(3,5))),
    ]
    for rule, target in ((equal, (Q(17,320),)*4), (pair, (Q(111,2000),)*2)):
        assert sum(w for w, _ in rule) == 1
        assert all(w > 0 and sum(row) == 1 and min(row) >= 0 for w, row in rule)
        for i in range(4):
            assert sum(w*row[i] for w, row in rule) == Q(1,4)
            for j in range(4):
                assert sum(w*row[i]*row[j] for w, row in rule) == Q(1+(i==j),20)
        # Combine t=1 and t=1/6 and check all balanced quartic coordinate moments.
        assert Q(1,25)+Q(24,25)*Q(1,6)**2 == Q(1,15)
        assert Q(24,25)*Q(1,6)*Q(5,6)*Q(1,4) == Q(1,30)
        assert Q(24,25)*Q(5,6)**2*Q(1,10) == Q(1,15)
        assert Q(24,25)*Q(5,6)**2*Q(1,20) == Q(1,30)
        assert tuple(sum(w*row[i]**4 for w,row in rule) for i in range(len(target))) == target
    assert 625*Q(17,320) == Q(2125,64) and 625*Q(111,2000) == Q(555,16)
    for rule, cubic_weight in ((equal,Q(125,16)),(pair,Q(65,8))):
        assert all(125*sum(w*row[i]**3 for w,row in rule) == cubic_weight for i in (0,1))

def check_tree(tree, bounds, totals, unresolved, phase_floors):
    label, *data = tree
    zl, zh, fl, fh = bounds
    if label == "z" or label == "f":
        assert len(data) == 2
        if label == "z":
            assert zl < zh
            mid = (zl+zh)/2
            children = [(zl,mid,fl,fh), (mid,zh,fl,fh)]
        else:
            assert fl < fh
            mid = (fl+fh)/2
            children = [(zl,zh,fl,mid), (zl,zh,mid,fh)]
        for child, box in zip(data, children):
            check_tree(child, box, totals, unresolved, phase_floors)
        return
    if label == "unresolved":
        assert not data
        unresolved.append(list(map(str, bounds)))
        return
    totals[label] += 1
    sign, gap, rho = data
    if label == "empty":
        assert data == [None,None,None]
        return
    assert Q(sign) > 0
    if label.startswith("pair"):
        assert Q(gap) > 0
    else:
        assert gap is None
    if label.startswith(("four", "pair")):
        assert 0 < Q(rho) and (10000*Q(rho)).denominator == 1
        phase_floors.add(Q(rho))
    else:
        assert rho is None and label in ("marked", "cofactor", "cubic", "cubic_cofactor")
