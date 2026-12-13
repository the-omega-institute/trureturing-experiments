"""Complete the period-26 exclusion cover and check physical fixed points."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

INTERVAL = Path(__file__).with_name('ch39-folded-pell-period26-interval.py')
SWAP = str.maketrans('12', '21')
WITNESSES = {
    '11111111111112133333333132': ('0.973', '0.812931277566'),
    '11111111111112333333332132': ('1', '0.812912679206'),
    '11111111111133333333121132': ('1', '0.812926564090'),
    '12111111111133333333111132': ('1', '0.812887621984'),
    '12222222222233333333211132': ('1.04', '0.812852500793'),
    '21211111111111133333333132': ('1', '0.812859358899'),
    '22222222222212133333333132': ('0.945', '0.812928821984'),
    '22222222222212333333332132': ('0.977', '0.812930895218'),
    '22222222223333333321211132': ('1', '0.812850541331'),
}
HIGH = {'11111111111112333333332132', '11111111111133333333121132'}


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def recover():
    env = run_path(str(INTERVAL))
    replay, leaves = env['run']()
    assert digest(leaves) == 'd3f621a5e2dfbde52ec974babf17290af3c50d742a09b5a4fe8c971295407bcf'
    assert len(leaves) == len(set(leaves)) == 17
    assert {depth for _, depth, _, _ in leaves} == {5}
    assert len({word for word, *_ in leaves}) == 9
    dfa = env['checked_dfa']()
    for word, _, box, c in leaves:
        assert word.endswith('132') and word.translate(SWAP).endswith('231')
        assert env['follow'](dfa, 10, word) == 10
        assert env['follow'](dfa, 4, word.translate(SWAP)) == 4
        assert all(lo <= hi for lo, hi in box)
        assert env['RETENTION'][0] <= c[0] <= c[1] <= env['RETENTION'][1]
    return env, replay, leaves


def block_image(env, word, box, c):
    s = env['S']
    e0, e1, m0, m1 = env['parameter_box'](*c)
    for row in word:
        box, n0, n1 = env['advance'](row, box, *c, e0, e1)
        m0, m1 = m0*n0//s, env['ceildiv'](m1*n1, s)
    return box, (m0, m1)


def score_squared_bounds(env, box):
    s = env['S']
    (ra, rb), (wa, wb), (ta, tb), _ = box
    far = min((ra, rb), key=lambda r: Fraction((s+r)**2, s*s+r*r))
    near = min(max(s, ra), rb)
    lo = Fraction(4*wa*(s+far)**2*s, (s+tb)**2*(s*s+far*far))
    hi = Fraction(4*wb*(s+near)**2*s, (s+ta)**2*(s*s+near*near))
    return lo, hi


def fixed_point(env, word, r_value, c_middle, initial):
    # At fixed R use a Brouwer box in W,t,h,c. The c update adds the ratio
    # multiplier minus one, projected back to c. Both c faces point inward.
    s = env['S']
    eps = Fraction('0.000000002')
    c = tuple(int((Fraction(c_middle)+off)*s) for off in (-eps, eps))
    assert env['RETENTION'][0] < c[0] < c[1] < env['RETENTION'][1]
    r = int(Fraction(r_value)*s)
    box = ((r, r), *initial[1:])
    for _ in range(5):
        image, _ = block_image(env, word, box, c)
        box = (box[0], *image[1:])
    box = (box[0], *((lo-10000, hi+10000) for lo, hi in box[1:]))
    image, _ = block_image(env, word, box, c)
    for (lo, hi), (im_lo, im_hi) in zip(box[1:], image[1:], strict=True):
        assert lo < im_lo <= im_hi < hi
    (_, w_hi), (t_lo, t_hi), (h_lo, h_hi) = box[1:]
    assert 0 < box[1][0] <= w_hi < s
    assert 0 < t_lo <= t_hi <= env['M_UP']
    assert 0 < h_lo <= h_hi and Fraction(h_hi, s) <= env['H']
    assert h_hi*h_hi*w_hi*r*r < s*t_lo*t_lo*(s*s+r*r)  # |d| < t.
    low_face = block_image(env, word, box, (c[0], c[0]))[1]
    high_face = block_image(env, word, box, (c[1], c[1]))[1]
    assert low_face[0] > s > high_face[1]
    score = score_squared_bounds(env, box)
    threshold_squared = Fraction(196, 25)
    assert score[0] > threshold_squared if word in HIGH else score[1] < threshold_squared
    before_last, _ = block_image(env, word[:-1], box, c)
    if word in HIGH:
        _, (wlo, _), (tlo, _), (_, hhi) = before_last
        (rlo, _), *_ = before_last
        v2lo = Fraction(wlo*rlo*rlo, s*(s*s+rlo*rlo))
        assert Fraction(tlo, s) > env['THETA'] and hhi < 0
        assert Fraction(hhi*hhi, s*s)*v2lo > env['DELTA']**2
    return {'word': word, 'retention': c, 'initial_box': box, 'image_box': image,
            'low_c_face_multiplier': low_face, 'high_c_face_multiplier': high_face,
            'score_squared': [str(x) for x in score], 'pre_final_box': before_last}


def continue_leaves(env, leaves, passes=3, depth_limit=32):
    excluded, unresolved, margins = [], [], {}
    per_depth, reasons = Counter(), Counter()
    for index, (word, _, box, c) in enumerate(leaves):
        if word in HIGH:
            continue
        pending = [(box, c, '')]
        while pending:
            region, c_bounds, branch = pending.pop()
            verdict = None
            for _ in range(passes):
                per_depth[len(branch)] += 1
                updated, verdict = env['return_box'](word, region, c_bounds, margins)
                if verdict:
                    break
                region = updated
            if verdict:
                reasons[verdict] += 1
                excluded.append({'parent': index, 'branch': branch,
                                 'reason': verdict, 'input_box': region,
                                 'retention': c_bounds})
                continue
            split_c = 800*(c_bounds[1]-c_bounds[0]) > region[0][1]-region[0][0]
            lo, hi = c_bounds if split_c else region[0]
            if len(branch) == depth_limit or hi - lo < 2:
                unresolved.append({'parent': index, 'branch': branch, 'box': region,
                                   'retention': c_bounds})
                continue
            mid = (lo + hi) // 2
            if split_c:
                pending.append((region, (mid, hi), branch + 'C'))
                pending.append((region, (lo, mid), branch + 'c'))
            else:
                pending.append((((mid, hi), *region[1:]), c_bounds, branch + 'R'))
                pending.append((((lo, mid), *region[1:]), c_bounds, branch + 'r'))
    return {
        'passes_per_node': passes, 'maximum_extra_depth': depth_limit,
        'return_maps_by_depth': dict(per_depth), 'reasons': dict(reasons),
        'minimum_multiplier_gaps': margins, 'excluded': excluded, 'unresolved': unresolved,
    }


def build_cover(env, replay, leaves):
    certificate = continue_leaves(env, leaves)
    assert not certificate['unresolved']
    covered = {}
    for cell in certificate['excluded']:
        covered.setdefault(cell['parent'], set()).add(cell['branch'])
    assert set(covered) == {i for i, (word, *_) in enumerate(leaves) if word not in HIGH}
    for branch_paths in covered.values():
        while branch_paths != {''}:
            path = max(branch_paths, key=len)
            assert path
            sibling = path[:-1] + path[-1].swapcase()
            branch_paths.remove(path)
            branch_paths.remove(sibling)
            assert path[:-1] not in branch_paths
            branch_paths.add(path[:-1])
    witnesses = [
         fixed_point(env, word, *witness, next(box for w, _, box, _ in leaves if w == word))
         for word, witness in sorted(WITNESSES.items())
    ]
    return {
        'r499_replay': replay, 'grid_denominator': env['S'],
        'coordinate_order': ['v/u', 'u^2+v^2', 't', 'd/v oriented toward row 2'],
        'common_retention_bracket': [str(env['CMIN']), str(env['CMAX'])],
        'exact_r499_leaf_sha256': digest(leaves), 'exact_r499_leaves': leaves,
        'continuation': certificate,
        'physical_fixed_point_witnesses': witnesses,
    }
