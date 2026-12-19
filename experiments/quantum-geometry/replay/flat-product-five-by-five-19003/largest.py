"""Certify the full costs on the largest cells in the authenticated R121 residual."""
import gzip
import json
import runpy
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import file_digest, sha256
from itertools import combinations
from math import prod
from multiprocessing import get_context
from pathlib import Path
from sys import argv

HERE = Path(__file__).resolve().parent
THRESHOLD = '19003/1000'
FAMILY = 'R115_open_original_probe_1'
GRID = 838860800000
ROOT_VOLUME = GRID**3//8
MAX_VOLUME = 2147483648000000000000000
FLOOR = Fraction(1,10**12)
DEPTH = 10
SPLIT_ROW = 21038
BANDS = tuple(map(Fraction, ('0','1/2','3/4','13/16','7/8','29/32','15/16',
                             '61/64','31/32','63/64','1')))

def box_volume(box):
    assert len(box) == 6 and all(type(v) is int for v in box)
    assert all(0 <= box[i] < box[i+1] <= GRID for i in (0,2,4))
    return prod(box[i+1]-box[i] for i in (0,2,4))

def overlaps(a,b):
    return all(max(a[i],b[i]) < min(a[i+1],b[i+1]) for i in (0,2,4))

def geometry(pre, post, removed_path, report):
    removed = {}
    with removed_path.open('rb') as stream:
        for line in stream:
            row = json.loads(line)
            assert row[0] not in removed
            removed[row[0]] = line
    assert len(removed) == 512
    removed_ids = set(removed)
    selected, selected_hash, remainder_hash = [], sha256(), sha256()
    before_hash, after_hash = sha256(), sha256()
    volume_counts = Counter()
    total = taken = n = 0
    with gzip.open(pre,'rb') as old, gzip.open(post,'rb') as new:
        last = -1
        for line in old:
            before_hash.update(line)
            index, address, box, _, family = row = json.loads(line)
            assert index > last and address == '' and family == FAMILY
            last = index
            if index in removed:
                assert removed.pop(index) == line
                continue
            assert new.readline() == line
            after_hash.update(line)
            volume = box_volume(box)
            volume_counts[volume] += 1
            n += 1
            total += volume
            if volume == MAX_VOLUME:
                selected_hash.update(line)
                selected.append(row)
                taken += volume
            else:
                remainder_hash.update(line)
        assert new.read(1) == b'' and not removed
    assert before_hash.hexdigest() == 'e5836401591681b6aa64b7eaaec5b4171eca5a48f4260e0d324331061ec2b486'
    assert after_hash.hexdigest() == report['remaining_tagged_rows_sha256']
    assert n == 51741 == report['closed_residual']['boxes']
    assert total == report['closed_residual']['integer_volume']
    assert report['threshold'] == THRESHOLD and report['grid'] == GRID
    assert volume_counts == {MAX_VOLUME:83, MAX_VOLUME//64:51658}
    assert len(selected) == 83 and {row[0] for row in selected}.isdisjoint(removed_ids)
    with removed_path.open('rb') as stream:
        assert max(json.loads(line)[2][1] for line in stream) < min(row[2][0] for row in selected)
    assert all(not overlaps(a[2],b[2]) for a,b in combinations(selected,2))
    previous_closed = report['full_cost_excluded']['boxes']
    old_volume = report['full_cost_excluded']['integer_volume']
    assert previous_closed == 159950 and ROOT_VOLUME == total+old_volume
    remaining = n-len(selected)
    closed = previous_closed+len(selected)
    assert remaining+closed == report['partition_leaves'] == 211691
    return selected, {
        'input_volume_classes': sorted(volume_counts.items()),
        'selected_rows_sha256':selected_hash.hexdigest(),
        'new_remaining_rows_sha256':remainder_hash.hexdigest(),
        'selected_rows':selected,
        'previous':{'closed_boxes':previous_closed,'open_boxes':n,'open_integer_volume':total},
        'new':{'closed_boxes':closed,'open_boxes':remaining,
               'closed_root_fraction':str(Fraction(old_volume+taken,ROOT_VOLUME)),
               'open_root_fraction':str(Fraction(total-taken,ROOT_VOLUME)),
               'open_integer_volume':total-taken},
        'removed':{'boxes':len(selected),'integer_volume':taken,
                   'root_fraction':str(Fraction(taken,ROOT_VOLUME)),
                   'fraction_of_previous_open':str(Fraction(taken,total))},
        'pairwise_selected_interior_disjointness_checks':len(selected)*(len(selected)-1)//2,
    }

def changed_module(path, changes, **bindings):
    source = path.read_text()
    for old, new in changes:
        assert source.count(old) == 1, (path,old)
        source = source.replace(old,new,1)
    scope = {'__name__':'inherited', '__file__':str(path), **bindings}
    exec(compile(source,str(path),'exec'),scope)
    return scope

def load_kernels(bundle, overlay_inputs):
    global OLD, BOOST_BOUND, ORIGINAL_BOUND, CORE, ENGINES
    loader = runpy.run_path(str(HERE / 'overlay.py'))['pinned_loader']
    execute, run_pinned = loader(bundle)
    OLD = run_pinned(bundle / 'untouched/verify.py')
    boost = overlay_inputs / 'boost/verify.py'
    ORIGINAL_BOUND = runpy.run_path(str(boost))['bound']
    BOOST_BOUND = changed_module(boost,[
        ('    eps = f_hi-h', '''    # F increases with r and decreases with t under these bounds.
    if (low((1-th)/rh)+low(tl/(1-rl)) >= 2
            and low(rl/(1-tl))+low((1-rh)/th) >= 2):
        f_lo = max(f_lo, low((1-th)*rl)-high(th*(1-rl))-rl+th)
        f_hi = min(f_hi, high((1-tl)*rh)-low(tl*(1-rh))-rh+tl)
    eps = f_hi-h'''),
        ('    m = eps/f_lo', '    m = min(eps/f_lo, eps/(eps+h))'),
    ])['bound']
    # The scalar source transformations are independent of the R116
    # historical certificate and its bulk geometry. Load only their code.
    r117_path = bundle / 'r117/check.py'
    r117 = execute(r117_path, {'__name__': '<run_path>', '__file__': str(r117_path)}, [
        ('CORE, GEOMETRY, PRIOR = load()', "CORE = _run_pinned(R116 / 'enclosure.py')"),
    ])
    model_path = bundle / 'projection/model.py'
    r118 = execute(model_path, {'__name__': '<run_path>', '__file__': str(model_path),
                                'INHERITED_R117': r117}, [
        ('R117 = runpy.run_path(str(INPUT))', 'R117 = INHERITED_R117'),
    ])
    CORE = r118['CORE']
    ENGINES = [r118['model'](True, pair) for pair in zip(OLD['CUTS'],OLD['CUTS'][1:])]
    assert CORE['ETA'] == Fraction(3,1000) and CORE['GRID'] == GRID

def boost_cut(box):
    low, high = 800, 920
    def evaluate(value):
        reason, margin = BOOST_BOUND(box,Fraction(value,1000))
        assert reason == 'margin' and type(margin) is Fraction
        return margin
    assert evaluate(high) > 0
    while high-low > 1:
        point = (low+high)//2
        if evaluate(point) > 0:
            high = point
        else:
            low = point
    cutoff, margin = Fraction(high,1000), evaluate(high)
    assert margin > 0
    return cutoff, margin

def cost_roots(total, cutoff):
    z = Fraction(0)
    a, b, c = (total,z,z), (z,total,z), (z,z,total)
    if cutoff >= total:
        return (a,b,c),
    assert 0 < cutoff < total
    ab, bc = (total-cutoff,cutoff,z), (z,cutoff,total-cutoff)
    return (a,ab,bc),(a,bc,c)

@lru_cache(maxsize=8192)
def barycentric(address):
    return OLD['vertices'](address)

def maxima(root,address):
    denominator = 1 << len(address)
    vertices = barycentric(address)
    # An affine triangle reconstruction in the original cost coordinates.
    return tuple(max(sum(w*x for w,x in zip(point,axis,strict=True))
                     for point in vertices)/denominator
                 for axis in zip(*root,strict=True))

def audit_child(index,address,box):
    cutoff, boost_margin = boost_cut(box)
    original_reason, original_margin = ORIGINAL_BOUND(box,cutoff)
    assert original_reason == 'margin' and type(original_margin) is Fraction
    counts = Counter()
    minimum, depth = None, 0
    digest = sha256()
    for band, engine in enumerate(ENGINES):
        result = CORE['enclosure'](engine,box)
        assert result is not None and result[0] == 'projector-support'
        eps, margin = result[1]
        assert type(eps) is Fraction and 0 < eps < 2
        for cost_band,(lo,hi) in enumerate(zip(BANDS,BANDS[1:])):
            for triangle, root in enumerate(cost_roots(hi*eps,cutoff*eps)):
                pending, leaves = [''], []
                floor = lo*eps
                while pending:
                    p = pending.pop()
                    value = margin(*maxima(root,p),floor)
                    assert value is None or type(value) is Fraction
                    if value is not None and value > FLOOR:
                        leaves.append(p)
                        counts[band] += 1
                        item = (value,index,address,band,cost_band,triangle,p)
                        minimum = item if minimum is None else min(minimum,item)
                        depth = max(depth,len(p))
                    else:
                        assert len(p) < DEPTH, (index,address,band,cost_band,triangle,p,value)
                        pending.extend(p+d for d in '3210')
                OLD['check_cover'](leaves)
                digest.update(json.dumps([band,cost_band,triangle,leaves],
                                          separators=(',',':')).encode()+b'\n')
    return {'address':address,'cutoff':str(cutoff),'boost_margin':str(boost_margin),
            'triangles':sum(counts.values()),'cover_hash':digest.hexdigest(),
            'original_r121_positive_at_used_cutoff':original_margin > 0,
            'counts':counts,'minimum':minimum,'depth':depth}

def audit_row(row):
    index, _, box, *_ = row
    eps, old_margin = CORE['enclosure'](ENGINES[0],box)[1]
    old_corner = old_margin(Fraction(0),eps,Fraction(0),eps)
    assert type(old_corner) is Fraction
    children = [('',box)]
    if index == SPLIT_ROW:
        children = list(zip(('0','1'),OLD['midpoint_split'](box,0),strict=True))
        assert sum(box_volume(child) for _,child in children) == box_volume(box)
        assert not overlaps(children[0][1],children[1][1])
    return index,old_corner,[audit_child(index,address,child) for address,child in children]

def bracket(value, scale):
    return [(value*scale).__floor__(),(value*scale).__ceil__()]

def main():
    assert __debug__
    bundle, overlay_inputs, pre, post, removed, partition, worker_count = argv[1:]
    bundle, overlay_inputs, pre, post, removed, partition = map(
        Path, (bundle, overlay_inputs, pre, post, removed, partition))
    workers = int(worker_count)
    assert workers >= 1
    report = json.loads(partition.read_bytes())
    rows, region = geometry(pre, post, removed, report)
    load_kernels(bundle, overlay_inputs)
    with get_context('fork').Pool(workers) as pool:
        certified = list(pool.imap(audit_row,rows))
    assert [index for index,_,_ in certified] == [row[0] for row in rows]
    minima, counts, boost_margins, cutoffs = [],Counter(),[],[]
    depth = original_r121_passes = 0
    certificates = []
    for index,_,children in certified:
        for child in children:
            counts.update(child.pop('counts'))
            minima.append(child.pop('minimum'))
            depth = max(depth,child.pop('depth'))
            boost_margins.append((Fraction(child['boost_margin']),index,child['address']))
            cutoffs.append(Fraction(child['cutoff']))
            original_r121_passes += child['original_r121_positive_at_used_cutoff']
        certificates.append({'index':index,'children':children})
    min_low, min_boost = min(minima),min(boost_margins)
    corner_results = [(m,index) for index,m,_ in certified]
    assert len(boost_margins) == 84 and len(minima) == 84
    assert min_low[0] > FLOOR and min_boost[0] > 0
    print(json.dumps({
        'grid':GRID,'threshold':THRESHOLD,'family':FAMILY,'geometry':region,
        'cutoff_range':list(map(str,(min(cutoffs),max(cutoffs)))),
        'boost_checks':len(boost_margins),
        'min_boost_margin':[str(min_boost[0]),*min_boost[1:]],
        'min_boost_margin_bracket_1e12':bracket(min_boost[0],10**12),
        'original_r121_positive_at_used_cutoffs':original_r121_passes,
        'max_triangle_depth':depth,'internal_r_midpoint_split_row':SPLIT_ROW,
        'cost_bands':list(map(str,BANDS)),
        'deficit_bands':['0','1/50','7/200','Q'],
        'cost_triangles':sum(counts.values()),'cost_triangles_by_deficit_band':[counts[i] for i in range(3)],
        'min_low_margin':[str(min_low[0]),*min_low[1:]],
        'min_low_margin_bracket_1e12':bracket(min_low[0],10**12),
        'old_outward_pure_mismatch_negative_rows':sum(m<0 for m,_ in corner_results),
        'old_outward_pure_mismatch_maximum':[str(max(corner_results)[0]),max(corner_results)[1]],
        'old_outward_row_5101_margin_bracket_1e12':bracket(
            next(m for m,i in corner_results if i==5101),10**12),
        'children_and_cost_cover_hashes':certificates,
    },indent=2,sort_keys=True,allow_nan=False))

if __name__ == '__main__':
    main()
