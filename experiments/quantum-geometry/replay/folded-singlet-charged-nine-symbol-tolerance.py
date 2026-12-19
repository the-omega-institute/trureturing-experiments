"""Verify the fixed R125 root or an exact finite-record deterministic bound.

All modes use the exact terminal tables. The R125 check also uses the
replayed R124 catalogue and directed unprojected support output. Run with assertions.
The prefix transition generator and the lower-support kernel are separate.
For the first-five repair cuts, append the R137 dispatch certificate and native support capture.
"""
from bisect import bisect_right
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from operator import add
from pathlib import Path
from sys import argv
import json

if not __debug__:
    raise SystemExit("Run with assertions enabled")
finite_record = argv[1:2]
if finite_record in (["--four-record"], ["--six-record"]):
    assert len(argv) == 4, f"Usage: {argv[1]} DEPTH2_WITNESSES FRONTIER3"
    depth_two_path, depth_three_path = map(Path, argv[2:])
else:
    assert len(argv) in (5, 6, 7)
    depth_two_path, depth_three_path, catalogue_path, support_path = map(Path, argv[1:5])
den = 2000
unit = 10**12
a = Fraction(809539, 13750809539)
target = Fraction(1, 100)
g = Fraction(1242714149, 125000000000)
w = Fraction(1025047023, 10**9)
u48 = 2**48 - 1
assert a + (1 - a)*g == target

nulls = (
    (0, 0, 0, 640, 640, 0, 0, 360, 360),
    (0, 0, 0, 320, 320, 320, 320, 360, 360),
    (0, 320, 320, 320, 320, 0, 0, 360, 360),
    (0, 320, 320, 0, 0, 320, 320, 360, 360),
    (160, 160, 320, 320, 320, 0, 0, 360, 360),
    (160, 160, 320, 0, 0, 320, 320, 360, 360),
)
signal_attained = (
    (140, 60, 200, 120, 120, 320, 320, 360, 360),
    (240, 80, 320, 120, 120, 200, 200, 360, 360),
    (240, 80, 320, 0, 0, 320, 320, 360, 360),
)
signal_outer = signal_attained + (
    (200, 0, 200, 120, 120, 320, 320, 360, 360),
    (320, 0, 320, 120, 120, 200, 200, 360, 360),
    (320, 0, 320, 0, 0, 320, 320, 360, 360),
)
assert all(len(row)==9 and min(row)>=0 and sum(row)==den for row in nulls+signal_outer)

def read_rows(path):
    return [tuple(map(int, line.split())) for line in path.read_text().splitlines()]

def dots(laws, values):
    return [sum(x*y for x,y in zip(row, values, strict=True)) for row in laws]

def evaluate(children, indices):
    assert len(indices) == 9
    assert 0 <= min(indices) <= max(indices) < len(children)
    sizes, misses = zip(*(children[i] for i in indices), strict=True)
    null_dots = dots(nulls, sizes)
    signal_dots = dots(signal_outer, misses)
    assert max(signal_dots)==max(signal_dots[:3])
    return null_dots, signal_dots

def checked_risks(children, indices):
    return tuple(map(max, evaluate(children, indices)))

# The seed stores actual deterministic acceptance masks and child indices.
masks = []
for mask in range(512):
    accept = [(mask>>j)&1 for j in range(9)]
    miss = [1-b for b in accept]
    masks.append((max(dots(nulls, accept)), max(dots(signal_attained, miss)),
                  max(dots(signal_outer, miss))))

depth_two = []
for size, miss, *indices in read_rows(depth_two_path):
    assert len(indices) == 9 and 0 <= min(indices) <= max(indices) < 512
    assert all(masks[i][1] == masks[i][2] for i in indices)
    assert checked_risks([m[:2] for m in masks], indices) == (size, miss)
    depth_two.append((size, miss))
assert len(depth_two)==707
depth_three=[]
for size, miss, *indices in read_rows(depth_three_path):
    assert checked_risks(depth_two, indices) == (size, miss)
    depth_three.append((size, miss))
assert len(depth_three)==66564
assert depth_three[0]==(0, den**3) and depth_three[-1]==(den**3, 0)
assert all(l[0]<r[0] and l[1]>r[1] for l,r in zip(depth_three, depth_three[1:]))

def charge(r):
    return a+(1-a)*r


def exclude_four_record(children, size_cap, miss_cap):
    sizes, misses = zip(*children)
    width = len(nulls[0])
    last = len(children) - 1
    pending = [((0,) * width, (last,) * width)]
    cover = {"split": 0, "size": 0, "miss": 0}
    while pending:
        lo, hi = pending.pop()
        null_at_lo = dots(nulls, [sizes[i] for i in lo])
        if max(null_at_lo) > size_cap:
            cover["size"] += 1
            continue
        if max(dots(signal_attained, [misses[i] for i in hi])) > miss_cap:
            cover["miss"] += 1
            continue

        splits = []
        for axis, (left, right) in enumerate(zip(lo, hi, strict=True)):
            if left == right:
                continue
            # Prefer a split whose upper box already exceeds the size cap.
            slack = min((size_cap - risk) // row[axis]
                        for risk, row in zip(null_at_lo, nulls, strict=True)
                        if row[axis])
            limit = bisect_right(sizes, sizes[left] + slack) - 1
            if limit < right:
                splits.append((1, right - limit, axis, limit))
            else:
                splits.append((0, right - left, axis, (left + right) // 2))
        assert splits, f"Feasible ordered dispatch at excluded miss cap: {lo}"
        _, _, axis, cut = max(splits)
        assert lo[axis] <= cut < hi[axis]
        pending.append((lo[:axis] + (cut + 1,) + lo[axis + 1:], hi))
        pending.append((lo, hi[:axis] + (cut,) + hi[axis + 1:]))
        cover["split"] += 1
    return cover


def pareto_rows(best):
    frontier = []
    for size, (miss, indices) in sorted(best.items()):
        if not frontier or miss < frontier[-1][1]:
            frontier.append((size, miss, indices))
    return frontier


def bounded_frontier(children, cap, null_bank, signal_bank):
    """Lift a bounded attained-risk frontier by one ordered record."""
    def remember(best, size, miss, indices):
        previous = best.get(size)
        if previous is None or miss < previous[0]:
            best[size] = (miss, indices)

    null_columns = tuple(zip(*null_bank, strict=True))
    signal_columns = tuple(zip(*signal_bank, strict=True))
    groups = ((0,), (1,), (2,), (3, 4), (5, 6), (7, 8))
    options = []
    for group in groups:
        column = group[0]
        null_weights = null_columns[column]
        signal_weights = signal_columns[column]
        group_cap = cap // max(null_weights)
        if len(group) == 1:
            rows = [(size, miss, (i,)) for i, (size, miss, _) in enumerate(children)
                    if size <= group_cap]
        else:
            assert null_weights == null_columns[group[1]]
            assert signal_weights == signal_columns[group[1]]
            best_pair = {}
            for i, (size, miss, _) in enumerate(children):
                for j in range(i, len(children)):
                    other_size, other_miss, _ = children[j]
                    if size + other_size > group_cap:
                        break
                    remember(best_pair, size + other_size, miss + other_miss, (i, j))
            rows = pareto_rows(best_pair)
        options.append([
            (tuple(weight * size for weight in null_weights),
             tuple(weight * miss for weight in signal_weights), indices)
            for size, miss, indices in rows
        ])

    best = {}

    def visit(group, null_risks, signal_risks, indices):
        if group == len(options):
            remember(best, max(null_risks), max(signal_risks), indices)
            return
        # Options are in size order and all null weights are nonnegative.
        for null_part, signal_part, picks in options[group]:
            new_null = tuple(map(add, null_risks, null_part))
            if max(new_null) > cap:
                break
            # Give the lower-miss child to selected Y+.
            if group == 1 and picks[0] > indices[0]:
                break
            new_signal = tuple(map(add, signal_risks, signal_part))
            visit(group + 1, new_null, new_signal, indices + picks)

    visit(0, (0,) * len(null_bank), (0,) * len(signal_bank), ())
    return pareto_rows(best)


def six_record_report():
    size_cap = 79488
    size_den, miss_den = 50**6, 100**6
    null_scale, miss_scale = den // 50, den // 100
    assert all(weight % null_scale == 0 for row in nulls for weight in row)
    assert all(weight % miss_scale == 0 for row in signal_attained for weight in row)
    null_bank, signal_bank = (
        tuple(tuple(weight // scale for weight in row) for row in bank)
        for bank, scale in ((nulls, null_scale), (signal_attained, miss_scale))
    )
    assert all(row[0] <= row[1] for row in null_bank)
    assert all(row[0] >= row[1] for row in signal_bank)
    min_column_max = min(map(max, zip(*null_bank, strict=True)))
    assert min_column_max > 0
    caps = {6: size_cap}
    for h in range(5, 0, -1):
        caps[h] = min(50**h, caps[h + 1] // min_column_max)

    frontiers = {0: [(0, 1, ()), (1, 0, ())]}
    for h in range(1, 7):
        children = frontiers[h - 1]
        frontier = bounded_frontier(children, caps[h], null_bank, signal_bank)
        child_risks = [row[:2] for row in children]
        for size, miss, indices in frontier:
            # Check each stored witness against all original enclosing rows.
            assert checked_risks(child_risks, indices) == (
                null_scale * size, miss_scale * miss)
        frontiers[h] = frontier

    size_archive_scale, miss_archive_scale = null_scale**3, miss_scale**3
    eligible = bisect_right(depth_three, (caps[3] * size_archive_scale, den**3))
    archived = depth_three[:eligible]
    assert all(size % size_archive_scale == miss % miss_archive_scale == 0
               for size, miss in archived)
    assert [(size // size_archive_scale, miss // miss_archive_scale)
            for size, miss in archived] == [
        row[:2] for row in frontiers[3]
    ]

    root_frontier = frontiers[6]
    size, miss, _ = root_frontier[-1]
    assert (size, miss) == (78848, 999995894290)

    def minimum_miss(cap):
        index = bisect_right(root_frontier, cap, key=lambda row: row[0]) - 1
        assert index >= 0
        return root_frontier[index][1]

    exclusions = []
    for cap, miss_cap in ((size_cap, miss - 1), (size - 1, miss)):
        minimum = minimum_miss(cap)
        assert minimum > miss_cap
        exclusions.append({"size_cap_count": cap, "miss_cap_count": miss_cap,
                           "minimum_miss_count": minimum})

    witness = {}
    indices = {len(root_frontier) - 1}
    for h in range(6, -1, -1):
        nodes = {i: frontiers[h][i] for i in sorted(indices)}
        witness[h] = nodes
        indices = {child for _, _, dispatch in nodes.values() for child in dispatch}

    return {
        "paid_cap": 6,
        "size_denominator": size_den,
        "miss_denominator": miss_den,
        "size_cap_count": size_cap,
        "least_size_count": size,
        "minimum_miss_count": miss,
        "charged_size_cap": str(charge(Fraction(size_cap, size_den))),
        "charged_least_size": str(charge(Fraction(size, size_den))),
        "charged_minimum_miss": str(charge(Fraction(miss, miss_den))),
        "adjacent_exclusions": exclusions,
        "size_caps_by_depth": dict(sorted(caps.items())),
        "frontier_rows_by_depth": {h: len(rows) for h, rows in frontiers.items()},
        "six_record_frontier": [row[:2] for row in root_frontier],
        "witness": witness,
    }


if finite_record == ["--six-record"]:
    print(json.dumps(six_record_report(), indent=2, allow_nan=False))
    raise SystemExit(0)


if finite_record == ["--four-record"]:
    # The archive and row products use denominator 2000 at each level.
    size_den, miss_den = 50**4, 100**4
    size_scale, miss_scale = den**4 // size_den, den**4 // miss_den
    size_cap, size, miss = 4968, 4928, 99918268
    excluded_miss = miss - 1
    indices = (28, 0, 0, 0, 7, 0, 7, 0, 0)
    assert all(weight % (den // 50) == 0 for row in nulls for weight in row)
    assert all(weight % (den // 100) == 0 for row in signal_attained for weight in row)

    # A feasible root bounds every child by a positive attained null weight.
    min_column_max = min(map(max, zip(*nulls, strict=True)))
    child_cap = size_cap * size_scale // min_column_max
    eligible = bisect_right(depth_three, (child_cap, den**3))
    children = depth_three[:eligible]
    assert checked_risks(children, indices) == (size * size_scale, miss * miss_scale)
    assert size <= size_cap
    cover = exclude_four_record(children, size_cap * size_scale, excluded_miss * miss_scale)
    print(json.dumps({
        "ordered_depth3_indices": indices,
        "eligible_depth3_rows": eligible,
        "exclusion_cover": cover,
        "good_size_cap": f"{size_cap}/{size_den}",
        "good_witness_size": f"{size}/{size_den}",
        "good_minimum_miss": f"{miss}/{miss_den}",
        "good_excluded_miss_cap": f"{excluded_miss}/{miss_den}",
        "charged_size_cap": str(charge(Fraction(size_cap, size_den))),
        "charged_witness_size": str(charge(Fraction(size, size_den))),
        "charged_minimum_miss": str(charge(Fraction(miss, miss_den))),
        "charged_excluded_miss_cap": str(charge(Fraction(excluded_miss, miss_den))),
    }, indent=2))
    raise SystemExit(0)


# Each row stores catalogue index, dyadic budget numerator, two upper
# enclosures at horizon 1292, and the old R124 horizon-1293 action.
states=read_rows(catalogue_path)
assert len(states)==21505
for i, row in enumerate(states):
    assert len(row)==13 and row[0]==i
    node, size, miss=row[1:4]
    assert 0<=node<=2**30 and 0<=size<=unit and 0<=miss<=unit
    assert size*2**30<=node*unit+1289*2**30
    assert 0<=min(row[4:])<=max(row[4:])<len(states)
assert all(l[1]<r[1] and l[3]>=r[3] for l,r in zip(states,states[1:]))
children = [r[2:4] for r in states]
new_indices=(7962,7636,7826,7818,7818,7820,7820,7821,7820)
old_indices=(7961,7634,7825,7817,7817,7821,7821,7819,7819)
assert next(row[4:] for row in states if row[1]==10665984)==old_indices
nd, sd=evaluate(children,new_indices)
old_nd, old_sd=evaluate(children,old_indices)
assert nd==[19863830442920,19883361642280,19121644929000,
            19141176128360,19863830479560,19883361678920]
assert sd==[19915841133460,19782806456800,19775245956400,
            19607992104880,19372341085360,19364780584960]
assert (max(old_nd),max(old_sd))==(19866882230000,19932762125960)

# Verify all fixed-complement two-coordinate replacement problems.
# A coordinate-dominated child never improves the size or miss objective.
skyline=[]
for size,miss,index in sorted((r[2],r[3],r[0]) for r in states):
    if not skyline or miss<skyline[-1][1]:
        skyline.append((size,miss,index))
assert len(skyline)==8278
sizes=[row[0] for row in skyline]
size_limit = int(g*unit)*den
assert g*unit == int(g*unit) and max(nd)<=size_limit
count=0
for p,q in combinations(range(9),2):
    other=[k for k in range(9) if k not in (p,q)]
    constraints=[
        (size_limit-sum(law[k]*children[new_indices[k]][0] for k in other),
         law[p],law[q]) for law in nulls
    ]
    objective=[
        (sum(law[k]*children[new_indices[k]][1] for k in other),law[p],law[q])
        for law in signal_outer
    ]
    for first_size,first_miss,_ in skyline:
        residuals=[(bound-np*first_size,nq) for bound,np,nq in constraints]
        if any(value<0 for value,_ in residuals):
            break
        second_limit=min((value//nq for value,nq in residuals if nq),default=unit)
        second=bisect_right(sizes,second_limit)-1
        assert second>=0
        second_miss=skyline[second][1]
        assert max(base+sp*first_miss+sq*second_miss for base,sp,sq in objective)>=max(sd)
    count+=1
assert count==36

# 1289 prefix ceilings before the exact first-record dot product.
# A maximum over attained low-p rows agrees with the outer maximum on
# child enclosures at every prefix state of the replay.
epsilon=Fraction(1289,unit)
A,B=[Fraction(max(ds),den*unit) for ds in (nd,sd)]
old_B=Fraction(max(old_sd),den*unit)
assert A<=g and B-epsilon>g
assert B < old_B-epsilon
cap,Lnum=read_rows(support_path)[-1]
assert (cap,Lnum)==(1293,5658541131746)
L=Fraction(Lnum,u48)
lower=charge(L-w*g)
upper=charge(B)
assert lower<target<upper
assert upper==Fraction(11018475743403,1100064763120000)
assert lower==Fraction(771836853351221200356357573262693,77410175894853552338760900000000000)

old_124_upper=Fraction(110277822893,11000647631200)
old_3014_upper=charge(Fraction(9977910643,unit))
old_3014_lower=charge(Fraction(199558187,20000000000))
upper_1294=charge(Fraction(9929320990,unit))
size_1294=charge(Fraction(9933257669,unit))
assert size_1294<target and upper_1294<target
assert upper<old_124_upper<old_3014_upper
assert upper<old_3014_lower
certificates={}
for name, cap, numerator in (
    ('#3040 final nine',1292,5670757493346),
    ('#3040 nonjoint refinement',1293,5666839076256),
    ('#3040 final three raw',1293,5667433430059),
    ('#3040 final two raw',1293,5667661983473),
    ('R121 unprojected',1293,5658414399929),
    ('R123 unprojected',1293,5658541131746),
):
    weighted_good=Fraction(numerator,u48)
    excess=(1-a)*(weighted_good-(1+w)*g)
    certificates[name]={'cap':cap,'weighted_good_lower':str(weighted_good),
                            'weighted_charged_excess_lower':str(excess)}
    assert (excess>0)==name.startswith('#3040')

output={
  'checked_terminal_rows':[len(depth_two),len(depth_three)],
  'child_catalogue_size':len(states),
  'pareto_enclosures':len(skyline),
  'fixed_complement_pairs_checked':count,
  'new_indices':new_indices,'old_indices':old_indices,
  'new_child_rows':[states[i][:4] for i in new_indices],
  'null_dot_numerators':nd,'signal_dot_numerators':sd,
  'old_null_dot_numerators':old_nd,'old_signal_dot_numerators':old_sd,
  'good_upper':[str(A),str(B)],
  'good_lower_fixed_policy':[str(A-epsilon),str(B-epsilon)],
  'charged_upper':[str(charge(A)),str(upper)],
  'charged_lower_fixed_policy':[str(charge(A-epsilon)),str(charge(B-epsilon))],
  'optimum_charged_miss_interval':[str(lower),str(upper)],
  'new_size_slack':str(target-charge(A)),
  'new_miss_excess_interval':[str(charge(B-epsilon)-target),str(upper-target)],
  'R124_upper_minus_new_upper':str(old_124_upper-upper),
  'R124_fixed_policy_miss_improvement_lower':str(charge(old_B-epsilon)-upper),
  'PR3014_cap1293_charged_miss_upper':str(old_3014_upper),
  'PR3014_cap1293_charged_miss_lower':str(old_3014_lower),
  'PR3014_cap1293_upper_minus_new_upper':str(old_3014_upper-upper),
  'PR3014_cap1293_fixed_policy_miss_improvement_lower':str(old_3014_lower-upper),
  'PR3014_cap1294_charged_upper':[str(size_1294),str(upper_1294)],
  'minimax_charged_interval':[str(a+(1-a)*L/(1+w)),str(upper)],
  'weighted_certificates':certificates,
}
def check_r137(certificate_path):
    """Recompute both dispatch cuts from the fine native leaf enclosures."""
    leaves, dispatch, cut_children = {}, {}, {}
    root = None
    fine = 10**24
    for line in certificate_path.read_text().splitlines():
        tag, *fields = line.split()
        values = list(map(int, fields))
        if tag == "root":
            assert root is None and len(values) == 4
            root = values
        else:
            index, *payload = values
            table, width = {"leaf": (leaves, 4), "dispatch": (dispatch, 9),
                            "child": (cut_children, 4)}[tag]
            assert index not in table and len(payload) == width
            table[index] = payload
    assert set(dispatch) == set(cut_children) == set(range(9))
    dispatch = [dispatch[i] for i in range(9)]
    encoded = json.dumps(dispatch, separators=(",", ":")).encode()
    assert sha256(encoded).hexdigest() == "27c91a685bc74053aee51400664916073907bd30d2fba580ae0c95a2274af250"
    assert set(leaves) == {index for branch in dispatch for index in branch}
    for index, (al, au, bl, bu) in leaves.items():
        assert 0 <= index < len(states)
        assert 0 <= al <= au <= fine and 0 <= bl <= bu <= fine

    def row_dots(branch):
        columns = zip(*branch, strict=True)
        banks = (nulls, nulls, signal_attained, signal_outer)
        return [dots(bank, column) for bank, column in zip(banks, columns, strict=True)]

    for i, branch in enumerate(dispatch):
        assert list(map(max, row_dots([leaves[state] for state in branch]))) == cut_children[i]
    root_dots = row_dots([cut_children[i] for i in range(9)])
    assert list(map(max, root_dots)) == root
    root_scale = den**2 * fine
    al, au, bl, bu = (Fraction(x, root_scale) for x in root)
    assert 0 <= al <= au <= g < bl <= bu <= 1
    charged = [charge(risk) for risk in (al, au, bl, bu)]
    assert charged[1] < target < charged[2]

    # #3077's earlier R127 fixed-policy interval comes from its
    # exact one-record dot product and 1289 directed coarse ceilings.
    r127_indices = (7961, 7634, 7825, 7817, 7817, 7821, 7821, 7821, 7820)
    r127_dots = evaluate(children, r127_indices)
    r127_miss_upper = charge(Fraction(max(r127_dots[1]), den*unit))
    r127_miss_lower = r127_miss_upper-(1-a)*epsilon
    assert r127_miss_lower == Fraction(1101844602753, 110006476312000)
    gain = r127_miss_lower - charged[3]
    assert gain > 0 and lower < target < charged[3]
    return {
        "dispatch": dispatch,
        "leaf_bounds": [[index, *leaves[index]] for index in sorted(leaves)],
        "child_bounds": [cut_children[i] for i in range(9)],
        "scales": [fine, den*fine, root_scale],
        "order": ["size lower", "size upper", "miss lower", "miss upper"],
        "root_row_dots": root_dots,
        "root_bounds": root,
        "good_size": [str(al), str(au)],
        "good_miss": [str(bl), str(bu)],
        "charged_size": list(map(str, charged[:2])),
        "charged_miss": list(map(str, charged[2:])),
        "charged_size_slack_lower": str(target-charged[1]),
        "charged_miss_excess_lower": str(charged[2]-target),
        "R127_actual_miss_improvement_lower": str(gain),
        "optimum_charged_miss_interval": [str(lower), str(charged[3])],
        "minimax_charged_interval": [str(a+(1-a)*L/(1+w)), str(charged[3])],
        "paid_cap_bracket": [1293, 1294],
    }

def read_repair_support(support_capture):
    with support_capture.open("rb") as stream:
        horizon = [line for line in stream if line.startswith(b"1292 ") and len(line.split()) == 3]
    assert sha256(b"".join(horizon)).hexdigest() == (
        "9ad0718dd264b2502974a830b3f17f57bd2581a81acb746d6800c31d3d665d0f"
    ), "expected the R130 horizon-1292 support row"
    return {index: cell for _, index, cell in (map(int, line.split()) for line in horizon)}


def check_first_five_repair(r137, cells, *, interpolate):
    """Combine registered continuation support with the four fixed R137 branches."""
    if interpolate:
        u, v = Fraction(387867, 10**6), Fraction(632699, 10**6)
        indices = (-348, 500, -11, 11, 11)
        size_key, miss_key = "size_lower_numerator", "miss_lower_numerator"
    else:
        u, v = Fraction(51, 50) * Fraction(61, 160), Fraction(51, 50) * Fraction(99, 160)
        indices = (-350, 498, -13, 13, 13)
        size_key, miss_key = "size_N1_numerator", "miss_S0_numerator"
    weight = u + v
    weighted_null = [(u * n1 + v * n5) / den
                     for n1, n5 in zip(nulls[1], nulls[5], strict=True)]
    signal = [Fraction(numerator, den) for numerator in signal_attained[0]]
    step = Fraction(1001, 1000)
    free = []
    free_lower = 0
    for slot, index in enumerate(indices):
        slope = weighted_null[slot] / signal[slot]
        left = Fraction(1023, 1000) * step**index
        right = left * step
        assert left <= slope < right
        cell = cells[index]
        branch = {"slot": slot, "lattice_index": index}
        if interpolate:
            theta = (slope - left) / (right - left)
            branch.update(left_cell=cell, right_cell=cells[index + 1])
            chord = (1 - theta) * cell + theta * cells[index + 1]
            cell = chord.numerator // chord.denominator
        lower = signal[slot] * Fraction(cell, u48)
        free_lower += lower
        free.append(dict(branch, cell=cell, weighted_good_lower=str(lower)))

    leaves = {index: (al, bl) for index, al, _, bl, _ in r137["leaf_bounds"]}
    child_scale = r137["scales"][1]
    fixed = []
    fixed_lower = 0
    for slot in range(5, 9):
        if interpolate:
            # check_r137 has verified both attained row maxima on the ordered leaves.
            al, _, bl, _ = r137["child_bounds"][slot]
        else:
            sizes, misses = zip(*(leaves[index] for index in r137["dispatch"][slot]), strict=True)
            al = dots((nulls[1],), sizes)[0]
            bl = dots((signal_attained[0],), misses)[0]
        lower = (weighted_null[slot] * al + signal[slot] * bl) / child_scale
        fixed_lower += lower
        fixed.append({"slot": slot, size_key: al, miss_key: bl, "weighted_good_lower": str(lower)})

    cap = (1 + weight) * g
    excess = free_lower + fixed_lower - cap
    assert excess > 0
    miss_floor = charge(g + excess)
    return {
        "free_branches": free,
        "fixed_branches": fixed,
        "fixed_branch_risk_denominator": child_scale,
        "weighted_good_free_lower": str(free_lower),
        "weighted_good_fixed_lower": str(fixed_lower),
        "weighted_good_cap": str(cap),
        "weighted_good_excess_lower": str(excess),
        "charged_size_cap": str(target),
        "charged_miss_lower_at_size_cap": str(miss_floor),
    }


if len(argv) >= 6:
    certificate = Path(argv[5])
    if len(argv) == 7:
        assert sha256(certificate.read_bytes()).hexdigest() == (
            "a3583257eb6d8cdbaf2956b8bf665d2b2d54facb8fae6a07e168f939029c2494"
        ), "expected the original R137 size_budget certificate"
    output["R137_size_budget"] = check_r137(certificate)
    if len(argv) == 7:
        cells = read_repair_support(Path(argv[6]))
        r137 = output["R137_size_budget"]
        baseline = check_first_five_repair(r137, cells, interpolate=False)
        improved = check_first_five_repair(r137, cells, interpolate=True)
        assert Fraction(improved["charged_miss_lower_at_size_cap"]) > Fraction(
            baseline["charged_miss_lower_at_size_cap"]
        )
        output["R213_first_five_repair"] = baseline
        output["R217_first_five_repair"] = improved
print(json.dumps(output, indent=2, allow_nan=False))
