"""Rational certificate for stationary windows and a cap-41 Fourier boundary."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path
import json
import sys

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
if len(sys.argv) != 2:
    raise SystemExit("Usage: python3 -I -B verify.py stationary-cap41-native.py")
kernel = Path(sys.argv[1])
assert sha256(kernel.read_bytes()).hexdigest() == (
    "e3f810b14612eeb84230829b1c68556088527193056ecb90bb387b559722d74c"
)
K = run_path(kernel)
I, log, M = K["I"], K["log"], K["M"]
assert Q(1, 25) < M.lo and M.hi < Q(1, 20)
cusp = (K["GAMMA"] - 1 + log(2 * K["PI"])) / 2
assert 0 < cusp.lo and cusp.hi < 1
quad = (7 - M) / 8
cap = 41
limits = (
    (21, Q(99, 10**10), Q(5319, 20_000_000)),
    (22, Q(1, 1000), Q(3, 500)),
)
boundary_lo = Q(2659, 10**7)
boundary_hi = limits[0][2]
zeros = tuple(sorted(map(Q, (
    "1/4", "3/7", "5/13", "1/14", "5/17", "10/21", "11/23",
    "4/25", "3/26", "8/27", "2/29", "5/31", "12/31", "7/34",
    "4/35", "16/37", "13/38", "8/39", "10/39", "1/41", "14/41",
))))
frequencies = (Q(0), *sorted(
    Q(h, p) for p in range(2, cap + 1) for h in range(1, p//2 + 1)
    if gcd(h, p) == 1
))
assert len(frequencies) == 266
assert zeros[0] == frequencies[1]
assert all(frequencies.index(b) == frequencies.index(a) + 1
           for a, b in zip(zeros[1::2], zeros[2::2]))
assert set(x for x in zeros if x.denominator == 41) == {Q(1, 41), Q(14, 41)}

cosines = {phase: K["cos_at_root"](phase.numerator, phase.denominator)
           for phase in frequencies if phase}
cosines[Q(0)] = I(1)
def cosine(phase):
    phase %= 1
    return cosines[min(phase, 1 - phase)]

log_lag = [log(I(j)) for j in range(1, 24)]
def abs_upper(interval):
    return max(abs(interval.lo), abs(interval.hi))

def pairing(row, lo, hi, log_corner=None, step_corner=None):
    """An enclosure on a rectangle or on one of its four corners."""
    step = I(lo/cap, hi/cap) if step_corner is None else I(step_corner/cap)
    log_step = I(lo/cap, hi/cap) if log_corner is None else I(log_corner/cap)
    common = log(1 / log_step) / 2 - cusp
    row = [K["box"](w) for w in row]
    assert 0 < lo <= hi and len(row)*hi/cap <= Q(1, 250)
    affine = sum((j*w for j, w in enumerate(row, 1)), I(0))
    second = sum((j*j*w for j, w in enumerate(row, 1)), I(0))
    fixed = sum((-j*w*log_lag[j-1]/2 for j, w in enumerate(row, 1)), I(0))
    third = sum(j**3 * abs_upper(w) for j, w in enumerate(row, 1))
    error = (hi/cap)**2 * (Q(2, 5) + log(I(cap/lo)).hi/48) * third
    return affine*common + second*step*quad + fixed + I(-error, error)

data = json.loads(Path(__file__).with_name("words.json").read_text())
words = data["words"]
assert len(words) == 70 and len(data["bases"]) == len(limits)
doubled = tuple(tuple(tuple(int(2*v) for v in row) for row in g)
                for g in K["LETTERS"])
assert len(set(doubled)) == 65
cycles = []
for seed, letters in words:
    assert gcd(*seed) == 1 and 2 <= len(letters) <= cap
    start = tuple(2*v for v in seed)
    current, cycle = start, []
    for letter in letters:
        assert 0 <= letter < len(doubled)
        cycle.append(current)
        values = K["apply"](doubled[letter], current)
        assert all(t % 2 == 0 for t in values)
        current = tuple(t//2 for t in values)
    assert current == start
    cycles.append(cycle)

def verify_guard(cycles):
    addresses = K["tags"]()
    states, rows = [], []
    for cycle, (_, letters) in zip(cycles, words):
        tags = [next(addresses) for _ in cycle]
        off = len(states)
        for j, v in enumerate(cycle):
            k = (j+1) % len(cycle)
            states.append(tuple(tags[j]*x for x in v))
            rows.append((tags[k], 2*tags[j], letters[j], off+k))
    const = len(states)
    states.append((1, 0, 0, 0))
    rows.append((1, 2, 0, const))
    assert const == 1583 and len(states) == len(set(states))
    for i, state in enumerate(states):
        good = []
        for j, (num, den, g, nxt) in enumerate(rows):
            output = tuple(num*v for v in K["apply"](doubled[g], state))
            if all(v % den == 0 for v in output):
                good.append(j)
                if j == i:
                    assert tuple(v//den for v in output) == states[nxt]
        assert good == ([i, const] if i < const else [const])

def deficit(cycle, lag):
    p = len(cycle)
    s = sum(v*v for v in cycle[0])
    assert s > 0 and all(sum(v*v for v in row) == s for row in cycle)
    return Q(sum(sum((u-v)**2 for u, v in zip(row, cycle[(j+lag) % p]))
                 for j, row in enumerate(cycle)), 2*p*s)

def checked_inverse(matrix):
    size = len(matrix)
    inverse = K["inverse"](matrix)
    assert all(sum(matrix[i][k]*inverse[k][j] for k in range(size)) == int(i == j)
               for i, j in product(range(size), repeat=2))
    return inverse


verify_guard(cycles)
frontier_basis = (5, 27, 30, 31, 32, 33, 35, 36, 39, 40, 42, 43, 44, 45, 47, 52, 60, 61, 62, 63, 64, 68)
frontier_indices = range(1, 23)
columns = [[deficit(cycle, j) for j in frontier_indices] for cycle in cycles]
frontier_inverse = checked_inverse([
    [columns[index][j - 1] for index in frontier_basis] for j in frontier_indices
])
crossing_coordinate = 9
normal = frontier_inverse[crossing_coordinate]
support_values = [sum(a*b for a, b in zip(normal, column)) for column in columns]
assert min(support_values[:69]) == 0 and support_values[:69].count(0) == 24
assert support_values[frontier_basis[crossing_coordinate]] == 1
assert words[69] == [[0, 1, 0, 0], [37, 21, 34, 28, 28, 64, 10]]
assert columns[69] == [Q(x, 7) for x in (6, 6, 10, 10, 6, 6, 0)*3 + (6,)]
assert support_values[69] == Q(-36476255753559648716421605715, 10113744927682684630050524438)

frontier_lo, frontier_hi = Q("0.00084685"), Q("0.0008469")
ramp = -sum(j*y for j, y in enumerate(normal, 1))
derivative_error = Q(2, cap) * sum(j*j*abs(y) for j, y in enumerate(normal, 1))
assert ramp / (2 * frontier_hi) > derivative_error
assert pairing(normal, frontier_lo, frontier_lo).hi < Q("-0.001")
assert pairing(normal, frontier_hi, frontier_hi).lo > Q("0.004")
for log_end, step_end in product((frontier_lo, frontier_hi), repeat=2):
    weights = [pairing(row, frontier_lo, frontier_hi, log_end, step_end)
               for row in frontier_inverse]
    assert min(w.lo for i, w in enumerate(weights) if i != crossing_coordinate) > 0
    assert sum(w.hi for w in weights)*frontier_hi/(cap*M.lo) < 1
print(f"First 69-word match: the unique root in ({frontier_lo}, {frontier_hi}).")

extension_lo = Q("0.00084665")
added_coordinates = [sum(a*b for a, b in zip(row, columns[69]))
                     for row in frontier_inverse]
for log_end, step_end in product((extension_lo, frontier_hi), repeat=2):
    extra = Q("0.038") if log_end == extension_lo else Q("0.014")
    weights = [pairing(row, extension_lo, frontier_hi, log_end, step_end) - extra*u
               for row, u in zip(frontier_inverse, added_coordinates)]
    assert min(w.lo for w in weights) > Q(1, 1000)
    assert (extra + sum(w.hi for w in weights))*frontier_hi/(cap*M.lo) < Q(1, 40)
print(f"One table matches 23 stations for {extension_lo} <= T <= {frontier_hi}.")

def exact_pairings(rows, span):
    # Combine the shared log(2*pi) and gamma terms before bounding them.
    spacing = span/cap
    exp = K["exp"]
    terms = []
    for j in frontier_indices:
        t = I(j*spacing)
        q, ep, em = exp(-t), exp(t/2), exp(-t/2)
        trivial = 1-(1+1/q)*log(1+q)/2+(1/q-1)*log(1-q)/2
        terms.append((2-ep*(1-t)-em*trivial, em-1, 1-ep))
    log2pi = log(2*K["PI"])
    values = []
    for row in rows:
        core, log_weight, gamma_weight = (
            sum((v*term[i] for v, term in zip(row, terms)), I(0))
            for i in range(3)
        )
        values.append((core+log2pi*log_weight-K["LN2"]*sum(row)
                       +K["GAMMA"]*gamma_weight)/spacing)
    return values


table_basis = (5, 27, 30, 31, 32, 33, 35, 36, 39, 40, 69,
               43, 44, 45, 47, 52, 60, 61, 62, 63, 68, 42)
table_inverse = checked_inverse([[columns[k][j-1] for k in table_basis]
                                 for j in frontier_indices])
table_row = table_inverse[-1]
table_scale = -sum(j*v for j, v in enumerate(table_row, 1))
assert table_scale > 0
table_normal = [v/table_scale for v in table_row]
table_support = [sum(v*d for v, d in zip(table_normal, column)) for column in columns]
assert min(table_support) == 0 and table_support.count(0) == 24
assert table_support[table_basis[-1]] == 1/table_scale
table_lo = Q("0.0008465912915")
table_hi = Q("0.0008465921027")
assert 0 < table_lo < table_hi < extension_lo
assert Q(2, cap)*sum(j*j*abs(v) for j, v in enumerate(table_normal, 1)) < 38
assert 1/(2*extension_lo) > 38
assert exact_pairings([table_normal], table_lo)[0].hi < 0
assert exact_pairings([table_normal], table_hi)[0].lo > 0
witness = exact_pairings(table_inverse, table_hi)
assert min(v.lo for v in witness) > Q(1, 10**10)
assert sum(v.hi for v in witness)*table_hi/(cap*M.lo) < Q(9, 500)
bridge_weights = [pairing(row, table_lo, extension_lo) for row in table_inverse]
assert min(v.lo for v in bridge_weights[:-1]) > 0
assert sum(max(0, v.hi) for v in bridge_weights)*extension_lo/(cap*M.lo) < Q(1, 40)
print(f"First 70-word match: the unique root in ({table_lo}, {table_hi}).")

bridge_low = (0, 1, 28, 29, 30, 31, 32, 33, 35, 36, 37, 38, 39, 41, 42, 43, 44, 45, 46, 47, 53, 58)
bridge_high = (0, 1, *range(28, 48))
retimed_bases = (
    (1, 5, 27, 30, 31, 32, 33, 35, 36, 39, 40, 43, 45, 47, 52, 53, 60, 62, 63, 65, 66, 68),
    (5, 27, 30, 31, 32, 33, 35, 36, 39, 40, 43, 45, 47, 52, 60, 61, 62, 63, 64, 65, 66, 68),
    (5, 26, 27, 30, 31, 32, 34, 36, 39, 40, 41, 42, 43, 44, 47, 52, 60, 61, 62, 63, 64, 68),
    (5, 26, 27, 30, 31, 32, 34, 36, 39, 40, 41, 42, 43, 44, 47, 52, 60, 61, 62, 63, 64, 68),
)
bridge_ends = (frontier_hi, *map(Q, ("0.000847", "0.0008485", "0.00096605",
                                      "0.0009661", "0.000967", "0.001")))
assert extension_lo < frontier_lo < frontier_hi == bridge_ends[0]
assert bridge_ends[-1] == limits[1][1]
bridges = tuple(zip(bridge_ends, bridge_ends[1:]))
original_windows = tuple(zip(
    limits, data["bases"], (Q(1, 40), Q(1, 500)), (Q(7, 500), Q(13, 100))
))
bridge_bases = (
    (frontier_basis,) * 4,
    (frontier_basis, frontier_basis, retimed_bases[0], retimed_bases[0]),
    retimed_bases,
    (bridge_low,) * 4,
    (bridge_low,) * 4,
    (bridge_low, bridge_low, bridge_high, bridge_high),
)
bridge_windows = tuple(
    ((22, lo, hi), bases, Q(9, 100_000), Q(1, 40))
    for (lo, hi), bases in zip(bridges, bridge_bases, strict=True)
)
for (m, lo, hi), bases, slack, max_mass in (*original_windows, *bridge_windows):
    assert len(bases) == 4
    for indices, (log_end, step_end) in zip(bases, product((lo, hi), repeat=2)):
        assert len(indices) == len(set(indices)) == m
        assert all(0 <= k < len(cycles) for k in indices)
        D = [[deficit(cycles[k], j) for k in indices] for j in range(1, m+1)]
        inverse = checked_inverse(D)
        weights = [pairing(row, lo, hi, log_end, step_end) for row in inverse]
        assert min(x.lo for x in weights) > slack
        assert sum(x.hi for x in weights)*hi/(cap*M.lo) < max_mass
    print(f"One table matches {m+1} stations for {lo} <= T <= {hi}.")

wider = K["SEPARATOR_23_WIDER"]
def separator_lower(weights, phase):
    return sum((weight*(1-cosine(j*phase)) for j, weight in enumerate(weights, 1)), I(0)).lo
assert min(separator_lower(wider, phase) for phase in frequencies[1:]) > Q(1, 2)
_, lo, hi = limits[1]
assert max(pairing(wider, lo, hi, a, b).hi for a, b in product((lo, hi), repeat=2)) < -29_000
for lo, hi in ((extension_lo, frontier_hi), *bridges):
    assert max(pairing(wider, lo, hi, a, b).hi for a, b in product((lo, hi), repeat=2)) < -3_000_000
print(f"The same lag-23 separator excludes 24 stations on [{extension_lo}, {limits[1][2]}].")

def multiply_linear(cheb, alpha, beta):
    coefficients = [I(0) for _ in range(len(cheb) + 1)]
    for j, value in enumerate(cheb):
        coefficients[j] += alpha * value
        if j == 0:
            coefficients[1] += beta * value
        else:
            coefficients[j+1] += beta * value / 2
            coefficients[j-1] += beta * value / 2
    return coefficients

# F(x) = (x-1) prod_{phase in zeros} (x-cos(2*pi*phase)).
polynomial = [I(-1), I(1)]
for phase in zeros:
    polynomial = multiply_linear(polynomial, -cosine(phase), 1)
coefficients = [-value for value in polynomial[1:]]
ramp_value = sum((j*w for j, w in enumerate(coefficients, 1)), I(0))
assert ramp_value.hi < 0
coefficients = [w/(-ramp_value) for w in coefficients]
ramp_value = sum((j*w for j, w in enumerate(coefficients, 1)), I(0))
assert ramp_value.hi < -Q(99,100)
weighted_norm = sum(j*j*abs_upper(w) for j,w in enumerate(coefficients, 1))
assert 2*weighted_norm < 1000
assert Q(99,100)/(2*boundary_hi) > Q(1000, cap)
assert pairing(coefficients, boundary_lo, boundary_lo).hi < -Q(29, 10**6)
assert pairing(coefficients, boundary_hi, boundary_hi).lo > Q(63, 10**6)

def inverse_enclosure(nodes):
    matrix = [[1-cosine(j*phase) for phase in nodes]
              for j in range(1, len(nodes)+1)]
    grid = 10**18
    midpoint = [[Q(round((x.lo+x.hi)*grid/2), grid) for x in row] for row in matrix]
    inverse = K["inverse"](midpoint)
    error = max(sum(max(abs(x.lo-y), abs(x.hi-y)) for x, y in zip(row, center))
                for row, center in zip(matrix, midpoint))
    norm = max(sum(map(abs, row)) for row in inverse)
    eta = norm*error
    assert eta < Q(1, 10**12)
    return inverse, eta/(1-eta), norm


def fourier_weights(inverse, perturbation, lo, hi):
    boxes = [pairing(row, lo, hi) for row in inverse]
    radius = perturbation*max(map(abs_upper, boxes))
    return [x+I(-radius, radius) for x in boxes]


B, perturbation, inverse_norm = inverse_enclosure(zeros)
weights = fourier_weights(B, perturbation, boundary_lo, boundary_hi)
assert min(w.lo for w in weights) > Q(1, 200)
assert sum(w.hi for w in weights)*boundary_hi/(cap*M.lo) < Q(1,100)

# The interpolation row recovers the two order-41 face weights.
order_41 = [i for i, q in enumerate(zeros) if q.denominator == 41]
assert len(order_41) == 2
row_error = len(order_41)*perturbation*inverse_norm
readout = [I(sum(B[i][j] for i in order_41))+I(-row_error, row_error)
           for j in range(len(zeros))]
assert sum(map(abs_upper, readout)) < 30
assert pairing(readout, boundary_lo, boundary_hi).lo > 31
assert sum(map(abs_upper, coefficients)) < 2
off_face = [q for q in frequencies[1:] if q not in zeros]
assert min(separator_lower(coefficients, q) for q in off_face) > Q(1,250)

def filter_leakage_bound(cosine):
    period = 41
    powers = (1, 6, 0, 1, 1, 1, 0, 2, -1, 0, 0, -1, -1, 0, -2, -1, -2, -4, -1)
    peak = Q(239, 10)
    small = Q(23, 500_000_000)
    sizes = {}
    for frequency in range(1, (period + 1) // 2):
        angle = cosine(Q(frequency, period))
        sizes[frequency] = (2 - 2 * angle.hi, 2 - 2 * angle.lo)
        assert sizes[frequency][0] > 0

    for frequency, (den_lo, den_hi) in sizes.items():
        bound = den_hi
        for step, exponent in enumerate(powers, 2):
            index = step * frequency % period
            num_lo, num_hi = sizes[min(index, period - index)]
            # Take powers in Q before any rounding. The target squares are tiny.
            if exponent < 0:
                bound *= (den_hi / num_lo) ** -exponent
            else:
                bound *= (num_hi / den_lo) ** exponent
        assert bound < (small if frequency in (1, 14) else peak) ** 2

    # verify_support.rs certifies the spatial support premise for this filter.
    minor_counts = [8**(4-k)*2**k + 48*k for k in range(5)]
    assert 4**3 * min(minor_counts) == 13_312
    rank_bounds = [determinant / ((4*period)**r * peak**(2*r - 2))
                   for r, determinant in enumerate((8, 48, 256, 13_312), 1)]
    assert min(rank_bounds) == rank_bounds[-1]
    leakage = Q(16, 10**17)
    assert (rank_bounds[-1] - small**2) / peak**2 > leakage
    return leakage

leakage = filter_leakage_bound(cosine)
previous_leakage = Q(45, 10**18)
assert leakage > Q(7, 2)*previous_leakage
assert 60*leakage < 1
assert Q(1,2)/boundary_lo + Q(1000, cap) < 2000
width = leakage/100_000
assert 2000*width < Q(63, 10**6)
assert Q(31,500) - 2000*width/leakage > Q(1,25)
assert boundary_lo/(cap*Q(1,20)*75) > Q(1,10**6)
print(f"Order-41 leakage alone certifies native exclusion width {width} beyond tau.")

# verify_order23.rs certifies the residual estimate at beta_center.
order23_node = Q(11, 23)
assert [q for q in zeros if q.denominator == 23] == [order23_node]
assert 2*order23_node.denominator > cap
beta = 2*cosine(order23_node)
beta_center = Q(-2029, 1024)
beta_error = Q(1, 2048)
assert abs_upper(beta-beta_center) < beta_error
assert -2 <= beta.lo and beta.hi < -1
window_energy_ratio = Q(1, 500_000)
assert (Q(2, 1024)-beta_error)**2 > window_energy_ratio
period_energy_ratio = 2*window_energy_ratio
order23_leakage = 3*period_energy_ratio/64

order23_index = zeros.index(order23_node)
row_error = perturbation*inverse_norm
order23_readout = [I(value)+I(-row_error, row_error) for value in B[order23_index]]
assert sum(map(abs_upper, order23_readout)) < 10
assert pairing(order23_readout, boundary_lo, boundary_hi).lo > Q(1, 10)
assert 20*order23_leakage < 1
order23_width = Q(1, 10**14)
assert 2000*order23_width < Q(63, 10**6)
margin = order23_leakage/5000-2000*order23_width
assert 2+order23_leakage/50 < 3
assert boundary_lo/(cap*Q(1, 20)) > Q(1, 10**4)
assert margin*Q(1, 10**4)/3 > Q(5, 10**16)
print(f"Order-23 residual certifies native exclusion width {order23_width} beyond tau.")

# verify_order23.rs checks two triple residuals against three
# two-step increments on every native four-letter window.
two_step_window_ratio = Q(61_440, 1024**2)
two_step_period_ratio = Q(3, 2)*two_step_window_ratio
assert two_step_period_ratio == Q(45, 512)

def two_step_residual(phase):
    doubled_cosine = 2*cosine(phase)
    error = doubled_cosine-beta_center
    return (2-doubled_cosine)*(error*error-two_step_period_ratio*(2+doubled_cosine))

def order23_readout_at(phase):
    return sum((weight*(1-cosine(j*phase))
                for j, weight in enumerate(order23_readout, 1)), I(0))

two_step_multiplier = 154
two_step_facet_bound = 6500
assert (1+two_step_multiplier*two_step_residual(order23_node)).hi < 0
for phase in off_face:
    value = order23_readout_at(phase)
    lower = separator_lower(coefficients, phase)
    assert value.hi < two_step_facet_bound*lower
    if phase.denominator == 23:
        augmented = value + two_step_multiplier*two_step_residual(phase)
        assert augmented.hi < two_step_facet_bound*lower

assert pairing(order23_readout, boundary_lo, boundary_hi).lo > Q(37, 250)
assert 2+10*Q(1, two_step_facet_bound) < 3
two_step_width = Q(1, 10**8)
assert 2000*two_step_width < Q(63, 10**6)
two_step_margin = Q(37, 250*two_step_facet_bound)-2000*two_step_width
assert two_step_margin*Q(1, 10**4)/3 > Q(9, 10**11)
print(f"Two-step residual certifies native exclusion width {two_step_width} beyond tau.")

extra_frequency = Q(1,22)
relaxed_hi = Q(3,10_000)
assert extra_frequency in off_face
assert boundary_hi < relaxed_hi
assert Q(99,100)/(2*relaxed_hi) > Q(1000, cap)
expanded, error, _ = inverse_enclosure((*zeros, extra_frequency))
weights = fourier_weights(expanded, error, boundary_lo, relaxed_hi)
assert min(w.lo for w in weights[:-1]) > Q(1,200)
assert sum(w.hi for w in weights)*relaxed_hi/(cap*M.lo) < Q(1,100)
print("Exact Fourier fits persist up to the closed endpoint T = 3/10000.")
print(f"Fourier boundary: one zero tau in ({boundary_lo},{boundary_hi}).")
print("At tau the 21 face weights are positive, including the two order-41 pairs.")
print("Arithmetic, guard and spectral checks passed.")
