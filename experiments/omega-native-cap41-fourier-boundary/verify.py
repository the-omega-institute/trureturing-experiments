"""Rational certificate for two stationary windows and a cap-41 Fourier boundary."""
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
assert len(words) == 60 and len(data["bases"]) == len(limits)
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
    assert const == 1414 and len(states) == len(set(states))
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

verify_guard(cycles)
for (m, lo, hi), bases, slack, max_mass in zip(
        limits, data["bases"], (Q(1, 40), Q(1, 500)), (Q(7, 500), Q(13, 100))):
    assert len(bases) == 4
    for indices, (log_end, step_end) in zip(bases, product((lo, hi), repeat=2)):
        assert len(indices) == len(set(indices)) == m
        assert all(0 <= k < len(cycles) for k in indices)
        D = [[deficit(cycles[k], j) for k in indices] for j in range(1, m+1)]
        inverse = K["inverse"](D)
        assert all(sum(D[i][k]*inverse[k][j] for k in range(m)) == int(i == j)
                   for i, j in product(range(m), repeat=2))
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
print("The same lag-23 separator excludes 24 stations on [1/1000,3/500].")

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
assert Q(99,100)/(2*boundary_hi) > 1000/cap
assert pairing(coefficients, boundary_lo, boundary_lo).hi < -Q(29, 10**6)
assert pairing(coefficients, boundary_hi, boundary_hi).lo > Q(63, 10**6)

fourier = [[1-cosine(j*phase) for phase in zeros] for j in range(1, 22)]
grid = 10**18
midpoint = [[Q(round((a.lo + a.hi)*grid/2),grid) for a in row] for row in fourier]
B = K["inverse"](midpoint)
matrix_error = max(sum(max(abs(a.lo-b),abs(a.hi-b)) for a,b in zip(r,s))
                   for r,s in zip(fourier,midpoint))
inverse_norm = max(sum(map(abs,row)) for row in B)
eta = inverse_norm*matrix_error
assert eta < Q(1,10**12)
weights = [pairing(row, boundary_lo, boundary_hi) for row in B]
radius = eta/(1-eta)*max(map(abs_upper,weights))
assert min(w.lo for w in weights)-radius > Q(1,200)
assert sum(w.hi+radius for w in weights)*boundary_hi/(cap*M.lo) < Q(1,100)

# The first 22 positive-degree Chebyshev polynomials determine the normal.
# Adding an allowed node outside the facet gives an invertible 22x22 loss
# matrix, by the Vandermonde argument in the proof.
extra_frequency = Q(1,2)
assert extra_frequency not in zeros and extra_frequency in frequencies
print(f"Fourier boundary: one zero tau in ({boundary_lo},{boundary_hi}).")
print("At tau the 21 face weights are positive, including the two order-41 pairs.")
print("Original replay and all new exact checks passed.")
