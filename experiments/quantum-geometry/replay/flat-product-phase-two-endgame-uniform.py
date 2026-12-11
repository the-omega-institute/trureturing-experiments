"""Reproduce the R153 two-endgame bound using exact probability numerators."""
from bisect import bisect_right
from fractions import Fraction as F
from hashlib import sha256
from math import comb, lcm
import json

horizon, cutoff = 279, 100
theta, threshold = F(500289, 500000), F(1, 20)
anchor_floor = F(900720068887219, 18014398509481984)
s, r = F(52363, 10**9), F(13, 250000)
a, b = F(14, 125) - r, F(6, 125) + r
low, high, neutral = F(6, 125) + s, F(14, 125) - s, F(21, 25)
delta = s - r
phi = delta / (a - b)
c = (a + b) * phi
kappa = 2*c + delta
P = (low, high, neutral, F(0))
Q0 = (low-c, high, neutral, c)
U = (low-a*phi, high-b*phi, neutral, c)
Q = (low-c, high-delta, neutral-c, kappa)
G = (low-delta, high, neutral, delta)
split = (c-delta, delta, c, delta)
T = tuple(tuple(F(i == j) for j in range(4)) for i in range(3)) + (
    tuple(x/kappa for x in split),
)
assert all(min(row) >= 0 and sum(row) == 1 for row in (P, Q0, U, Q, G, *T))

def push(row, kernel):
    return tuple(sum(x*y for x, y in zip(row, column)) for column in zip(*kernel))

assert push(P, T) == P and push(Q, T) == G
assert sum(abs(x-y) for x, y in zip(Q, U))/2 == kappa-c

# The nonregular shot-278 cylinder has private z score +2 after two agrees.
anchor_cylinder_mass, target_cylinder_mass = high**2, (a*(1-phi))**2
assert str(anchor_cylinder_mass) == '12532273429883769/1000000000000000000'
assert str(target_cylinder_mass) == '3197828022267384326612961/255168676000000000000000000'
assert P[3] == 0 < G[3] == delta

# Pull back the regular-inner test for a regular prefix; earlier stars give zero.
inner = tuple(tuple(anchor_floor if i < 3 and j < 3 else F(0)
                    for j in range(4)) for i in range(4))
outer = tuple(tuple(sum(T[i][u] * inner[u][v] * T[j][v]
                        for u in range(4) for v in range(4))
                    for j in range(4)) for i in range(4))
beta = 2*c/kappa
assert beta == F(40000, 47987)
assert all(0 <= val <= 1 for row in inner + outer for val in row)
for i in range(4):
    for j in range(4):
        assert outer[i][j] == anchor_floor * beta**(int(i == 3) + int(j == 3))
    assert kappa*outer[i][3] == sum(split[j]*outer[i][j] for j in range(3))
    assert kappa*outer[3][i] == sum(split[j]*outer[j][i] for j in range(3))

def test_mean(row):
    return sum(row[i]*outer[i][j]*row[j] for i in range(4) for j in range(4))

assert test_mean(P) == anchor_floor
assert test_mean(Q) == anchor_floor*(1-delta)**2
witness = (1-c)**cutoff * (1-kappa)**(277-cutoff) * test_mean(Q)
assert witness < threshold

den = lcm(*(x.denominator for row in (P, Q0, U, Q, G) for x in row))
assert den == 15974000000000
p, q0, u, q, g = (tuple(int(x*den) for x in row[:3]) for row in (P, Q0, U, Q, G))

def numerator_groups(steps, row):
    powers = [[x**i for i in range(steps+1)] for x in row]
    for i in range(steps+1):
        remaining = steps-i
        yield [powers[0][i] * powers[1][j] * powers[2][remaining-j]
               for j in range(remaining+1)]

def multiplicities(steps, low_count):
    return [comb(steps, low_count)*comb(steps-low_count, high_count)
            for high_count in range(steps-low_count+1)]

def reverse_tails(words, mults):
    totals = [0] * (len(words)+1)
    for i in range(len(words)-1, -1, -1):
        totals[i] = totals[i+1] + words[i]*mults[i]
    return totals

# These floors locate the cut only. All selected probability mass is summed
# as exact numerators over the common denominator den**horizon.
ratio_scale = 10**34
cut = (theta * ratio_scale**2).__floor__()
suffix_steps = 277 - cutoff
assert p[1]*q[2] > p[2]*q[1]
suffixes = []
for i, (p_words, q_words) in enumerate(zip(numerator_groups(suffix_steps, p),
                                           numerator_groups(suffix_steps, q))):
    mults = multiplicities(suffix_steps, i)
    ratios = [num*ratio_scale//denom for num, denom in zip(p_words, q_words)]
    suffixes.append((p_words, q_words, ratios, reverse_tails(p_words, mults),
                     reverse_tails(q_words, mults)))

# The high and neutral likelihood ratios are the same on Q0 and G.
assert (p[1], p[2]) == (q0[1], q0[2]) == (g[1], g[2])
first_rows = ((p[0], q0[0]), (p[1]+p[2], q0[1]+q0[2]))
end_rows = []
for low_count in range(3):
    rest = (p[1]+p[2])**(2-low_count)
    end_rows.append((p[0]**low_count * rest, g[0]**low_count * rest, comb(2, low_count)))

p_support = q_support = 0
terms = boundary_checks = 0
prefix_steps = cutoff-1
for i, (p_words, u_words) in enumerate(zip(numerator_groups(prefix_steps, p),
                                           numerator_groups(prefix_steps, u))):
    for num, denom, mult in zip(p_words, u_words, multiplicities(prefix_steps, i)):
        for p_first, q_first in first_rows:
            for p_end, q_end, end_mult in end_rows:
                p_prefix, q_prefix = num*p_first*p_end, denom*q_first*q_end
                prefix_ratio = p_prefix*ratio_scale//q_prefix
                floor_cut = cut//prefix_ratio
                p_suffix_total = q_suffix_total = 0
                for p_words_s, q_words_s, ratios, p_tails, q_tails in suffixes:
                    start = bisect_right(ratios, floor_cut)
                    while start and (prefix_ratio+1)*(ratios[start-1]+1) > cut:
                        below = start-1
                        boundary_checks += 1
                        if (p_prefix*p_words_s[below]*theta.denominator <=
                                q_prefix*q_words_s[below]*theta.numerator):
                            break
                        start -= 1
                    if start < len(ratios):
                        terms += 1
                        p_suffix_total += p_tails[start]
                        q_suffix_total += q_tails[start]
                p_support += p_prefix*mult*end_mult*p_suffix_total
                q_support += q_prefix*mult*end_mult*q_suffix_total

common_denominator = den**horizon
anchor_tail = F(p_support, common_denominator)
proxy_tail = F(q_support, common_denominator)
positive_part = anchor_tail - theta*proxy_tail
assert positive_part > 0

def cap_tail(n, prob):
    num, den = prob.numerator, prob.denominator
    return F(sum(comb(n,j)*num**j*(den-num)**(n-j) for j in range(17, n+1)), den**n)

cap_penalty = (kappa-c)*sum(cap_tail(n, high) + cap_tail(n, low)
                            for n in range(17, cutoff))
risk_lower = (anchor_floor-positive_part)/theta-cap_penalty

def enclosure(value):
    scaled = 10**24*value
    return [scaled.__floor__(), scaled.__ceil__()]

def integer_sha256(value):
    assert value > 0
    return sha256(value.to_bytes((value.bit_length()+7)//8, 'big')).hexdigest()

def fraction_hash(value):
    return {
        'numerator': integer_sha256(value.numerator),
        'denominator': integer_sha256(value.denominator),
    }

assert enclosure(risk_lower) == [49969079787728363637450, 49969079787728363637451]
assert enclosure(witness) == [49976131007116463944764, 49976131007116463944765]
assert enclosure(positive_part) == [1411095635027924463, 1411095635027924464]
assert enclosure(cap_penalty) == [634582757849171379, 634582757849171380]
assert boundary_checks == 0 and terms == 5393398

print(json.dumps({
    'K': cutoff, 'theta': str(theta), 'grid': 10**24,
    'source_rows': {name: list(map(str, row)) for name, row in
                    [('P', P), ('Q0', Q0), ('U', U), ('Q', Q), ('G', G)]},
    'split': [list(map(str, row)) for row in T],
    'witness_terminal_matrix_for_regular_prefix': [list(map(str, row)) for row in outer],
    'witness_anchor_mean': str(test_mean(P)),
    'witness_proxy_mean_enclosure': enclosure(witness),
    'witness_gap_to_threshold': enclosure(threshold-witness),
    'bound': enclosure(risk_lower),
    'gap_to_threshold': enclosure(threshold-risk_lower),
    'positive_part': enclosure(positive_part),
    'anchor_positive_tail': enclosure(anchor_tail),
    'proxy_positive_tail': enclosure(proxy_tail),
    'cap_penalty': enclosure(cap_penalty),
    'summed_prefix_suffix_cells': terms,
    'exact_boundary_comparisons': boundary_checks,
    'reduced_fraction_sha256_unsigned_big_endian': {
        'positive_part': fraction_hash(positive_part),
        'cap_penalty': fraction_hash(cap_penalty),
        'risk_lower': fraction_hash(risk_lower),
        'witness_proxy_mean': fraction_hash(witness),
    },
}, indent=2, sort_keys=True))
