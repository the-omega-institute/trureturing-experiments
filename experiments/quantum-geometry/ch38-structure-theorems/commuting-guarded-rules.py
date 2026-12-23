"""Finite replay for commuting-guarded-rules.md: when guarded counter rules commute.

A rule is a pair (a, d) of vectors of natural numbers.  It is enabled at a state s when
d <= s in every register; it then sends s to s - d + a.  The total map T of a rule fires it
when it is enabled and returns s otherwise.

The program compares each statement of the note with a direct simulation of the rules:

  Part 1  the commutation criterion for arbitrary guards, and for reduced rules
  Part 2  firing sequences of commuting families: counts, end states, words, parallel rounds
  Part 3  the converse: the predicted end state halts everywhere exactly for commuting programs
  Part 4  programs that are schedule independent although their rules do not commute
  Part 5  the functions computed by commuting programs
  Part 6  the numerical examples printed in sections 38.40 and 38.41 of the book

Whether two rules with entries <= E commute is decided exactly by the states in [0, 2E]^n:
every comparison d <= s and d <= s + delta has the same truth value in a register holding 2E
as in a register holding more.  All other parts cover the finite ranges named in the labels.
"Sample" marks pseudo-random cases from a fixed generator.  Standard library only, no input.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/commuting-guarded-rules.py
"""

import itertools
import sys
from math import factorial, gcd

FAILURES = 0
CHECKS = 0
INF = float("inf")


def check(label, got, expected):
    global FAILURES, CHECKS
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


def registers(n):
    return "1 register" if n == 1 else "%d registers" % n


class Generator:
    """64-bit linear congruential generator, so that samples do not depend on the Python version."""

    def __init__(self, seed):
        self.state = seed

    def below(self, n):
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) % 2 ** 64
        return (self.state >> 33) % n

    def between(self, low, high):
        return low + self.below(high - low + 1)

    def choice(self, items):
        return items[self.below(len(items))]

    def shuffled(self, items):
        items = list(items)
        for i in range(len(items) - 1, 0, -1):
            j = self.below(i + 1)
            items[i], items[j] = items[j], items[i]
        return items


# ---------------------------------------------------------------------------
# Rules and states
# ---------------------------------------------------------------------------

def leq(x, y):
    return all(p <= q for p, q in zip(x, y))


def displacement(rule):
    return tuple(p - q for p, q in zip(*rule))


def fire(rule, s):
    return tuple(z - q + p for z, p, q in zip(s, rule[0], rule[1]))


def total(rule, s):
    return fire(rule, s) if leq(rule[1], s) else s


def box(n, top):
    return itertools.product(range(top + 1), repeat=n)


def all_rules(n, entry):
    vectors = list(box(n, entry))
    return [(a, d) for a in vectors for d in vectors]


def reduced_rules(n, entry):
    """All rules with a_i d_i = 0, the trivial rule (0, 0) included."""
    return [(tuple(max(x, 0) for x in v), tuple(max(-x, 0) for x in v))
            for v in itertools.product(range(-entry, entry + 1), repeat=n)]


def commute(r, q, states):
    return all(total(r, total(q, s)) == total(q, total(r, s)) for s in states)


def criterion_general(r, q):
    (a, d), (b, e) = r, q
    x, y = displacement(r), displacement(q)
    n = range(len(a))
    if not any(x) or not any(y):
        return True
    if x == y and all(d[i] == e[i] for i in n if x[i]):
        return True
    return (all(e[i] <= min(a[i], d[i]) for i in n if x[i])
            and all(d[i] <= min(b[i], e[i]) for i in n if y[i]))


def conflicts(r, q):
    """supp d n supp d',  supp a n supp d',  supp a' n supp d."""
    (a, d), (b, e) = r, q
    return [i for i in range(len(a)) if (d[i] and e[i]) or (a[i] and e[i]) or (b[i] and d[i])]


def pairwise(program, test):
    return all(test(r, q) for r, q in itertools.combinations(program, 2))


# ---------------------------------------------------------------------------
# Part 1. The commutation criterion
# ---------------------------------------------------------------------------

for n, entry in ((1, 9), (2, 2), (2, 3), (3, 1)):
    rules = all_rules(n, entry)
    states = list(box(n, 2 * entry))
    pairs = wrong = commuting = 0
    for r, q in itertools.combinations_with_replacement(rules, 2):
        truth = commute(r, q, states)
        pairs += 1
        commuting += truth
        wrong += truth != criterion_general(r, q)
    check("(1) arbitrary guards, %s, entries <= %d: the criterion is right for all %d pairs, %d of which commute"
          % (registers(n), entry, pairs, commuting), wrong, 0)

for n, entry in ((1, 6), (2, 2)):
    rules = all_rules(n, entry)
    states = list(box(n, 2 * entry))
    wrong = 0
    for r, q in itertools.product(rules, repeat=2):
        x = displacement(r)
        both = [s for s in states if leq(r[1], s)]
        never_disables = all(leq(q[1], fire(r, s)) for s in both if leq(q[1], s))
        never_enables = all(leq(q[1], s) for s in both if leq(q[1], fire(r, s)))
        wrong += never_disables != all(q[1][i] <= r[0][i] for i in range(n) if x[i] < 0)
        wrong += never_enables != all(q[1][i] <= r[1][i] for i in range(n) if x[i] > 0)
    check("Lemma 1, %s, entries <= %d: 'never disables' and 'never enables' are characterised correctly "
          "for all %d ordered pairs" % (registers(n), entry, len(rules) ** 2), wrong, 0)

for n, entry in ((1, 8), (2, 3), (3, 1), (3, 2)):
    rules = reduced_rules(n, entry)
    states = list(box(n, 2 * entry))
    pairs = wrong = commuting = witnesses = agree = 0
    for r, q in itertools.combinations_with_replacement(rules, 2):
        truth = commute(r, q, states)
        clash = conflicts(r, q)
        pairs += 1
        commuting += truth
        wrong += truth != (r == q or not clash)
        if r != q:
            for i in clash:
                s = tuple(x + y - (l == i) for l, (x, y) in enumerate(zip(r[1], q[1])))
                witnesses += 1
                agree += min(s) < 0 or total(r, total(q, s)) == total(q, total(r, s))
    check("(2) reduced rules, %s, entries <= %d: the conflict set decides all %d pairs, %d of which commute"
          % (registers(n), entry, pairs, commuting), wrong, 0)
    check("(2) reduced rules, %s, entries <= %d: the two orders differ at all %d states d + d' - e_i"
          % (registers(n), entry, witnesses), agree, 0)


def fraction_map(a, d, value):
    return value // d * a if value % d == 0 else value


fractions = [(a, d) for a in range(1, 15) for d in range(1, 15) if gcd(a, d) == 1]
pairs = commuting = wrong = witnesses = agree = 0
for (a, d), (b, e) in itertools.combinations_with_replacement(fractions, 2):
    product = gcd(d, e) * gcd(a, e) * gcd(b, d)
    pairs += 1
    if (a, d) == (b, e) or product == 1:
        commuting += 1
        wrong += any(fraction_map(a, d, fraction_map(b, e, m)) != fraction_map(b, e, fraction_map(a, d, m))
                     for m in range(1, 2 * d * e + 1))
    else:
        for p in (2, 3, 5, 7, 11, 13):
            if product % p == 0:
                m = d * e // p
                witnesses += 1
                agree += fraction_map(a, d, fraction_map(b, e, m)) == fraction_map(b, e, fraction_map(a, d, m))
check("(2) integer form, A, D <= 14: the %d of %d pairs that meet the gcd condition commute on 1..2DD'"
      % (commuting, pairs), wrong, 0)
check("(2) integer form, A, D <= 14: for the other pairs the two orders differ at all %d integers DD'/p"
      % witnesses, agree, 0)

rules = reduced_rules(3, 1)
ordered = [(r, q) for r in rules for q in rules if r == q or not conflicts(r, q)]
overlap = [(r, q) for r, q in ordered if any((r[0][i] or r[1][i]) and (q[0][i] or q[1][i]) for i in range(3))]
check("(2) reduced rules, 3 registers, entries <= 1: 235 of 729 ordered pairs commute", len(ordered), 235)
check("(2) in 110 of these 235 pairs the full supports meet, so disjoint supports are not necessary", len(overlap), 110)


# ---------------------------------------------------------------------------
# Part 2. Firing sequences of a commuting family
# ---------------------------------------------------------------------------

def maximal_count(rule, s):
    """k(s) for an arbitrary guarded rule with nonzero displacement."""
    if not leq(rule[1], s):
        return 0
    x = displacement(rule)
    bounds = [(s[i] - rule[1][i]) // -x[i] for i in range(len(s)) if x[i] < 0]
    return 1 + min(bounds) if bounds else INF


def quotient(rule, s):
    """k(s) for a reduced rule with d != 0: the least floor(s_i / d_i)."""
    return min(s[i] // rule[1][i] for i in range(len(s)) if rule[1][i])


def moved(program, s, counts):
    out = list(s)
    for rule, c in zip(program, counts):
        for i, x in enumerate(displacement(rule)):
            out[i] += c * x
    return tuple(out)


def multinomial(counts):
    value = factorial(sum(counts))
    for c in counts:
        value //= factorial(c)
    return value


def firable_words(program, s, longest):
    """{letter counts: number of firable words}, and the counts after which no rule is enabled.

    The state reached by a word depends only on its letter counts, so words are counted level
    by level from the empty word."""
    m = len(program)
    level = {(0,) * m: 1}
    found, halted = dict(level), []
    for _ in range(longest + 1):
        following = {}
        for counts, number in level.items():
            state = moved(program, s, counts)
            live = [j for j in range(m) if leq(program[j][1], state)]
            if not live:
                halted.append(counts)
            for j in live:
                key = counts[:j] + (counts[j] + 1,) + counts[j + 1:]
                following[key] = following.get(key, 0) + number
        level = following
        found.update(level)
    return found, halted


def words_as_predicted(program, s, ks, longest):
    """Firable words are exactly the words with |w|_j <= k_j; they halt exactly at the counts k_j."""
    bound = sum(ks)
    reach = min(bound, longest)
    found, halted = firable_words(program, s, reach)
    predicted = {c: multinomial(c)
                 for c in itertools.product(*[range(min(k, reach + 1) + 1) for k in ks]) if sum(c) <= reach + 1}
    return found == predicted and halted == ([tuple(ks)] if bound <= longest else [])


def commuting_families(rules, states, largest, same_displacement=False):
    """Families of distinct, pairwise commuting rules, found by simulation, not by the criterion."""
    m = len(rules)
    good = {(i, j) for i, j in itertools.combinations(range(m), 2)
            if (same_displacement or displacement(rules[i]) != displacement(rules[j]))
            and commute(rules[i], rules[j], states)}
    layer = [(i,) for i in range(m)]
    families = list(layer)
    for _ in range(largest - 1):
        layer = [f + (j,) for f in layer for j in range(f[-1] + 1, m) if all((i, j) in good for i in f)]
        families += layer
    return [[rules[i] for i in f] for f in families]


for n, entry, top in ((1, 4, 9), (2, 2, 4)):
    rules = [r for r in all_rules(n, entry) if any(displacement(r))]
    families = commuting_families(rules, list(box(n, 2 * entry)), 3)
    finite = infinite = wrong = 0
    for program in families:
        for s in box(n, top):
            ks = [maximal_count(r, s) for r in program]
            finite += sum(ks) < INF
            infinite += sum(ks) == INF
            wrong += not words_as_predicted(program, s, ks, 9 if sum(ks) < INF else 5)
    check("(3a) arbitrary guards, %s, entries <= %d, states [0,%d]^%d: firable and maximal words as stated for "
          "%d commuting families of 1 to 3 rules, %d cases with K finite and %d with K infinite"
          % (registers(n), entry, top, n, len(families), finite, infinite), wrong, 0)

source, sink = ((1, 0), (0, 0)), ((0, 0), (0, 1))
check("(3a) K infinite: X from nothing and A to nothing commute", commute(source, sink, list(box(2, 2))), True)
check("(3a) K infinite: at A = 1 the counts are infinity and 1",
      [maximal_count(source, (0, 1)), maximal_count(sink, (0, 1))], [INF, 1])
check("(3a) K infinite: the second rule is still enabled after 50 firings of the first, so an infinite "
      "sequence can omit it", leq(sink[1], moved([source, sink], (0, 1), (50, 0))), True)

wrong = cases = 0
rules = [r for r in all_rules(2, 2) if any(displacement(r))]
states = list(box(2, 4))
for program in commuting_families(rules, states, 3, True):
    classes = {}
    for j, r in enumerate(program):
        classes.setdefault(displacement(r), []).append(j)
    if len(classes) == len(program):
        continue
    for s in box(2, 3):
        ks = [maximal_count(r, s) for r in program]
        found, _ = firable_words(program, s, 5)
        predicted = {}
        for c in itertools.product(range(7), repeat=len(program)):
            if (sum(c) <= 6 and all(k or not x for k, x in zip(ks, c))
                    and all(sum(c[j] for j in js) <= max(ks[j] for j in js) for js in classes.values())):
                predicted[c] = multinomial(c)
        cases += 1
        wrong += found != predicted
check("Remark on equal displacements, 2 registers, entries <= 2: firable words up to length 6 as stated in %d cases"
      % cases, wrong, 0)

rng = Generator(3841)
for n, entry, top in ((1, 5, 14), (2, 3, 7), (3, 1, 4)):
    rules = [r for r in reduced_rules(n, entry) if any(r[1])]
    families = commuting_families(rules, list(box(n, 2 * entry)), 3)
    cases = bad_k = bad_words = bad_length = bad_total = bad_joint = bad_rounds = 0
    for program in families:
        for s in box(n, top):
            cases += 1
            ks = [quotient(r, s) for r in program]
            end = moved(program, s, ks)
            bad_k += ks != [maximal_count(r, s) for r in program]
            bad_length += sum(ks) > sum(s)
            if sum(ks) <= 9:
                bad_words += not words_as_predicted(program, s, ks, 9)
            word = [rng.below(len(program)) for _ in range(rng.below(13))]
            state = s
            for j in word:
                state = total(program[j], state)
            used = [min(word.count(j), k) for j, k in enumerate(ks)]
            bad_total += state != moved(program, s, used)
            bad_total += (state == end) != all(word.count(j) >= k for j, k in enumerate(ks))
            state, rounds = s, 0
            while True:
                live = [r for r in program if leq(r[1], state)]
                if not live:
                    break
                bad_joint += any(sum(r[1][i] for r in live) > state[i] for i in range(n))
                for r in live:
                    state = fire(r, state)
                rounds += 1
            bad_rounds += state != end or rounds != max(ks)
    tag = "(3b) reduced rules, %s, entries <= %d: " % (registers(n), entry)
    check(tag + "both formulas for k_j agree, %d commuting families, %d cases" % (len(families), cases), bad_k, 0)
    check(tag + "K is at most the sum of the registers", bad_length, 0)
    check(tag + "firable and maximal words as stated whenever K <= 9", bad_words, 0)
    check(tag + "one sample word of total maps per case ends as stated", bad_total, 0)
    check(tag + "all enabled rules can always fire jointly", bad_joint, 0)
    check(tag + "greedy rounds halt in F(s) after max k_j rounds", bad_rounds, 0)


def fewest_rounds(program, s):
    """Breadth-first search over all strategies in which a round is a word without repeated letters."""
    frontier, rounds = {s}, 0
    while True:
        if any(not any(leq(r[1], t) for r in program) for t in frontier):
            return rounds
        following = set()
        for t in frontier:
            stack = [(t, frozenset())]
            while stack:
                state, used = stack.pop()
                if used:
                    following.add(state)
                for j, r in enumerate(program):
                    if j not in used and leq(r[1], state):
                        stack.append((fire(r, state), used | {j}))
        frontier, rounds = following, rounds + 1


families = commuting_families([r for r in reduced_rules(3, 1) if any(r[1])], list(box(3, 2)), 3)
cases = wrong = 0
for program in families:
    for s in box(3, 3):
        cases += 1
        wrong += fewest_rounds(program, s) != max(quotient(r, s) for r in program)
check("(3b) reduced rules, 3 registers, entries <= 1, states [0,3]^3: max k_j is the least number of rounds over "
      "all strategies with each rule at most once per round, %d cases" % cases, wrong, 0)

r, q = ((1, 0), (2, 0)), ((1, 1), (1, 2))
check("(3b) joint firing needs reduced rules: 2x -> x and x + 2y -> x + y commute", commute(r, q, list(box(2, 4))), True)
check("(3b) both are enabled at (2, 2) but their guards add up to (3, 2)",
      (leq(r[1], (2, 2)), leq(q[1], (2, 2)), tuple(x + y for x, y in zip(r[1], q[1]))), (True, True, (3, 2)))


def random_commuting_program(rng):
    """Disjoint nonempty denominators, numerators supported on the remaining registers."""
    while True:
        n, m = rng.between(3, 8), rng.between(1, 4)
        owner = [rng.below(m + 1) for _ in range(n)]
        if all(j in owner for j in range(m)):
            return n, [(tuple(rng.below(4) if owner[i] == m else 0 for i in range(n)),
                        tuple(rng.between(1, 3) if owner[i] == j else 0 for i in range(n))) for j in range(m)]


wrong = 0
for _ in range(500):
    n, program = random_commuting_program(rng)
    s = tuple(rng.below(13) for _ in range(n))
    ks = [quotient(r, s) for r in program]
    state, steps = s, 0
    while True:
        live = [r for r in program if leq(r[1], state)]
        if not live:
            break
        state, steps = fire(rng.choice(live), state), steps + 1
    wrong += state != moved(program, s, ks) or steps != sum(ks)
check("(3b) sample of 500 commuting programs on 3 to 8 registers: a random schedule halts in F(s) after K steps",
      wrong, 0)


# ---------------------------------------------------------------------------
# Part 3. The converse
# ---------------------------------------------------------------------------

def predicted_end_halts(program, s):
    """Condition (e) at s: F(s) is a state and no rule is enabled there."""
    end = moved(program, s, [quotient(r, s) for r in program])
    return min(end) >= 0 and not any(leq(r[1], end) for r in program)


def maximal_sequences(program, s):
    """None if some firing sequence from s is infinite, else (number of maximal sequences,
    set of pairs (letter counts, end state)).

    A path that reaches a state >= an earlier state can be repeated for ever, and every infinite
    path contains such a pair (Dickson's lemma), so the search below is exact and terminates."""
    memo = {}

    def search(state, path):
        if state in memo:
            return memo[state]
        if any(leq(old, state) for old in path):
            return None
        live = [j for j, r in enumerate(program) if leq(r[1], state)]
        if not live:
            memo[state] = (1, frozenset([((0,) * len(program), state)]))
            return memo[state]
        number, ends = 0, set()
        for j in live:
            below = search(fire(program[j], state), path + [state])
            if below is None:
                return None
            number += below[0]
            ends |= {(c[:j] + (c[j] + 1,) + c[j + 1:], end) for c, end in below[1]}
        memo[state] = (number, frozenset(ends))
        return memo[state]

    return search(s, [])


def formula_describes_runs(program, s):
    """Condition (c) at s."""
    ks = tuple(quotient(r, s) for r in program)
    return maximal_sequences(program, s) == (multinomial(ks), frozenset([(ks, moved(program, s, ks))]))


for n, entry, top in ((1, 4, 8), (2, 2, 8), (3, 1, 4)):
    rules = [r for r in reduced_rules(n, entry) if any(r[1])]
    small = list(box(n, 2 * entry))
    states = sorted(box(n, top), key=sum)
    commuting = other = wrong_ab = wrong_e = wrong_runs = 0
    for size in (1, 2, 3):
        for program in itertools.combinations_with_replacement(rules, size):
            disjoint = pairwise(program, lambda r, q: not conflicts(r, q))
            truth = pairwise(program, lambda r, q: r != q and commute(r, q, small))
            wrong_ab += disjoint != truth
            failing = next((s for s in states if not predicted_end_halts(program, s)), None)
            wrong_e += (failing is None) != truth
            if truth:
                commuting += 1
                wrong_runs += any(not formula_describes_runs(program, s) for s in states if sum(s) <= 6)
            else:
                other += 1
                runs = maximal_sequences(program, failing)
                end = moved(program, failing, [quotient(r, failing) for r in program])
                wrong_runs += runs is not None and {e for _, e in runs[1]} == {end}
    tag = "(4) %s, entries <= %d, 1 to 3 rules with repetition: " % (registers(n), entry)
    check(tag + "(a) and (b) agree, %d commuting and %d other programs" % (commuting, other), wrong_ab, 0)
    check(tag + "(e) holds on [0,%d]^%d exactly for the commuting programs" % (top, n), wrong_e, 0)
    check(tag + "(c) holds for the commuting programs, and (d) fails where (e) fails", wrong_runs, 0)

rng = Generator(515)
near = sorted(box(5, 3), key=sum)
wrong = other = 0
while other < 500:
    program = []
    for _ in range(rng.between(2, 6)):
        v = [rng.choice((0, 0, 0, 1, 1, 2, -1, -1, -2)) for _ in range(5)]
        if min(v) >= 0:
            v[rng.below(5)] = -1
        program.append((tuple(max(x, 0) for x in v), tuple(max(-x, 0) for x in v)))
    if not pairwise(program, lambda r, q: not conflicts(r, q)):
        other += 1
        wrong += (all(predicted_end_halts(program, s) for s in near)
                  and all(predicted_end_halts(program, s) for s in box(5, 6)))
check("(4) sample of 500 non-commuting programs with 2 to 6 rules on 5 registers: (e) fails in [0,6]^5", wrong, 0)

wrong = 0
for _ in range(200):
    n, program = random_commuting_program(rng)
    for _ in range(50):
        wrong += not predicted_end_halts(program, tuple(rng.below(20) for _ in range(n)))
check("(4) sample of 200 commuting programs on 3 to 8 registers: (e) holds at 50 random states each", wrong, 0)


# ---------------------------------------------------------------------------
# Part 4. Schedule independence without commuting
# ---------------------------------------------------------------------------

def rule(n, made, used):
    return tuple(made.get(i, 0) for i in range(n)), tuple(used.get(i, 0) for i in range(n))


chain = [rule(3, {1: 1}, {0: 1}), rule(3, {2: 1}, {1: 1})]
fork = [rule(3, {1: 1}, {0: 1}), rule(3, {2: 1}, {0: 1}), rule(3, {}, {1: 1}), rule(3, {}, {2: 1})]
contest = [rule(5, {1: 1}, {0: 1, 3: 1}), rule(5, {2: 1}, {0: 1, 4: 1}), rule(5, {0: 1}, {1: 1}), rule(5, {0: 1}, {2: 1})]

wrong = sum({e for _, e in maximal_sequences(chain, s)[1]} != {(0, 0, sum(s))} for s in box(3, 4))
check("A->B, B->C on [0,4]^3: every run halts in the state (0, 0, A+B+C)", wrong, 0)
check("A->B, B->C do not commute", commute(chain[0], chain[1], list(box(3, 2))), False)
check("A->B, B->C at A = 1: F predicts (0, 1, 0), where B->C is enabled",
      (moved(chain, (1, 0, 0), [quotient(r, (1, 0, 0)) for r in chain]), predicted_end_halts(chain, (1, 0, 0))),
      ((0, 1, 0), False))

wrong = 0
for s in box(3, 4):
    lengths = {sum(c) for c, _ in maximal_sequences(fork, s)[1]}
    wrong += lengths != {2 * s[0] + s[1] + s[2]} or lengths != {sum(quotient(r, s) for r in fork)}
check("A->B, A->C, B->0, C->0 on [0,4]^3: every run has length sum k_j = 2A+B+C", wrong, 0)
check("A->B, A->C do not commute", commute(fork[0], fork[1], list(box(3, 2))), False)
check("A->B, A->C, B->0, C->0 at A = 1: F has a negative entry",
      moved(fork, (1, 0, 0), [quotient(r, (1, 0, 0)) for r in fork]), (-1, 1, 1))

wrong = 0
for a, b, c, x, y in box(5, 2):
    counts = {k for k, _ in maximal_sequences(contest, (a, b, c, x, y))[1]}
    wrong += counts != {(x, y, b + x, c + y) if a + b + c else (0, 0, 0, 0)}
check("A+X->B, A+Y->C, B->A, C->A on [0,2]^5: every run fires the rules X, Y, B+X, C+Y times (if A+B+C > 0)", wrong, 0)
check("A+X->B, A+Y->C do not commute", commute(contest[0], contest[1], list(box(5, 2))), False)


# ---------------------------------------------------------------------------
# Part 5. The functions computed by commuting programs
# ---------------------------------------------------------------------------

def run(program, s, rng):
    while True:
        live = [r for r in program if leq(r[1], s)]
        if not live:
            return s
        s = fire(rng.choice(live), s)


def normal_forms(points, p, most_b, most_m, most_cap, most_c):
    """Tables on the given points of all functions (N1), (N2), (N3) with bounded parameters."""
    caps = list(range(most_cap + 1)) + [INF]
    subsets = [()] + [i for size in range(1, p + 1) for i in itertools.combinations(range(p), size)]
    terms = {i: {tuple(min([cap] + [x[j] // m for j, m in zip(i, ms)]) for x in points)
                 for ms in itertools.product(range(1, most_m + 1), repeat=len(i)) for cap in caps}
             for i in subsets}
    tables = set()
    for size in range(p + 1):
        for packing in itertools.combinations(subsets[1:], size):
            flat = [j for i in packing for j in i]
            if len(flat) != len(set(flat)):
                continue
            scaled = [{tuple(b * y for y in t) for t in terms[i] for b in range(1, most_b + 1)} for i in packing]
            for parts in itertools.product(*scaled):
                base = [sum(column) for column in zip(*parts)] if parts else [0] * len(points)
                for c in range(most_c + 1):
                    tables.add(tuple(y + c for y in base))
                    for o in set(range(p)) - set(flat):
                        tables.add(tuple(y + c + x[o] for y, x in zip(base, points)))
    for i in subsets:
        for t in terms[i]:
            for m in range(1, most_m + 1):
                for o in set(range(p)) - set(i):
                    tables.add(tuple(x[o] - m * min(x[o] // m, y) for x, y in zip(points, t)))
                for c in range(most_c + 1):
                    tables.add(tuple(c - m * min(c // m, y) for y in t))
    return tables


# N3 above uses the cap floor(c / m); a smaller cap C gives the table of a term with that cap.
rng = Generator(386)
for n, entry, p, constants, top in ((2, 2, 1, 3, 9), (2, 2, 2, 0, 5), (3, 1, 1, 2, 7), (3, 1, 2, 2, 4)):
    points = list(box(p, top))
    known = normal_forms(points, p, entry, entry, constants, constants * (1 + 3 * entry))
    rules = [r for r in reduced_rules(n, entry) if any(r[1])]
    instances = missing = 0
    functions = set()
    for program in [[]] + commuting_families(rules, list(box(n, 2 * entry)), 3):
        for inputs in itertools.combinations(range(n), p):
            rest = [i for i in range(n) if i not in inputs]
            for values in itertools.product(range(constants + 1), repeat=len(rest)):
                ends = []
                for x in points:
                    s = [0] * n
                    for i, v in list(zip(inputs, x)) + list(zip(rest, values)):
                        s[i] = v
                    ends.append(run(program, tuple(s), rng))
                for o in range(n):
                    table = tuple(e[o] for e in ends)
                    instances += 1
                    missing += table not in known
                    functions.add(table)
    check("(5) commuting programs with at most 3 rules on %d registers, entries <= %d, constants <= %d, %d input%s in "
          "[0,%d]: each of %d outputs (%d functions) has form (N1), (N2) or (N3)"
          % (n, entry, constants, p, "s" if p > 1 else "", top, instances, len(functions)), missing, 0)


def realise(p, kind, g, c, terms):
    """The program of the proof.  terms: list of (b, cap, {input: modulus}).  For kinds 2 and 3 the
    single term carries b = m and the rule also consumes b from the output register."""
    constants = []

    def register(value):
        constants.append(value)
        return p + len(constants) - 1

    rules = []
    o = register(c) if g is None else g
    if kind == 1 and g is not None:
        rules.append(({o: 1}, {register(c): 1}))
    for b, cap, moduli in terms:
        used = dict(moduli)
        if cap != INF:
            used[register(cap)] = 1
        if kind == 1:
            rules.append(({o: b}, used))
        else:
            used[o] = b
            rules.append(({}, used))
    n = p + len(constants)
    return [rule(n, made, used) for made, used in rules], tuple(constants), o


for kind in (1, 2, 3):
    runs = wrong = clash = 0
    for _ in range(600):
        p = rng.between(1 if kind == 2 else 0, 4)
        free = rng.shuffled(range(p))
        caps = (INF, 0, 1, 2, 5)
        if kind == 1:
            g = free.pop() if free and rng.below(2) else None
            c, terms = rng.below(5), []
            while free and rng.below(5):
                moduli = {free.pop(): rng.between(1, 4) for _ in range(rng.between(1, len(free)))}
                terms.append((rng.between(1, 3), rng.choice(caps), moduli))
        else:
            g = free.pop() if kind == 2 else None
            m = rng.between(1, 4)
            cap = rng.choice(caps) if kind == 2 else rng.below(5)
            c = 0 if kind == 2 else m * cap + rng.below(6)
            terms = [(m, cap, {free.pop(): rng.between(1, 4) for _ in range(rng.below(len(free) + 1))})]
        program, constants, o = realise(p, kind, g, c, terms)
        clash += not pairwise(program, lambda r, q: r != q and not conflicts(r, q))
        clash += any(not any(r[1]) for r in program)
        for _ in range(6):
            x = tuple(rng.below(15) for _ in range(p))
            parts = [(b, min([cap] + [x[i] // m for i, m in moduli.items()])) for b, cap, moduli in terms]
            if kind == 1:
                value = (x[g] if g is not None else 0) + c + sum(b * y for b, y in parts)
            elif kind == 2:
                value = x[g] - parts[0][0] * min(x[g] // parts[0][0], parts[0][1])
            else:
                value = c - parts[0][0] * parts[0][1]
            runs += 1
            wrong += run(program, x + constants, rng)[o] != value
    check("(5) sample of 600 functions of form (N%d): the constructed programs commute" % kind, clash, 0)
    check("(5) form (N%d): %d runs under random schedules give the value of the function" % (kind, runs), wrong, 0)

grow = [rule(4, {1: 1, 2: 1}, {0: 1}), rule(4, {3: 1}, {1: 1}), rule(4, {3: 1}, {2: 2})]
check("X->Y+Z, Y->O, 2Z->O computes x + floor(x/2) for x <= 8 under every schedule",
      [{e[3] for _, e in maximal_sequences(grow, (x, 0, 0, 0))[1]} for x in range(9)], [{x + x // 2} for x in range(9)])
# On x = 0, 1, 2 a modulus m >= 3 acts like m = 3 and a cap C >= 2 like C = 2, and values <= 3 force b, c <= 3.
small = normal_forms([(0,), (1,), (2,)], 1, 3, 3, 2, 3)
check("the values 0, 1, 3 at x = 0, 1, 2 occur for no function of form (N1), (N2) or (N3)", (0, 1, 3) in small, False)


# ---------------------------------------------------------------------------
# Part 6. Examples printed in sections 38.40 and 38.41
# ---------------------------------------------------------------------------

two, three, five, seven = 0, 1, 2, 3
r52, r53 = rule(4, {five: 1}, {two: 1}), rule(4, {five: 1}, {three: 1})
r73, r35 = rule(4, {seven: 1}, {three: 1}), rule(4, {three: 1}, {five: 1})
s = (2, 2, 0, 1)
check("38.40: 5/2 and 7/3 send [2,2,0,1] to [1,1,1,2] in both orders",
      (total(r73, total(r52, s)), total(r52, total(r73, s))), ((1, 1, 1, 2), (1, 1, 1, 2)))
check("38.40: 5/2 and 3/5 give [1,3,0,1] and [1,2,1,1]",
      (total(r35, total(r52, s)), total(r52, total(r35, s))), ((1, 3, 0, 1), (1, 2, 1, 1)))
check("38.40: the conflict set of 5/2 and 3/5 is the prime 5", conflicts(r52, r35), [five])
check("38.40: 5/2 and 5/3 share the numerator prime 5 and commute", commute(r52, r53, list(box(4, 2))), True)
check("38.40: from [4,5,0,0] the pair 5/2, 5/3 has 126 maximal sequences, all of length 9, ending in [0,0,9,0]",
      maximal_sequences([r52, r53], (4, 5, 0, 0)), (126, frozenset([((4, 5), (0, 0, 9, 0))])))

tx1 = rule(6, {2: 1}, {0: 1})
tx2 = rule(6, {4: 1}, {1: 1})
tx3 = rule(6, {3: 1}, {2: 2})
pool = (3, 2, 1, 2, 0, 1)


def mask(v):
    return sum(1 << i for i, x in enumerate(v) if x)


def exact_mask_test(r, q):
    (a, d), (b, e) = [tuple(map(mask, x)) for x in (r, q)]
    return (d & (e | b)) | (e & a) == 0


check("38.41: support masks of 5/2, 11/3, 7/25", [mask(t[0]) | mask(t[1]) for t in (tx1, tx2, tx3)], [0x05, 0x12, 0x0C])
check("38.41: 5/2 and 11/3 send [3,2,1,2,0,1] to [2,1,2,2,1,1] in both orders",
      (total(tx2, total(tx1, pool)), total(tx1, total(tx2, pool))), ((2, 1, 2, 2, 1, 1),) * 2)
check("38.41: 5/2 and 7/25 give [2,2,0,3,0,1] and [2,2,2,2,0,1]",
      (total(tx3, total(tx1, pool)), total(tx1, total(tx3, pool))), ((2, 2, 0, 3, 0, 1), (2, 2, 2, 2, 0, 1)))
check("38.41: the exact mask test accepts (5/2, 11/3) and (11/3, 7/25), rejects (5/2, 7/25)",
      [exact_mask_test(*p) for p in ((tx1, tx2), (tx2, tx3), (tx1, tx3))], [True, True, False])
rules = reduced_rules(3, 1)
check("38.41: the test ((D & (D'|A')) | (D' & A)) = 0 is right for all pairs of different reduced rules on "
      "3 registers, entries <= 1",
      sum(exact_mask_test(r, q) != commute(r, q, list(box(3, 2))) for r in rules for q in rules if r != q), 0)

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
