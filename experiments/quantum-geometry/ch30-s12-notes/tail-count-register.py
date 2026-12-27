"""An eight-level register that keeps the number of trailing zero gates modulo eight.

Supports tail-count-register.md. Standard library only. Prints PASS <n> checks.
"""

from itertools import product

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


M = 8  # modulus of the trailing count
D = 8  # register dimension


def layers(s, depth):
    """Lower-bound vectors h_r for r = 0..depth (recursion of the note)."""
    h = [1] + [0] * (M - 1)
    out = [h]
    for _ in range(depth):
        total = sum(h)
        h = [max(h[M - 1], -(-total // s))] + h[:M - 1]
        out.append(h)
    return out


def longest(s, limit=200):
    hs = layers(s, limit)
    t = max(r for r, h in enumerate(hs) if sum(h) <= D)
    return t, hs


def construct(s, t, hs):
    """Classical version of the nested-basis construction.

    Returns (zero, nonzero, label) as maps on 0..D-1; nonzero is at most s-to-1.
    """
    sizes = hs[t]
    base, pos = 0, {}
    for j in range(M):
        for i in range(sizes[j]):
            pos[(j, i)] = base + i
        base += sizes[j]
    label = [0] * D
    for (j, i), p in pos.items():
        label[p] = j
    zero = {}
    for j in range(M):
        for i in range(sizes[j]):
            target = (j + 1) % M
            if i < sizes[target]:
                zero[pos[(j, i)]] = pos[(target, i)]
    # complete the partial injection to a permutation
    free = [p for p in range(D) if p not in zero.values()]
    for p in range(D):
        if p not in zero:
            zero[p] = free.pop()
    order = []  # sources in order of first use; layer t needs no further gate
    for r in range(t):
        for j in range(M):
            for i in range(hs[r][j]):
                if pos[(j, i)] not in order:
                    order.append(pos[(j, i)])
    nonzero = {}
    for k, p in enumerate(order):
        nonzero[p] = pos[(0, k // s)]
    # unused sources go to any target with spare capacity (an isometry has D*s target pairs)
    for p in range(D):
        if p not in nonzero:
            nonzero[p] = next(q for q in range(D) if list(nonzero.values()).count(q) < s)
    return [zero[p] for p in range(D)], [nonzero[p] for p in range(D)], label


def reads_all(zero, nonzero, label, t):
    for word in product((0, 1), repeat=t):
        state, tail = 0, 0
        for g in word:
            state = zero[state] if g == 0 else nonzero[state]
            tail = tail + 1 if g == 0 else 0
        if label[state] != tail % M:
            return False
    return True


expected = {1: 3, 2: 4, 3: 5, 4: 5, 5: 6, 6: 6, 7: 7}
for s, t_expected in expected.items():
    t, hs = longest(s)
    check(t == t_expected, f"s={s}: longest exact length {t}")
    zero, nonzero, label = construct(s, t, hs)
    check(sorted(zero) == list(range(D)), f"s={s}: zero gate is a permutation")
    check(max(nonzero.count(p) for p in range(D)) <= s, f"s={s}: nonzero gate at most {s}-to-1")
    check(reads_all(zero, nonzero, label, t), f"s={s}: every word of length {t} read exactly")

# closed register: four frames need sixteen states
check(sum(layers(1, 4)[4]) == 16, "s=1: S_4 = 16")

# s = 8: the lower bound stays at eight forever, and a reset reader works for every length
hs8 = layers(8, 400)
check(all(sum(h) <= D for h in hs8), "s=8: S_r <= 8 for r <= 400")
reset_zero = [(p + 1) % M for p in range(D)]
reset_nonzero = [0] * D
check(all(reads_all(reset_zero, reset_nonzero, list(range(D)), t) for t in range(13)),
      "s=8: cyclic shift plus reset reads lengths 0..12")

# the explicit closed example of the book
zero = [1, 3, 6, 7, 0, 2, 4, 5]
nonzero = [0, 2, 4, 5, 1, 3, 6, 7]
label = [0, 1, 0, 2, 0, 0, 1, 3]
check(sorted(zero) == list(range(D)) and sorted(nonzero) == list(range(D)), "example gates are permutations")
check(all(reads_all(zero, nonzero, label, t) for t in range(4)), "example reads every word of length 0..3")
check(not reads_all(zero, nonzero, label, 4), "example fails at length 4")

print(f"PASS {checks} checks")
