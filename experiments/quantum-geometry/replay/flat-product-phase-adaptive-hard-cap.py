"""Exact hard-cap certificates for calibrated adaptive phase measurements."""

from collections import defaultdict
from hashlib import sha256
from itertools import product
from math import prod

def replay(menu, horizons, reveal, cap=12):
    states = tuple(product(range(cap + 1), repeat=3))
    likelihood_mass = tuple(7**s + 3**s for s in range(cap + 1))
    signed_mass = [7**s - 3**s for s in range(cap + 1)]
    if reveal:
        signed_mass[cap] = likelihood_mass[cap]
    state_mass = {state: prod(likelihood_mass[s] for s in state) for state in states}
    loss = {state: state_mass[state] - prod(signed_mass[s] for s in state) for state in states}
    actions = {}
    for state in states:
        actions[state] = []
        for active in menu:
            transitions = []
            stay = 125
            for edge in active:
                score = state[edge]
                if score == cap:
                    continue
                stay -= 20
                outward = 14 * 7**score + 6 * 3**score
                inward = 6 * 7**score + 14 * 3**score
                jumps = ((1, outward), (-1, inward)) if score else ((1, outward + inward),)
                for delta, weight in jumps:
                    next_state = state[:edge] + (score + delta,) + state[edge+1:]
                    scaled, remainder = divmod(state_mass[state] * weight,
                                               likelihood_mass[score] * state_mass[next_state])
                    assert remainder == 0
                    transitions.append((next_state, scaled))
            transitions.append((state, stay))
            assert sum(state_mass[next_state] * weight for next_state, weight in transitions) == 125 * state_mass[state]
            actions[state].append(transitions)
    results = {}
    for n in range(1, max(horizons) + 1):
        loss = {
            state: min(sum(weight * loss[next_state] for next_state, weight in action)
                       for action in actions[state])
            for state in states
        }
        if n in horizons:
            denominator = 8 * 125**n
            numerator = loss[0, 0, 0]
            risk_denominator = 2 * denominator
            lo = numerator * 10**16 // risk_denominator
            assert lo * risk_denominator < numerator * 10**16 < (lo + 1) * risk_denominator
            gap = denominator - 10 * numerator
            digest = sha256(str(gap).encode("ascii")).hexdigest()
            results[n] = (lo, 1 if gap > 0 else -1 if gap < 0 else 0, digest)
    return results


def verify(n, cap):
    mass = {(0, 0, 0): 1}
    for _ in range(n):
        next_mass = defaultdict(int)
        for scores, weight in mass.items():
            j = min(range(3), key=lambda i: abs(scores[i]))
            if abs(scores[j]) == cap:
                next_mass[scores] += 125 * weight
                continue
            next_mass[scores] += 105 * weight
            for step, count in ((-1,6),(1,14)):
                new_scores = scores[:j] + (scores[j]+step,) + scores[j+1:]
                next_mass[new_scores] += count*weight
        mass = next_mass
    den = 125**n
    assert sum(mass.values()) == den
    v = sum(weight * prod((s>0)-(s<0) for s in scores) for scores,weight in mass.items())
    gap=8*(10*v-9*den)
    digest=sha256(str(gap).encode("ascii")).hexdigest()
    assert gap>0
    lo=499539231618464
    assert lo*2*den < (den-v)*10**16 < (lo+1)*2*den
    assert digest == "2b4580f357c0c3fee773b5b7d44e045904aea2bfccf586f74865b2e12d9f3c0f"
    print(n, cap, len(mass), digest)


CAP = 12
STATES = tuple(product(range(CAP + 1), repeat=3))
IDS = {s: i for i, s in enumerate(STATES)}
P = [7**j + 3**j for j in range(CAP + 1)]
Q = [7**j - 3**j for j in range(CAP + 1)]

def transitions(scores, coordinates):
    idle = 125
    moves = []
    for i in coordinates:
        j = scores[i]
        if j == CAP:
            continue
        idle -= 20
        jumps = ((1, 4),) if j == 0 else ((1, 2), (-1, 42))
        for delta, weight in jumps:
            target = scores[:i] + (j + delta,) + scores[i + 1:]
            moves.append((IDS[target], weight))
    return [(IDS[scores], idle), *moves]

def dot(values, moves):
    return sum(w * values[i] for i, w in moves)

def replay_late_selection(horizon):
    tri_actions = [tuple(transitions(s, (i,)) for i in range(3)) for s in STATES]
    open_actions = [(transitions(s, (0, 1)), transitions(s, (2,))) for s in STATES]
    commits = [(2 * P[y], IDS[x, z, 1], 2 * P[x], IDS[y, z, 1]) for x, y, z in STATES]
    mass = [prod(P[j] for j in s) for s in STATES]
    for i, (actions, old_actions, commit) in enumerate(zip(tri_actions, open_actions, commits)):
        assert all(dot(mass, a) == 125 * mass[i] for a in actions + old_actions)
        u, a, v, b = commit
        assert u * mass[a] == v * mass[b] == 20 * mass[i]
    triangle = [prod(Q[j] for j in s) for s in STATES]
    uncommitted = [0] * len(STATES)
    policies = [None]
    for n in range(1, horizon + 1):
        triangle_next = []
        tri_policy = bytearray()
        for actions in tri_actions:
            values = [dot(triangle, a) for a in actions]
            best = max(values)
            triangle_next.append(best)
            tri_policy.append(values.index(best))
        open_next = []
        open_policy = bytearray()
        for i, ((u, a, v, b), (double, z)) in enumerate(zip(commits, open_actions)):
            idle = 105 * uncommitted[i]
            values = [idle + u * triangle[a], idle + v * triangle[b],
                      dot(uncommitted, double), dot(uncommitted, z)]
            best = max(values)
            open_next.append(best)
            open_policy.append(values.index(best))
        assert all(v <= m * 125**n for v, m in zip(open_next, mass))
        triangle, uncommitted = triangle_next, open_next
        policies.append((tri_policy, open_policy))
        if n in (279, 280):
            den = 8 * 125**n
            value = uncommitted[0]
            lo = (den - value) * 10**16 // (2 * den)
            assert lo * 2 * den < (den - value) * 10**16 < (lo + 1) * 2 * den
            gap = 10 * value - 9 * den
            print(n, lo, sha256(str(gap).encode()).hexdigest(), flush=True)
            if n == 279:
                assert gap < 0 and lo == 500159045799374
                assert sha256(str(gap).encode()).hexdigest() == "880b02b32c3cbeb0833c4439975a34276012a45e32e0eb5abeb4247241be8b86"
            if n == 280:
                assert gap > 0 and lo == 495363000907605
                assert sha256(str(gap).encode()).hexdigest() == "a9179140a7fbb2980d78c0bbf44398c8a96a545a7ffe29dd33002fd8af394f07"
    return uncommitted[0], policies

def add_true_oriented(scores, coordinates, weight, destination):
    idle = 125
    for i in coordinates:
        j = scores[i]
        if abs(j) == CAP:
            continue
        idle -= 20
        for step, count in ((-1, 6), (1, 14)):
            target = scores[:i] + (j + step,) + scores[i + 1:]
            destination[target] += count * weight
    destination[scores] += idle * weight

def forward_late_selection(horizon, policies):
    uncommitted = {(0, 0, 0): 1}
    committed = {}
    elapsed = 0
    peak_entries = 1
    for n in range(horizon, 0, -1):
        tri_policy, open_policy = policies[n]
        open_next = defaultdict(int)
        tri_next = defaultdict(int)
        for scores, weight in uncommitted.items():
            action = open_policy[IDS[tuple(map(abs, scores))]]
            if action < 2:
                open_next[scores] += 105 * weight
                tri_next[scores[action], scores[2], -1] += 6 * weight
                tri_next[scores[action], scores[2], 1] += 14 * weight
            else:
                axes = (0, 1) if action == 2 else (2,)
                add_true_oriented(scores, axes, weight, open_next)
        for scores, weight in committed.items():
            action = tri_policy[IDS[tuple(map(abs, scores))]]
            add_true_oriented(scores, (action,), weight, tri_next)
        uncommitted, committed = open_next, tri_next
        elapsed += 1
        peak_entries = max(peak_entries, len(uncommitted) + len(committed))
        assert sum(uncommitted.values()) + sum(committed.values()) == 125**elapsed
    value = sum(w * prod((j > 0) - (j < 0) for j in scores)
                for scores, w in committed.items())
    print('signed forward', horizon, 'peak states', peak_entries, flush=True)
    return value


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parallel = ((0, 1), (2,))
    triangle = ((0,), (1,), (2,))
    cases = (
        (parallel, True, {
            244: (502856934822988, -1, "51abbe9e33008acc00add8b96274180635731f20449b5459fe24bb849ae682eb"),
            245: (497383897090376, 1, "edbb5a28d749ecf786cc3cc8fe9c3f8a02e9094c42db140189c8f965b3380294"),
        }),
        (triangle, True, {
            311: (503934331725370, -1, "c4c11f2b3ac210e52b24fae6d586afdc7e4dfce9076e8186087d11e8c8ca1c02"),
            312: (499463283504832, 1, "ba2952ca682915bf950d2b12492a317660fc00d764f7d1f51e34b3d1b3eb3c3a"),
        }),
        (triangle, False, {
            311: (504008837449406, -1, "8e6fab94e66b0e8ed7e43435a0b15c0a43c2095c85c3fb60ac27b39c63c6d641"),
            312: (499539231618464, 1, "2b4580f357c0c3fee773b5b7d44e045904aea2bfccf586f74865b2e12d9f3c0f"),
        }),
    )
    for menu, reveal, expected in cases:
        actual = replay(menu, tuple(expected), reveal)
        assert actual == expected
        print(menu, reveal, actual, flush=True)

    actual = replay(parallel, (244,245), False)
    expected = {
        244: (503127743887224, -1, "8ce2c0409c67ab28daff40191b047d6e1bfbcb341f729c20e4211c36ed1c4237"),
        245: (497657860105895, 1, "c6b21b7014ba129595530ffc0e5dbdaaedb0e4db50c3b8b179ded86594b98cd7"),
    }
    assert actual == expected
    print(actual)
    verify(312, 12)
    exact, policies = replay_late_selection(280)
    assert forward_late_selection(280, policies) * 8 == exact
