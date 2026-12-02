"""Reproduce the exact shell-walk minima for two fixed gauge-matched zeta zeros."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, pairwise, permutations, product
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
SHELL = "ch39-arc-relative-determinant.py"
ZEROS = "ch39-two-fixed-mass-actual-zeros.py"
CHARACTER = "ch39-two-gauge-zeros-minimal-flavor-character.py"
DIGESTS = {
    SHELL: "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b",
    ZEROS: "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
    CHARACTER: "c20b1a436e6e927c8fc5d32f2e672f2e052ca84cbb831744b3a073d3a4484dbf",
}
C2 = (0, 8, 2, 7, 0)
C3 = (0, 8, 3, 6, 4, 7, 0)
D2 = (0, 8, 5, 6, 0)
D3 = (0, 8, 4, 7, 3, 6, 0)

SCALE = 10**21
CAP = 121567
ORDINALS = (1665780304, 2852211511)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def fixed_source(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == DIGESTS[name], f"source digest: {name}")
    return run_path(str(path))


def verify_shell(source):
    outer = sorted(set(permutations((1, 5, 29))))
    inner = sorted(set(permutations((13, 13, 23))))
    points = [p for p in product(range(30), repeat=3) if sum(v*v for v in p) == 867]
    sites = outer + inner + [p for p in points if p not in outer and p not in inner]
    require(sites == source["sites"] and len(sites) == 19, "site order")
    labels = {}
    for i, j in combinations(range(len(sites)), 2):
        distance = sum((x-y)**2 for x, y in zip(sites[i], sites[j], strict=True))
        if distance <= 804:
            labels[i, j] = distance
    edges = {(i, j): (label, phase) for i, j, label, phase in source["edges"]}
    require(labels == {edge: item[0] for edge, item in edges.items()} and len(edges) == 135,
            "edge labels")
    marked = {e: label for e, label in labels.items() if label in (724, 804)}
    require(Counter(marked.values()) == {724: 6, 804: 6}, "marked edges")
    require(all(i < 6 <= j < 9 for i, j in marked), "oriented cut")
    print("shell: 19 sites, 135 edges, 6 crossings from outer six for each clock label")
    return edges


def evaluate_cycle(cycle, edges, clocks):
    require(cycle[0] == cycle[-1], "cycle must close")
    counts = Counter()
    fixed, raw = acb(1), acb(1)
    for i, j in pairwise(cycle):
        label, phase = edges[min(i, j), max(i, j)]
        link = phase * clocks.get(label, 1)
        if i > j:
            phase, link = phase.conjugate(), link.conjugate()
        fixed *= phase
        raw *= link
        counts[label] += 1 if i < j else -1
    return counts, fixed, raw


def walk_products(words, edges, clocks):
    a = b = length = 0
    fixed, raw = acb(1), acb(1)
    for cycle, repetitions in words:
        require(cycle[0] == 0 and repetitions > 0, "rooted cycle powers")
        counts, base, value = evaluate_cycle(cycle, edges, clocks)
        a += repetitions * counts[724]
        b += repetitions * counts[804]
        length += repetitions * (len(cycle)-1)
        fixed *= base**repetitions
        raw *= value**repetitions
    return a, b, length, fixed, raw


def ticks(value):
    scaled = SCALE * Fraction(value)
    require(scaled.denominator == 1, "clock grid must contain exact endpoints")
    return scaled.numerator


def ceil_div(a, b):
    return -(-a // b)


def admissible_intervals(m, box, arcs):
    u, d = [tuple(map(ticks, ends)) for ends in box]
    u_center, d_center = (sum(u)//2, sum(d)//2)
    remainder = m*u_center % SCALE
    uncertainty = m*(u[1]-u_center) + CAP*(d[1]-d_center)
    domain_low = remainder - CAP*abs(d_center) - uncertainty
    domain_high = remainder + CAP*abs(d_center) + uncertainty
    for left, right in arcs:
        lifts = range(ceil_div(domain_low-right, SCALE), (domain_high-left)//SCALE + 1)
        for lift in lifts:
            low = left + lift*SCALE - remainder - uncertainty
            high = right + lift*SCALE - remainder + uncertainty
            if d_center < 0:
                low, high = -high, -low
            divisor = abs(d_center)
            start = max(-CAP, ceil_div(low, divisor))
            stop = min(CAP, high//divisor)
            if start <= stop:
                yield start, stop


def joint_candidates(boxes, limits):
    left, right = map(ticks, limits)
    arcs = ((left, right), (-right, -left))
    candidates = set()
    for m in range(CAP+1):
        first = tuple(admissible_intervals(m, boxes[0], arcs))
        if first:
            for (a, b), (c, d) in product(first, admissible_intervals(m, boxes[1], arcs)):
                candidates.update((m, n) for n in range(max(a, c), min(b, d)+1))
    return candidates


def box_ball(endpoints):
    left, right = map(arb, endpoints)
    return left.union(right)


def cis(turns):
    return acb(0, 2*arb.pi()*turns).exp()


def verify_witness(m, n, words, minimum, boxes, edges, flavor, reference, readings0):
    lower = 2*max(abs(m), abs(n), abs(m+n))
    require(lower == minimum, "cut lower bound")
    vub0, j0 = readings0
    for ordinal, box in zip(ORDINALS, boxes, strict=True):
        u, d = map(box_ball, box)
        x, y = u, u-d
        clocks = {724: cis(x), 804: cis(y)}
        a, b, length, fixed, raw = walk_products(words, edges, clocks)
        require((a, b, length) == (m+n, -n, lower), "explicit minimizing walk")
        phase = cis(m*u+n*d)
        require(abs(raw/fixed-phase) < arb("1e-8"), "bare Wilson phase enclosure")
        require(abs(raw-fixed*phase) < arb("1e-8"), "Wilson phase before division")
        require(abs(fixed-1) > arb(".3"), "nontrivial fixed Wilson phase")

        # Direct Yukawa diagonalization, independent of the inverse-arc polynomial.
        twist, _ = flavor["singlet_at"]({724: phase, 804: acb(1)})
        _, _, vub, j = flavor["read"](reference(twist))
        require(j0 > 0 and j > 0, "signed Jarlskog")
        errors = (abs(vub**2/vub0**2-1), abs(j/j0-1))
        require(all(error < arb(".001") for error in errors), "flavor tolerances")
        print(f"{ordinal}, (m,n)=({m},{n}), (a,b)=({a},{b}), length={length}, "
              f"relative errors={[error.str(16) for error in errors]}, W(0,0)={fixed.str(16)}")


def main():
    shell = fixed_source(SHELL)
    zeros = fixed_source(ZEROS)
    prior = fixed_source(CHARACTER)
    cp_model = run_path(str(HERE / "ch39-cp-ensemble-test.py"))
    ctx.prec, ctx.cap, ctx.threads = 256, 3, 1

    edges = verify_shell(shell)
    for cycle, expected in ((C2, (-2, 2, 0)), (C3, (-3, 3, 0)),
                            (D2, (0, 2, -2)), (D3, (0, 3, -3))):
        counts, _, _ = evaluate_cycle(cycle, edges, {})
        require((counts[724], counts[804], counts[244]) == expected, "short cycle labels")

    require(tuple(n for n, _ in zeros["angles"]()) == ORDINALS, "certified zeta ordinals")
    boxes = tuple((row[3], row[4]) for row in zeros["ZEROS"])
    probability, _, ref, a, b = prior["flavor_model"]()
    prior["verify_angular_window"](probability, ref, a, b)
    limits = prior["ANGLE_BOUNDS"]
    candidates = joint_candidates(boxes, limits)
    require(candidates == {(23330, n) for n in (-121567, -121566, -121565)}, "integer sweep")
    best = min(candidates, key=lambda pair: max(map(abs, pair)))
    primitive = min((p for p in candidates if gcd(*p) == 1),
                    key=lambda pair: max(map(abs, pair)))
    print("joint necessary candidates with m >= 0:", sorted(candidates))

    pure = 254897
    first_diff_upper = max(abs(Fraction(end)) for end in boxes[0][1])
    require((pure-1)*first_diff_upper < Fraction(limits[0]), "pure difference exclusion")
    flavor = cp_model["flavor"]
    reference = flavor["reference_matrix"]()
    readings0 = flavor["read"](reference(flavor["singlet"](11661)[0]))[2:]
    witnesses = (
        (*best, ((C3, 1), (C2, 49116), (D2, 11665)), 243130),
        (*primitive, ((C3, 1), (C2, 49117), (D2, 11665)), 243134),
        (0, pure, ((C3[::-1], 1), (C2[::-1], 127447)), 509794),
    )
    for m, n, words, minimum in witnesses:
        verify_witness(m, n, words, minimum, boxes, edges, flavor, reference, readings0)


if __name__ == "__main__":
    main()
