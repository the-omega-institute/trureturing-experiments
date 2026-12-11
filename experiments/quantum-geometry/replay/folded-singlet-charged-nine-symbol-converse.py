"""Replay the selective deterministic lower certificates."""
from argparse import ArgumentParser
import ast
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import product
from math import floor, log
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import shlex
import sys

if not __debug__:
    raise SystemExit("Run with Python assertions enabled.")

HERE = Path(__file__).resolve().parent
source = HERE / "folded-singlet-charged-overlap.py"
source_bytes = source.read_bytes()
assert sha256(source_bytes).hexdigest() == "2fa8d44fba86523d1e46c2412727df4af2e9a984aa9ba957f9d07d329c05d68f"
# Load the pinned replay's Born-law definitions without running its native search.
tree = ast.parse(source_bytes, filename=str(source))
stop = next(i for i, node in enumerate(tree.body)
            if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
            and node.targets[0].id == "height")
scope = {"__file__": str(source)}
saved_argv = sys.argv
try:
    sys.argv = [str(source), "--larger-allowance"]
    exec(compile(ast.Module(body=tree.body[:stop], type_ignores=[]), str(source), "exec"), scope)
finally:
    sys.argv = saved_argv

height = 1000
base = Q(height+1, height)
unit = 2**48-1
radius = 16*height
center_cut = Q(1023, 1000)
q_lo, q_hi, q_den = 1200, 3100, 20000
count = q_hi-q_lo+1
d0 = scope["vertex_low"]
other_coherence = scope["OTHER"]
source_coherence = scope["COHERENCE"]

def balanced(survival, coherence):
    return survival, survival, survival, coherence

def other_sector(arm):
    return balanced(arm, other_coherence)

def lift9(law):
    bins = scope["projection"](law)
    assert len(bins) == 6
    for bin_index in (3, 4, 5):
        for basis in (0, 1):
            assert sum(p for atom,p in law.items()
                       if scope["cell"](atom) == bin_index and atom[2] == basis) == bins[bin_index]/2
    return tuple(2000*p for p in bins[:3])+tuple(1000*p for p in bins[3:] for _ in range(2))

def check_nine_laws(lines):
    nulls = []
    for selected_arm, coherence_y in ((Q(0), Q(0)), (Q(1), Q(-1)), (Q(1), Q(0))):
        for other_arm in (Q(0), Q(1)):
            nulls.append(scope["full_raw"]({
                1: balanced(selected_arm, (Q(0), coherence_y)),
                -1: other_sector(other_arm),
            }))
    signals = [d0, scope["vertex_high"], scope["full_raw"]({
        1: balanced(Q(1), source_coherence), -1: other_sector(Q(1)),
    })]
    for label, laws in (("N", nulls), ("S", signals)):
        rows = [tuple(map(int, line.split()[1:])) for line in lines if line.startswith(label + " ")]
        assert list(map(lift9, laws)) == rows
    for law in nulls:
        positive, negative, *_ = scope["projection"](law)
        assert positive + negative <= Q(4, 25) and positive <= negative
    for law in signals:
        positive, negative, selected_x, _, other, _ = scope["projection"](law)
        assert positive + negative + selected_x + other >= Q(13, 25)
    # The pinned S0 and second signal setting, and the full-survival
    # signal setting here, all use the same checked gain.
    assert source_coherence == (Q(4, 5), Q(1, 2))
    # Raw nonjoint atoms have the same masses at every one of these vertices.
    nonjoint = {atom: mass for atom, mass in d0.items() if scope["cell"](atom) == 5}
    assert len(nonjoint) == 24 and sum(nonjoint.values()) == Q(9, 25)
    assert all(law[atom] == mass for law in nulls + signals for atom, mass in nonjoint.items())
    print("PASS nine-symbol Born laws and common raw nonjoint masses", flush=True)


@cache
def power(index):
    return base**index

def split(p, s):
    index = floor(log(float(p/s))/log(float(base)))
    while power(index) > p/s:
        index -= 1
    while power(index+1) <= p/s:
        index += 1
    low, high = power(index), power(index+1)
    assert low <= p/s < high
    high_s = (p-s*low)/(high-low)
    low_s = s-high_s
    assert 0 <= low_s and 0 <= high_s
    assert low_s+high_s == s and low*low_s+high*high_s == p
    return [index,int(unit*low_s),index+1,int(unit*high_s)]

PAIR_CELLS = ((0, 0), (0, 1), (1, 0))


def action_banks():
    banks = [[] for _ in range(4)]
    full_raw, projection, cell = (scope[name] for name in ("full_raw", "projection", "cell"))
    signal = projection(d0)
    for i in range(q_lo, q_hi + 1):
        q = Q(i, q_den)
        expected, fixed_signal = scope["pair"](q, Q(1, 10))
        assert signal == fixed_signal
        arm, other = 25*q/4, 25*expected[4]/8
        null = full_raw({
            1: balanced(arm, (Q(16, 25), Q(0))),
            -1: other_sector(other),
        })
        assert expected == projection(null)
        assert expected[0] == expected[1] == q/2 and q <= Q(4, 25)
        assert null.keys() == d0.keys() and min(null.values()) > 0 and min(d0.values()) > 0
        for atom in null:
            group = cell(atom)
            assert null[atom]*signal[group] == d0[atom]*expected[group]
        groups = (expected, signal)
        for pairs, bank in enumerate(banks):
            if pairs:
                projected = []
                for law, bins in ((null, expected), (d0, signal)):
                    minus, erasure = bins[1]/4, bins[3]/8
                    for first, second in PAIR_CELLS[:pairs]:
                        assert law[first, second, 1, 1, -1] == minus
                        assert law[first, second, 1, 0, 0] == erasure
                    projected.append((bins[0], bins[1]-pairs*minus, bins[2],
                                      bins[3]-pairs*erasure, bins[4], bins[5],
                                      pairs*(minus+erasure)))
                groups = projected
            row = [value for p, s in zip(*groups, strict=True) for value in split(p, s)]
            assert 0 <= unit - sum(row[1::2]) <= len(row)//2
            bank.append(row + [0]*(28-len(row)))
    return banks


def terminal_row(vertices, denominator):
    assert vertices[0] == (0, denominator) and vertices[-1] == (denominator, 0)
    assert all(0 <= a <= denominator and 0 <= b <= denominator for a, b in vertices)
    subunit = 2**72
    origin = int(center_cut*subunit)

    def bound(x):
        return min((a*x+b*subunit)*unit//(denominator*subunit) for a, b in vertices)

    terminal = [0]*(2*radius+1)
    terminal[radius] = bound(origin)
    negative = positive = origin
    for index in range(1, radius+1):
        negative = negative*height//(height+1)
        positive = min(100*subunit, positive*(height+1)//height)
        terminal[radius-index] = bound(negative)
        terminal[radius+index] = bound(positive)
    return terminal


def encode_rows(rows):
    return "".join(" ".join(map(str, row)) + "\n" for row in rows).encode("ascii")


def raw_hull():
    denominator = 4_000_000
    bases = (0, 1)
    signs = (1, -1)
    zero = balanced(Q(0), (Q(0), Q(0)))
    null_coherences = ((Q(1), Q(0)), (Q(-1), Q(0)), (Q(0), Q(-1)), (Q(0), Q(0)),
                       *((Q(x, 5), Q(y, 5)) for x, y in ((3, -4), (4, -3), (-3, -4), (-4, -3))))
    other_coherences = ((Q(1), Q(0)), (Q(-1), Q(0)), (Q(0), Q(1)), (Q(0), Q(-1)),
                        (Q(0), Q(0)), other_coherence)
    signal_coherences = tuple(
        (Q(x, 100), Q(y, 100)) for x in range(69, 92) for y in range(50, 71)
        if (x-80)**2 + (y-60)**2 <= 100 and x*x + y*y <= 10000
    )
    assert source_coherence in signal_coherences
    assert all(y <= 0 for _, y in null_coherences)
    for coherence in signal_coherences:
        real, imag = scope["registered"]["multiply"]((Q(4, 5), -Q(3, 5)), coherence)
        assert (real-1)**2 + imag**2 <= Q(1, 100)

    def tagged_row(spin, state):
        sectors = {1: zero, -1: zero}
        sectors[spin] = state
        law = scope["full_raw"](sectors)
        row = []
        for basis, sign in product(bases, signs):
            atoms = {law[i, j, basis, spin, sign] for i, j in product(bases, repeat=2)}
            assert len(atoms) == 1
            weight = denominator*atoms.pop()
            assert weight.denominator == 1
            row.append(int(weight))
        returned = 4*sum(row)
        erasure = (Q(16, 25)*denominator-returned)/8
        assert all(p*denominator == erasure for atom, p in law.items() if scope["cell"](atom) == 3)
        return tuple(row)

    def dot(row, counts):
        return sum(weight*n for weight, n in zip(row, counts, strict=True))

    def frontier(points):
        best_miss = denominator + 1
        keep = []
        for size, miss in sorted(set(points)):
            if miss < best_miss:
                best_miss = miss
                keep.append((size, miss))
        return keep

    null_selected = [tagged_row(1, balanced(1, c)) for c in null_coherences]
    signal_low = [tagged_row(1, (Q(1, 4), 1, Q(1, 2), c)) for c in signal_coherences]
    signal_high = [tagged_row(1, balanced(1, c)) for c in signal_coherences]
    other = [tagged_row(-1, balanced(1, c)) for c in other_coherences]
    other_low = [tagged_row(-1, balanced(Q(5, 8), c)) for c in other_coherences]
    assert all(5*x == 8*y for full, low in zip(other, other_low, strict=True)
               for x, y in zip(full, low, strict=True))
    for row in null_selected:
        assert 4*sum(row[2:]) == Q(4, 25)*denominator and row[2] <= row[3]
    for rows, total in ((null_selected, Q(8, 25)), (signal_low, Q(1, 5)),
                        (signal_high, Q(8, 25)), (other, Q(8, 25)), (other_low, Q(1, 5))):
        assert all(4*sum(row) == total*denominator for row in rows)
    common = scope["projection"](scope["full_raw"]({1: zero, -1: zero}))[5]
    assert common == Q(9, 25)
    common_weight = int(common*denominator)

    # Each of four equiprobable flag cells can independently be accepted.
    counts = list(product(range(5), repeat=4))
    selected_risks = {
        (max(dot(row, n) for row in null_selected),
         min(dot(row, n) for row in signal_low),
         min(dot(row, n) for row in signal_high)) for n in counts
    }
    other_risks = frontier(
        (max(dot(row, n) for row in other), denominator-min(dot(row, n) for row in other))
        for n in counts
    )
    risks = set()
    for ns, sl, sh in selected_risks:
        for no, other_miss in other_risks:
            so = denominator - other_miss
            assert 5*so % 8 == 0
            for e in range(9):
                size = max(320000*e, 160000*e+no, ns+max(160000*e, no))
                miss = denominator - min(sl+60000*e+so, sh+min(60000*e+5*so//8, so))
                risks.add((size, miss))
                risks.add((size+common_weight, miss-common_weight))

    hull = []
    for size, miss in frontier(risks):
        while len(hull) >= 2:
            a, b = hull[-2]
            c, d = hull[-1]
            if (c-a)*(miss-d) > (d-b)*(size-c):
                break
            hull.pop()
        hull.append((size, miss))
    assert hull == [(0, denominator), (640000, 3280000), (3520000, 400000), (denominator, 0)]
    print(f"PASS raw groups, {len(null_coherences)} null selected coherences, "
          f"{len(signal_coherences)} signal selected coherences, "
          f"{len(other_coherences)} other-spin coherences, "
          f"{len(selected_risks)} selected triples, {len(other_risks)} other-spin pairs")
    for size, miss in hull:
        print(f"RAW {size} {miss}")
    return hull, denominator


def checked_run(command, **kwargs):
    result = run(command, capture_output=True, **kwargs)
    print(f"exit {result.returncode} {shlex.join(command)}", flush=True)
    result.check_returncode()
    assert not result.stderr, result.stderr
    return result.stdout


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--ubsan", action="store_true")
    options = parser.parse_args()
    with TemporaryDirectory(prefix="folded-selective-converse-") as temp:
        binary = str(Path(temp) / "certificate")
        flags = ["-O3"]
        if options.ubsan:
            flags = ["-O2", "-fsanitize=undefined", "-fno-sanitize-recover=undefined"]
        checked_run(["g++", "-std=c++17", *flags, "-Wall", "-Wextra", "-Werror",
                     str(HERE / "folded-singlet-charged-nine-symbol-converse.cpp"), "-o", binary])
        hull_output = checked_run([binary], text=True)
        print(hull_output, end="", flush=True)
        lines = hull_output.splitlines()
        check_nine_laws(lines)
        h1, h2 = ([tuple(map(int, line.split()[1:])) for line in lines if line.startswith(label)]
                  for label in ("H1 ", "H2 "))
        assert h1 == [(0, 2000), (2000, 0)]
        assert h2 == [(0, 4000000), (640000, 3280000), (3564800, 355200), (4000000, 0)]
        # The H1 endpoints and common nonjoint masses give the same H2
        # support when both nonjoint records are refined. See the proof.
        raw = terminal_row(*raw_hull())
        one = terminal_row(h1, 2000)
        two = terminal_row(h2, 4000000)
        bank_bytes = [encode_rows(rows) for rows in action_banks()]
        header = encode_rows([[radius, count]])
        common = header + bank_bytes[0] + bank_bytes[1]
        one_bytes, two_bytes, raw_bytes = (encode_rows([row]) for row in (one, two, raw))
        baselines = (
            ("R118", (common, one_bytes, two_bytes),
             "b84d9a8751738ef3f47d7992eceedce095931bb485ca1e5cb974862bab6a36c5"),
            ("raw", (common, raw_bytes, two_bytes),
             "c9cd925bd1b15d31b76da1288d0154a3a9637f39190faf5c641e8c2a60fcc2e6"),
            ("two pairs", (header, bank_bytes[0], bank_bytes[2], raw_bytes, two_bytes),
             "1fa1176a2e17601912e0f232f6f0f110acfb61b985416feb8d7851a2020b6e5d"),
            ("three pairs", (bank_bytes[3],),
             "73c9904f4f27f02d1f73c46cff339ea1892a0171aab5786f846cbaa8676f32c9"),
        )
        for label, chunks, expected in baselines:
            checksum = sha256()
            for chunk in chunks:
                checksum.update(chunk)
            digest = checksum.hexdigest()
            assert digest == expected
            print(f"PASS {label} payload SHA256 {digest}", flush=True)

        a = Q(809539, 13750809539)
        w = center_cut * base**2
        target = (Q(1, 100) - a) / (1 - a)
        assert w == Q(1025047023, 10**9) and target == Q(1242714149, 125000000000)
        scenarios = (
            ("final nine", 1, (0, 1291), one_bytes, 5670757493346),
            ("nonjoint refinement", 2, (0, 1280, 1, 11), two_bytes, 5666839076256),
            ("final three raw", 1, (0, 1268, 1, 22, 0, 2), raw_bytes, 5667433430059),
            ("final two raw", 1, (0, 1280, 2, 10, 3, 1, 0, 1), raw_bytes, 5667661983473),
        )
        banks = header + b"".join(bank_bytes)
        for label, tail, schedule, terminal, expected_root in scenarios:
            cap = sum(schedule[1::2]) + tail
            assert cap == (1292 if label == "final nine" else 1293)
            command = [binary, str(tail), *map(str, schedule)]
            output = checked_run(command, input=banks + terminal).decode("ascii")
            print(f"{label}\n{output}", end="", flush=True)
            assert tuple(map(int, output.splitlines()[-1].split())) == (cap, expected_root)
            excess = (1 - a) * (Q(expected_root, unit) - (1 + w) * target)
            assert excess > 0
            print(f"PASS cap {cap} ({label}) charged weighted excess >= {excess}", flush=True)


if __name__ == "__main__":
    main()
