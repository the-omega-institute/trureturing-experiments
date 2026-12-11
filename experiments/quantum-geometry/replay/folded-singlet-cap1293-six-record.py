"""Exact replay of two ordered six-record cuts and the R156 depth-five witness."""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction as F
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
import sys

CAP, PARENT, LEAF = 1293, 1291, 1285
Q, U, W, K = 10**24, 2**48-1, 10**18, 16000
PREFIXES = tuple(product(range(9), repeat=2))
SLOPES = (F(16053357, 15625000), F(256197257, 250000000))
CHARGE, TARGET = F(809539, 13750809539), F(1, 100)
LAB_SOURCE = Path("experiments/quantum-geometry/folded-singlet-herald-transport.md")
LAB_ROW_SECTIONS_SHA256 = "5e63f844b0a8a309855cebd131a835a50f3b42520fcf477806909fadd2af55d1"
LAB_ROW_SECTIONS = (('### Phase-invariant comparison with detection erasures', 'Either basis alone'), ('### Fixed-sample test of the calibrated', 'The hosted run covers the merged baseline.'))
WITNESS_SHA256 = "eb7b32694b78a4c38f1624763fb8defbacf1d94ead24a249346db0415b0d8b99"
FIXTURE_SHA256 = "50a453fcac7c73c5c5f335907a83020515c4f706b4eea915ebbaa015ca660bd7"


def physical_rows():
    """Apply the lab's signed Born law and fair basis draw at the attained points."""
    herald = F(16, 25)

    def row(r0, r1, geometric_mean, real, imag):
        assert geometric_mean**2 == r0*r1
        assert 0 <= r0 <= 1 and 0 <= r1 <= 1 and real**2 + imag**2 <= 1
        selected_y = herald*(r0+r1)/8
        plus = herald*(r0+r1+2*geometric_mean*imag)/16
        other = herald/2  # Both survivals in the other spin sector are one.
        joint_erasure = herald-2*selected_y-other
        nonjoint = (1-herald)/2
        return (plus, selected_y-plus, selected_y, joint_erasure/2, joint_erasure/2,
                other/2, other/2, nonjoint, nonjoint)

    null = row(F(31, 50), F(31, 50), F(31, 50), F(16, 25), 0)
    real, imag = F(4, 5), F(1, 2)
    gain_re, gain_im = (4*real+3*imag)/5, (4*imag-3*real)/5
    signal = row(F(1, 4), 1, F(1, 2), real, imag)
    assert 0 == null[0]-null[1] and null[2] <= F(4, 25)
    assert 2*signal[2] + signal[5] + signal[6] == F(13, 25)
    assert (gain_re-1)**2 + gain_im**2 == F(1, 100)
    assert min(null+signal) > 0 and sum(null) == sum(signal) == 1
    return null, signal


def grid_weights():
    weights = [0]*(2*K+1)
    weights[K] = 1023*W//1000
    for j in range(1, K+1):
        weights[K+j] = (1001*weights[K+j-1]+999)//1000
        weights[K-j] = (1000*weights[K-j+1]+1000)//1001
    return weights


class Envelope:
    """Upper envelope of c/U - (w/W)x and zero on the unit interval."""

    def __init__(self, lines):
        self.lines = []
        starts = []
        for w, c in [*reversed(lines), (0, 0)]:
            while self.lines:
                old_w, old_c = self.lines[-1]
                cross = F(W*(old_c-c), U*(old_w-w))
                if len(self.lines) == 1 or cross > starts[-1]:
                    break
                self.lines.pop()
                starts.pop()
            starts.append(cross if self.lines else None)
            self.lines.append((w, c))
        self.starts = starts[1:]
        self.points = [F(0), *(x for x in self.starts if 0 < x < 1), F(1)]
        self.gradients = [
            -F(self.line_at(x)[0], W) for x in self.points[:-1]
        ]
        assert all(a < b for a, b in pairwise(self.gradients))

    def line_at(self, x):
        return self.lines[bisect_right(self.starts, x)]

    def ordinate(self, x):
        w, c = self.line_at(x)
        return F(c, U)-F(w, W)*x

    def minimizer(self, slope):
        return self.points[bisect_left(self.gradients, -slope)]

    def support(self, slope):
        x = self.minimizer(slope)
        return slope*x + self.ordinate(x)


def tilted_masses(rows):
    null, signal = rows
    levels = [Counter({F(1): F(1)})]
    for _ in range(PARENT-LEAF):
        children = Counter()
        for ratio, mass in levels[-1].items():
            for n, s in zip(null, signal, strict=True):
                children[ratio*n/s] += mass*s
        assert sum(children.values()) == sum(r*q for r, q in children.items()) == 1
        levels.append(children)
    return levels


def bracketing_index(weights, w):
    assert weights[0] <= w <= weights[-1]
    return min(bisect_right(weights, w)-1, len(weights)-2)


def root_risk(matrix, bank, denominator):
    inner = [max(sum(weight*risk for weight, risk in zip(row, branch, strict=True))
                 for row in bank) for branch in matrix]
    upper = max(sum(weight*risk for weight, risk in zip(row, inner, strict=True))
                for row in bank)
    return CHARGE + (1-CHARGE)*F(upper, denominator**2*Q)


def verify(fixture):
    weights = grid_weights()
    sparse = {int(h): dict(cells) for h, cells in fixture["grid_cells"].items()}
    assert sorted(sparse) == list(range(LEAF, PARENT+1))
    assert all(0 <= j < len(weights) and 0 <= c <= U for row in sparse.values()
               for j, c in row.items())
    envelopes = {h: Envelope([(weights[j], c) for j, c in sorted(row.items())])
                 for h, row in sparse.items()}
    rows = physical_rows()
    null, signal = rows
    levels = tilted_masses(rows)
    assert (len(levels[5]), len(levels[6])) == (126, 210)

    @cache
    def nested(leaf, h, slope):
        ordinary = envelopes[h].support(slope)
        if h == leaf:
            return ordinary
        pasted = sum(s*nested(leaf, h-1, slope*n/s)
                     for n, s in zip(null, signal, strict=True))
        return max(ordinary, pasted)

    witness = fixture["witness"]
    raw = (json.dumps(witness, sort_keys=True, separators=(",", ":"))+"\n").encode()
    assert sha256(raw).hexdigest() == WITNESS_SHA256
    assert witness["denominator"] == Q
    layers = {int(h): nodes for h, nodes in witness["layers_by_horizon"].items()}
    assert sorted(layers) == list(range(LEAF+1, PARENT+1))
    dispatch = witness["parent_dispatch_row_major"]
    assert len(dispatch) == len(PREFIXES)
    usage, minima, stored = Counter(dispatch), {}, {}
    for h in range(PARENT, LEAF, -1):
        nodes = layers[h]
        assert set(usage) == set(range(len(nodes)))
        assert sum(usage.values()) == 81*9**(PARENT-h)
        stored[h] = len(nodes)
        next_usage = Counter()
        min_slack = F(1)
        for i, (a, b, children) in enumerate(nodes):
            assert 0 <= a <= Q and 0 <= b <= Q
            min_slack = min(min_slack, F(b, Q)-envelopes[h].ordinate(F(a, Q)))
            if h == LEAF+1:
                assert children == []
                continue
            assert len(children) == 9 and all(0 <= j < len(layers[h-1]) for j in children)
            for k, row in enumerate(rows):
                assert (a, b)[k] >= sum(p*layers[h-1][j][k]
                                       for p, j in zip(row, children, strict=True))
            for j in children:
                next_usage[j] += usage[i]
        assert min_slack >= 0
        minima[h] = str(min_slack)
        usage = next_usage

    prior_cuts = [(F(v), F(c)) for v, c in fixture["inherited_cuts"]]
    assert len(prior_cuts) == 8
    for v in SLOPES:
        prior_cuts.extend((v, nested(leaf, PARENT, v)) for leaf in (1287, 1286))
    size, miss = (witness[k] for k in ("size_numerators", "miss_numerators"))
    pairs, edited = {}, []
    for ((i, j), node, (al, ah, bl, bh), prior_miss) in zip(
            PREFIXES, dispatch, fixture["incumbent_bounds"], fixture["prior_misses"], strict=True):
        a, b, _ = layers[PARENT][node]
        A, B = size[i][j], miss[i][j]
        assert 0 <= a <= A == ah <= Q and 0 <= b <= B <= Q
        for slope, intercept in prior_cuts:
            assert (slope*a+b)/Q >= intercept
        if prior_miss < bl:
            assert (a,b) == (A,B) and prior_miss < b < bl
            edited.append((i,j))
        else:
            assert (a,b,B,prior_miss) == (al,bl,bh,bh)
        pairs[i,j] = (A,B)

    banks, bank_denominator = fixture["banks"], fixture["bank_denominator"]
    assert tuple(map(len, banks)) == (6, 6)
    assert all(len(row) == 9 and min(row) >= 0 and sum(row) == bank_denominator
               for bank in banks for row in bank)
    charged = [root_risk(matrix, bank, bank_denominator)
               for matrix, bank in zip((size, miss), banks, strict=True)]
    assert max(charged) < TARGET

    cuts, covered = [], []
    lifted = [row[:] for row in miss]
    for v in SLOPES:
        masses = levels[-1]
        flat = sum(q*envelopes[LEAF].support(v*r) for r,q in masses.items())
        interpolation = F(0)
        for ratio, mass in masses.items():
            w = W*v*ratio
            j = bracketing_index(weights, w)
            t = (w-weights[j])/(weights[j+1]-weights[j])
            c = (1-t)*sparse[LEAF][j] + t*sparse[LEAF][j+1]
            interpolation += mass*F((c*Q/U)//1,Q)
        depth5, depth6 = (nested(h, PARENT, v) for h in (1286, 1285))
        assert interpolation <= flat <= depth6 and depth5 < depth6
        for (i, j), (a, _) in pairs.items():
            needed = -((v*a-Q*depth6)//1)  # Ceiling in the witness lattice.
            lifted[i][j] = max(lifted[i][j], needed)
        floors = {name: (Q*value)//1 for name, value in
                  (("interpolated6", interpolation), ("flat6", flat),
                   ("nested5", depth5), ("nested6", depth6))}
        excluded = {}
        for name, rhs in floors.items():
            excluded[name] = [(i, j) for (i,j),(a,b) in pairs.items() if v*a+b < rhs]
        assert excluded["nested5"] == []
        rejected = excluded["interpolated6"]
        assert rejected and rejected == excluded["flat6"] == excluded["nested6"]
        deficits = {str(i)+","+str(j): str((floors["interpolated6"]
                                         -v*pairs[i,j][0]-pairs[i,j][1])/Q)
                    for i,j in rejected}
        cuts.append(dict(slope=str(v), floors=floors, excluded=rejected, deficits=deficits))
        covered.extend(rejected)
    assert sorted(covered) == edited and len(edited) == 12
    lifted_count = sum(lifted[i][j] > miss[i][j] for i,j in PREFIXES)
    lifted_risk = root_risk(lifted, banks[1], bank_denominator)
    assert lifted_count == len(edited) and charged[1] < lifted_risk < TARGET

    return dict(paid_cap=CAP, parent_horizon=PARENT, six_record_leaf_horizon=LEAF,
                ordered_words=9**(PARENT-LEAF), ratio_groups=len(levels[-1]), cuts=cuts,
                original_depth_five=dict(ordered_parents=len(pairs), edited=len(edited),
                    stored_nodes=stored, minimum_ordinary_slack=minima,
                    charged_risks=list(map(str,charged)),
                    charged_slack=[str(TARGET-risk) for risk in charged]),
                two_cut_only_miss_lift=dict(edited=lifted_count, charged_miss=str(lifted_risk),
                    charged_miss_slack=str(TARGET-lifted_risk)),
                deterministic_cap1293="open")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lab-root", type=Path, default=Path(__file__).resolve().parents[3])
    args = parser.parse_args()
    if sys.flags.optimize:
        parser.error("run Python with assertions enabled")
    path = args.lab_root/LAB_SOURCE
    if not path.is_file():
        parser.error(f"physical row source is missing: {path}")
    document = path.read_text(encoding="utf-8")
    sections = []
    for start, stop in LAB_ROW_SECTIONS:
        if document.count(start) != 1 or document.count(stop) != 1:
            parser.error(f"physical row section boundaries differ: {path}")
        left, right = document.index(start), document.index(stop)
        if right <= left:
            parser.error(f"physical row sections are out of order: {path}")
        sections.append(document[left:right].strip())
    if sha256("\n\n".join(sections).encode()).hexdigest() != LAB_ROW_SECTIONS_SHA256:
        parser.error(f"physical row sections differ: {path}")
    raw = decompress(Path(__file__).with_suffix(".json.gz").read_bytes())
    if sha256(raw).hexdigest() != FIXTURE_SHA256:
        parser.error("rational fixture hash mismatch")
    print(json.dumps(verify(json.loads(raw)), indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
