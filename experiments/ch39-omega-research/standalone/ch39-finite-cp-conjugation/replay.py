"""Verify finite conjugation controls for the grounded-shell cubic Higgs pencil."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from types import ModuleType
from urllib.request import urlopen

from flint import acb, acb_mat, arb, ctx


ROOT = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
LAB = "experiments/ch39-omega-research"
SOURCES = {
    "yukawa": ("44565c709255232978daa86b7b553019b312918c",
               "standalone/ch39-cubic-shell-higgs-yukawa/replay.py",
               "dbb30d657118c4caa0b26cd5a7e8e1c37ca35638b9d9118249a3fafd18e25c13"),
    "graph": ("7badc8183762647835a77b384e02cd71df8c2822",
              "replay/ch39-shell-clock-holonomy.py",
              "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"),
    "window": ("31a3360bbac4e72767b4f10b344f66482c8b2904",
               "standalone/ch39-grounded-site-prime19-window/replay.py",
               "c639aeee3ba283888c7df7c432c7071c7aa9f5ba9f679fc17bf3b5811728d0ba"),
}
CONVENTIONS = ("destination_row", "ascending_row")
VARIANTS = ("arithmetic/forward", "arithmetic/directed", "positive/forward", "positive/directed")
CHARGES = (-4, 1, 2)
HARMONICS = tuple((k, l) for k, l in product(range(-4, 5), repeat=2)
                  if k > 0 or (k == 0 and l > 0))
GRID = 16


def load_source(name, source_dir):
    commit, path, digest = SOURCES[name]
    if source_dir is None:
        with urlopen(f"{ROOT}/{commit}/{LAB}/{path}", timeout=30) as response:
            data = response.read()
    else:
        data = (source_dir / commit / path).read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected source bytes at {commit}:{path}")
    module = ModuleType(name)
    exec(compile(data, path, "exec"), module.__dict__)
    return module


def enclose(value, places=27):
    assert value.is_finite()
    scaled = value * 10**places
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz()), places]


class Shell:
    def __init__(self, graph, yuk):
        self.yuk = yuk
        sites, self.edges, _ = graph.build()
        n = len(sites)
        assert n == 19 and len(self.edges) == 270 and sites[6] == (13, 13, 23)
        r = [sites.index((y, z, x)) for x, y, z in sites]
        j = [sites.index((y, x, z)) for x, y, z in sites]
        for (i, l), (a, b, (u, v)) in self.edges.items():
            assert self.edges[r[i], r[l]] == (a, b, (u, v))
            assert self.edges[j[i], j[l]] == (a, b, (u, -v))
            assert self.edges[l, i] == (-a, -b, (u, -v))
        rotation, reflection = yuk.perm_matrix(r), yuk.perm_matrix(j)
        omega = acb(-1, arb(3).sqrt()) / 2
        char = (yuk.identity(n) + rotation*omega.conjugate() + rotation**2*omega) / 3
        seeds = [i for i in range(n) if i < min(r[i], r[r[i]])]
        assert len(seeds) == 6 and 6 in seeds
        e = seeds.index(6)
        self.basis = yuk.matrix_columns([yuk.normalize(yuk.column(char, i)) for i in seeds])
        self.dual = yuk.adjoint(self.basis)
        self.s = self.dual * reflection * self.basis.conjugate()
        self.frame = self.dual * yuk.matrix_columns([
            yuk.normalize(yuk.column(char, 0) - yuk.column(char, 2)),
            yuk.normalize(yuk.column(char, 9) - yuk.column(char, 10)),
            yuk.column(self.basis, e),
        ])
        self.degrees = Counter(i for i, _ in self.edges)
        neutral = acb_mat([[self.degrees[i] if i == l else -int((i, l) in self.edges)
                            for l in range(n)] for i in range(n)])
        for k, level in enumerate((11, 17, 19)):
            vec = yuk.column(self.basis*self.frame, k)
            assert (neutral*vec - vec*level).contains(acb_mat(n, 1))
        vertex = acb_mat(n, n)
        site_source = yuk.column(char, 6)*3
        for i in range(n):
            vertex[i, i] = -5*site_source[i, 0]
        self.source = acb_mat(6, 6)
        self.source[e, e] = -5
        assert (self.basis.transpose()*vertex*self.basis).contains(self.source)
        assert (self.s.conjugate()*self.source.conjugate()*yuk.adjoint(self.s)
                - self.source).contains(acb_mat(6, 6))
        assert ((yuk.identity(6) - self.frame*yuk.adjoint(self.frame))
                * self.s * self.frame.conjugate()).contains(acb_mat(6, 3))
        assert (self.s*self.s.conjugate()).contains(yuk.identity(6))
        self.terms = {}
        for q in CHARGES:
            terms = {(0, 0): acb_mat(n, n)}
            for i, degree in self.degrees.items():
                terms[0, 0][i, i] = degree
            for (i, l), (a, b, (u, v)) in self.edges.items():
                berry = acb(u, arb(3).sqrt()*v)/arb(u*u+3*v*v).sqrt()
                if (a, b) not in terms:
                    terms[a, b] = acb_mat(n, n)
                terms[a, b][l, i] = -(berry**q)
            for convention in CONVENTIONS:
                self.terms[convention, q] = {
                    k: self.dual * (matrix if convention == "destination_row" else matrix.transpose())
                    * self.basis for k, matrix in terms.items()
                }
        ref = (1 - arb(244)/1734).acos()
        self.frequencies = [(1 - arb(d)/1734).acos() - ref for d in (724, 804)]

    def blocks(self, convention, height, clocks, check):
        u, v = clocks
        blocks = {}
        for q in CHARGES:
            powers = {(0, 0): acb(1), (1, 0): u**q, (0, 1): v**q}
            powers[-1, 0], powers[0, -1] = powers[1, 0].conjugate(), powers[0, 1].conjugate()
            terms = self.terms[convention, q]
            blocks[q] = [sum((matrix * (powers[k] if direction == 1 else powers[k].conjugate())
                              for k, matrix in terms.items()), acb_mat(6, 6))
                         for direction in (1, -1)]
            if check:
                for direction, block in zip((1, -1), blocks[q]):
                    h = self.yuk.hopping(self.edges, self.degrees, q, direction*height)
                    if convention == "ascending_row":
                        h = h.transpose()
                    assert (block - self.dual*h*self.basis).contains(acb_mat(6, 6))
                plus, minus = blocks[q]
                assert (minus - self.s*plus.conjugate()*self.yuk.adjoint(self.s)
                        ).contains(acb_mat(6, 6))
        return blocks

    def mixing(self, blocks, check):
        yuk = self.yuk
        direction_count = 2 if check else 1
        frames = {}
        for q, (plus, minus) in blocks.items():
            diff = plus**3 - minus**3
            try:
                eig = yuk.spectrum(diff)
                assert eig[2] < 0 < eig[3]
                frames[q] = [yuk.positive_frame(d, values) for d, values in
                             [(diff, eig), (-diff, [-x for x in reversed(eig)])][:direction_count]]
            except (ValueError, AssertionError):
                if check:
                    raise
                frames[q] = [None]
        derivatives = {}
        for sector in ("up", "down"):
            ql, qr = yuk.SECTORS[sector]
            derivatives[sector] = [yuk.pieces(l.transpose(), r, self.source)[-1]
                                   for l, r in zip(blocks[ql], blocks[qr])]
            if check:
                for l, r, w in zip(blocks[ql], blocks[qr], derivatives[sector]):
                    yuk.check_block_derivative(l.transpose(), r, self.source, w)
        result = {}
        for variant in VARIANTS:
            carrier, response = variant.split("/")
            rows = []
            for d in range(direction_count):
                spectra, projectors = {}, {}
                for sector, words in derivatives.items():
                    ql, qr = yuk.SECTORS[sector]
                    left, right = ((self.frame, self.frame) if carrier == "arithmetic" else
                                   (frames[ql][d], frames[qr][d]))
                    if left is None or right is None:
                        break
                    word = words[d] if response == "forward" else words[d] - words[1-d]
                    y = left.transpose()*word*right
                    gram = y.conjugate()*y.transpose()
                    try:
                        levels = yuk.spectrum(gram)
                        assert levels[0] > 0
                    except (ValueError, AssertionError):
                        if check:
                            raise
                        break
                    spectra[sector] = [x.sqrt() for x in levels]
                    projectors[sector] = [yuk.spectral_projector(gram, levels, i) for i in range(3)]
                if len(projectors) == 2:
                    rows.append(mixing_readout(projectors, spectra, variant, check))
                else:
                    rows.append(None)
            result[variant] = rows
        return result


def mixing_readout(projectors, spectra, variant, check):
    up, down = (projectors[k] for k in ("up", "down"))
    overlaps = [(p*q).trace().real for p in up for q in down]
    jarlskog = (up[0]*down[0]*up[1]*down[1]).trace().imag
    if variant == "arithmetic/directed":
        assert jarlskog.contains(0)
        jarlskog = arb(0)
    if not check:
        return jarlskog, overlaps
    c13sq = 1 - overlaps[2]
    s12, s23, s13 = overlaps[1]/c13sq, overlaps[5]/c13sq, overlaps[2]
    angles = [x.sqrt().asin() for x in (s12, s23, s13)]
    cross = (s12*(1-s12)*s23*(1-s23)*s13).sqrt()
    sin_delta = jarlskog/(cross*c13sq)
    cos_delta = (overlaps[3]-s12*(1-s23)-(1-s12)*s23*s13)/(2*cross)
    assert (sin_delta**2 + cos_delta**2).contains(1)
    masses = [x for sector in ("up", "down") for x in spectra[sector]]
    ratios = [x for sector in ("up", "down") for x in
              [v/spectra[sector][-1] for v in spectra[sector][:-1]]]
    return {"jarlskog": [jarlskog], "sin_delta": [sin_delta], "cos_delta": [cos_delta],
            "angles_12_23_13_rad": angles, "modulus_squared_row_major": overlaps,
            "masses_u_c_t_d_s_b": masses, "ratios_u_t_c_t_d_b_s_b": ratios}


def paired_witness(yuk, shell, index):
    height, guard = yuk.zero_height(index)
    turns = [frequency*height/(2*arb.pi()) for frequency in shell.frequencies]
    clocks = [acb(0, 2*arb.pi()*t).exp() for t in turns]
    record = {}
    for convention in CONVENTIONS:
        blocks = shell.blocks(convention, height, clocks, check=True)
        if index == 1:
            plus, minus = blocks[1]
            det = (plus**3-minus**3).det().real
            limits = (("-0.000001094595", "-0.000001094594") if convention == "destination_row"
                      else ("-0.000004074227", "-0.000004074226"))
            assert arb(limits[0]) < det < arb(limits[1])
        rows = shell.mixing(blocks, check=True)
        for plus, minus in rows.values():
            for key, entries in plus.items():
                sign = -1 if key in ("jarlskog", "sin_delta") else 1
                assert all((x-sign*y).contains(0) for x, y in zip(entries, minus[key]))
        record[convention] = {
            key: [dict((k, [enclose(x) for x in v]) for k, v in row.items()) for row in pair]
            for key, pair in rows.items()
        }
    return {"role": yuk.ZEROS[index], "height": enclose(height), "zero_certificate": guard,
            "clock_turns_mod_1": [enclose(t-t.floor()) for t in turns],
            "plus_then_conjugate": record}


class FlavorSums:
    def __init__(self, exact_zero):
        self.exact_zero = exact_zero
        self.counts = Counter()
        self.mass = [{}, {}]
        self.totals = [[arb(0) for _ in range(12)] for _ in self.mass]
        self.maximum = arb(0)

    def add(self, row, weights):
        if row is None:
            j, probs = arb(0, arb(1)/6), [arb("0.5", "0.5")]*9
        else:
            j, probs = row
        if self.exact_zero:
            j = arb(0)
        status = ("positive" if j > 0 else "negative" if j < 0 else
                  "inactive" if self.exact_zero else "unresolved")
        large = ("above" if abs(j) > arb("0.0000315") else
                 "below" if abs(j) < arb("0.0000315") else "unresolved")
        self.counts[status] += 1
        self.counts[f"threshold_{large}"] += 1
        self.maximum = self.maximum.max(abs(j))
        for weight, mass, sums in zip(weights, self.mass, self.totals):
            for label in (status, f"threshold_{large}"):
                mass[label] = mass.get(label, arb(0)) + weight
            for i, value in enumerate((j, abs(j), j*j, *probs)):
                sums[i] += weight*value

    def report(self, totals):
        data = {"counts": dict(self.counts), "max_abs_jarlskog": enclose(self.maximum)}
        for name, total, mass, sums in zip(("unweighted", "W_weighted"), totals, self.mass, self.totals):
            def fraction(lower, unresolved):
                bounds = lower/total, (lower + unresolved)/total
                return [max(0, enclose(bounds[0])[0]), min(10**27, enclose(bounds[1])[1]), 27]

            active = mass.get("positive", 0) + mass.get("negative", 0)
            data[name] = {
                "cp_active_fraction": fraction(active, mass.get("unresolved", 0)),
                "abs_J_above_0.0000315_fraction": fraction(
                    mass.get("threshold_above", 0), mass.get("threshold_unresolved", 0)),
                "positive_and_negative_weight_fractions": [enclose(mass.get(k, 0)/total)
                                                           for k in ("positive", "negative")],
                "mean_J_mean_abs_J_mean_J_squared": [enclose(x/total) for x in sums[:3]],
                "mean_modulus_squared_row_major": [enclose(x/total) for x in sums[3:]],
            }
        return data


def prefix_control(shell, window):
    cutoffs = {n: t for t, n in window.CUTOFFS.items()}
    zeros = acb.zeta_zeros(1, max(cutoffs)+1)
    assert len(zeros) == max(cutoffs)+1 and all(z.real == arb(1)/2 for z in zeros)
    assert all(a.imag < b.imag for a, b in zip(zeros, zeros[1:]))
    for count, cutoff in cutoffs.items():
        assert zeros[count-1].imag < cutoff < zeros[count].imag
        assert arb(cutoff).zeta_nzeros() == count
    total_W = arb(0)
    labels = [f"{k},{l}" for k, l in HARMONICS] + ["log19"]
    modes = [[acb(0) for _ in labels] for _ in range(2)]
    cells = [[arb(0) for _ in range(GRID*GRID)] for _ in range(2)]
    sums = {(c, v): FlavorSums(v == "arithmetic/directed")
            for c, v in product(CONVENTIONS, VARIANTS)}
    report = {}
    threshold_witnesses = []
    pi2 = 2*arb.pi()
    log19 = arb(19).log()
    for ordinal, z in enumerate(zeros[:-1], 1):
        height = z.imag
        weights = arb(1), window.window(height)
        assert weights[1] > 0
        total_W += weights[1]
        phases = [x*height for x in shell.frequencies]
        clocks = [acb(0, angle).exp() for angle in phases]
        u, v = [{k: clock**k for k in range(-4, 5)} for clock in clocks]
        values = [u[k]*v[l] for k, l in HARMONICS] + [acb(0, log19*height).exp()]
        xy = [int((x*GRID/pi2).floor().unique_fmpz()) % GRID for x in phases]
        for weight, moments, grid in zip(weights, modes, cells):
            grid[xy[0]*GRID + xy[1]] += weight
            for i, moment in enumerate(values):
                moments[i] += moment*weight
        for convention in CONVENTIONS:
            blocks = shell.blocks(convention, height, clocks, check=False)
            for name, (positive,) in shell.mixing(blocks, check=False).items():
                sums[convention, name].add(positive, weights)
                if positive is not None and abs(positive[0]) > arb("0.0000315"):
                    j, probs = positive
                    c13sq = 1 - probs[2]
                    angles = [x.sqrt().asin() for x in (probs[1]/c13sq, probs[5]/c13sq, probs[2])]
                    threshold_witnesses.append({
                        "ordinal": ordinal, "height": enclose(height), "W": enclose(weights[1]),
                        "convention": convention, "variant": name,
                        "jarlskog": enclose(j), "angles_12_23_13_rad": [enclose(x) for x in angles],
                        "modulus_squared_row_major": [enclose(x) for x in probs],
                    })
        if ordinal in cutoffs:
            totals = arb(ordinal), total_W
            clock_stats = {}
            for label, total, moments, grid in zip(("unweighted", "W_weighted"), totals, modes, cells):
                tv = sum(abs(value/total - arb(1)/GRID**2) for value in grid)/2
                clock_stats[label] = {
                    "moments_real_imag": {
                        k: [enclose(v.real/total), enclose(v.imag/total)] for k, v in zip(labels, moments)
                    },
                    "inversion_paired_moments_real": {
                        k: enclose(v.real/total) for k, v in zip(labels, moments)
                    },
                    "grid_total_variation_to_uniform": enclose(tv),
                    "inversion_paired_grid_total_variation_to_uniform": enclose(
                        sum(abs((grid[x*GRID+y]+grid[(-x-1)%GRID*GRID+(-y-1)%GRID])
                                /(2*total)-arb(1)/GRID**2)
                            for x, y in product(range(GRID), repeat=2))/2),
                }
            report[cutoffs[ordinal]] = {
                "actual_zero_count": ordinal, "sum_W": enclose(total_W),
                "abs_J_above_0.0000315_witnesses": list(threshold_witnesses),
                "last_and_next_heights": [enclose(t.imag) for t in zeros[ordinal-1:ordinal+1]],
                "clock": clock_stats, "flavor": {
                    c: {v: sums[c, v].report(totals) for v in VARIANTS} for c in CONVENTIONS
                },
            }
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, help="optional directory of pinned source bytes")
    parser.add_argument("--bits", type=int, choices=(256, 320), default=256)
    args = parser.parse_args()
    ctx.prec = args.bits
    yuk, graph, window = (load_source(name, args.source_dir)
                          for name in ("yukawa", "graph", "window"))
    shell = Shell(graph, yuk)
    witnesses = {i: paired_witness(yuk, shell, i) for i in yuk.ZEROS}
    print(json.dumps({
        "sources_commit_path_sha256": SOURCES, "orientation_generator": "(y,z,x), eigenvalue exp(2*pi*i/3)",
        "source_site": [13, 13, 23], "source_strength": -5, "clock_chords_and_reference": [724, 804, 244],
        "torus_grid_per_axis": GRID,
        "inversion_pair": {"mean_J": 0, "mean_sin_delta_on_simple_rows": 0,
                           "CP_even_readouts_and_active_fractions_unchanged": True},
        "predesignated_zero_comparisons": witnesses, "finite_complete_prefixes": prefix_control(shell, window),
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must remain enabled.")
    main()
