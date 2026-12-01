"""复算第 34 枚双钟地址中心色的全格惯性和精确曲率。"""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
BASELINE = "8f928d32358c99dc30dfecc693fa3170d832c50d"
SOURCE = ROOT / "ch39-real34-curved-color-powers.py"
SOURCE_HASH = "905ce50a99b8c6c62f0659e6a2bd097e382ee4ac3a7fde9ea8403f32685d0287"
ZERO = (0, 0)
ORIGIN = (0, 0, 0, 0)
CHARACTERS = tuple(product(range(3), repeat=2))
SCALE = 10**12


def emit(**fields):
    print(json.dumps(fields, ensure_ascii=False, sort_keys=True), flush=True)


def opposite(character):
    return tuple(-value % 3 for value in character)


def curvature(edges, shift, side):
    pairs = tuple(combinations(range(4), 2))
    histograms = {pair: Counter() for pair in pairs}
    at_origin = []
    for site in product(range(side), repeat=4):
        endpoint = site
        total = [0, 0]
        for direction in range(5):
            p, q = edges.get((endpoint, direction), ZERO)
            total[0] += p
            total[1] += q
            endpoint = shift(endpoint, direction)
        assert endpoint == site and total == [0, 0]
        for i, j in pairs:
            a = edges.get((site, i), ZERO)
            b = edges.get((shift(site, i), j), ZERO)
            c = edges.get((shift(site, j), i), ZERO)
            d = edges.get((site, j), ZERO)
            address = tuple(w + x - y - z for w, x, y, z in zip(a, b, c, d))
            histograms[i, j][tuple(value % 3 for value in address)] += 1
            if site == ORIGIN:
                at_origin.append(address)
    assert at_origin[0] == (2, 0) and at_origin[-1] == (0, -2)
    assert aperiodic_origin_windings(edges, shift, side) == [ZERO] * 4

    labels = [f"{i+1}{j+1}" for i, j in pairs]
    result = {}
    for a, b in CHARACTERS:
        blocks = {}
        for label, counts in zip(labels, histograms.values()):
            residues = [0, 0, 0]
            for (p, q), count in counts.items():
                residues[(a * p + b * q) % 3] += count
            assert sum(residues) == side**4
            blocks[label] = residues
        generators = (2 * a % 3, -2 * b % 3)
        nontrivial = sum(row[1] + row[2] for row in blocks.values())
        assert (nontrivial == 0) == ((a, b) == ZERO)
        result[a, b] = (generators, nontrivial)
        emit(kind="curvature", character=(a, b), origin_12_34=generators,
             plaquettes=blocks, nonidentity=nontrivial,
             holonomy_order=1 if (a, b) == ZERO else 3)
    assert len({row[0] for row in result.values()}) == 9
    return result


def aperiodic_origin_windings(edges, shift, side):
    addresses = []
    for direction in range(4):
        site = ORIGIN
        p = q = 0
        for _ in range(side):
            x, y = edges.get((site, direction), ZERO)
            p += x
            q += y
            site = shift(site, direction)
        assert site == ORIGIN
        addresses.append((p, q))
    return addresses


def schur_defect(base, acb, hops, links, angles, roots, power, character):
    a, b = character
    matrix = base * 1
    changes = {}
    for i, j, direction, p, q in links:
        key = direction, p, q
        if key not in changes:
            clock = power * (p * angles[0] + q * angles[1])
            phase = acb(0, clock).exp() * roots[(a * p + b * q) % 3]
            changes[key] = hops[direction] * (phase - 1)
        change = changes[key]
        for s, t in product(range(4), repeat=2):
            matrix[i + s, j + t] += change[s, t]
            matrix[j + t, i + s] += change[s, t].conjugate()
    return matrix


def main():
    if not __debug__:
        raise RuntimeError("区间认证必须启用断言")
    assert sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_HASH
    source = run_path(str(SOURCE))
    acb, arb, ctx, np = (source[key] for key in ("acb", "arb", "ctx", "np"))
    side, half, shift = (source[key] for key in ("SIDE", "FREE_HALF", "shift"))
    ctx.threads = 1
    ctx.prec = 160
    code, angles = source["read_clock"]()
    assert code == 134226472257958000429592147
    ctx.prec = 128
    edges, sites = source["addresses"](angles)
    emit(kind="input", baseline=BASELINE, zero=34, height_code=code,
         height_sha256=source["HEIGHT_HASH"], source_sha256=SOURCE_HASH,
         lattice=[side] * 4, free_half=half, mass="139/40",
         edges=len(edges), sites=len(sites), precision_bits=ctx.prec)
    curvature_rows = curvature(edges, shift, side)

    gamma5, hops = source["spin"]()
    base, error = source["inverse_certificate"](source["free_green"](sites, gamma5, hops))
    offsets = {site: 4 * n for n, site in enumerate(sites)}
    links = [(offsets[x], offsets[shift(x, d)], d, p, q)
             for (x, d), (p, q) in edges.items()]
    roots = (acb(1), acb(0, 2 * arb.pi() / 3).exp(), acb(0, -2 * arb.pi() / 3).exp())

    def certify(matrix):
        values, vectors = np.linalg.eigh(np.asarray(matrix.tolist(), dtype=complex))
        result = source["shifted_congruence"](matrix, error, values, vectors)
        if result is None:
            raise ArithmeticError("区间合同未认证所提名的惯性与谱隙")
        return result

    free_counts, _ = certify(base)
    assert free_counts == [518, 518]
    indices = {(0, ZERO): 0}
    gaps = {(0, ZERO): SCALE // 10}
    emit(kind="line", power=0, character=ZERO, schur=free_counts,
         inertia=[half, half, 0], index=0, full_gap_ticks=SCALE // 10)

    jobs = [(power, ZERO) for power in (1, 2, 3)]
    for character in CHARACTERS[1:]:
        if character < opposite(character):
            jobs.append((0, character))
        jobs.extend((power, character) for power in (1, 2))
    jobs.extend((power, ZERO) for power in (23, 24, 25, 26, 27))
    for power, character in jobs:
        matrix = schur_defect(base, acb, hops, links, angles, roots, power, character)
        counts, gap = certify(matrix)
        inertia = source["full_inertia"](counts, free_counts)
        index = inertia[0] - half
        # 支撑逆恒等式及自由核、扰动的统一范数界。
        full_gap = 1 / (10 + 100 * (20 + 400 / gap))
        ticks = int((full_gap * SCALE).lower().fmpq().floor())
        assert ticks > 0 and arb(ticks) / SCALE < full_gap
        indices[power, character] = index
        gaps[power, character] = ticks
        if power == 0:
            indices[power, opposite(character)] = index
            gaps[power, opposite(character)] = ticks
        emit(kind="line", power=power, character=character, schur=counts,
             inertia=inertia, index=index, full_gap_ticks=ticks,
             schur_gap_lower=gap.lower().str(12))

    def line_key(power, character):
        return (power, character) if power >= 0 else (-power, opposite(character))

    passing = []
    all_gaps = []
    for character in CHARACTERS:
        per_color = {}
        rep_gaps = {}
        for name, charge, weak, triality in source["REPRESENTATIONS"]:
            assert (2 * triality + 3 * (len(weak) - 1) + charge) % 6 == 0
            char = tuple(triality * x % 3 for x in character)
            terms = [line_key((charge + w) // 2, char) for w in weak]
            assert all((charge + w) % 2 == 0 for w in weak)
            per_color[name] = sum(indices[key] for key in terms)
            rep_gaps[name] = min(gaps[key] for key in terms)
        total = {name: value * (1 if name in ("L", "e^c") else 3)
                 for name, value in per_color.items()}
        if all(value == 3 for value in per_color.values()):
            passing.append(character)
        if character == ZERO:
            assert tuple(per_color.values()) == (3, 3, 0, 3, 3)
        all_gaps.extend(rep_gaps.values())
        emit(kind="representations", character=character,
             per_color_or_singlet=per_color, total=total, full_gap_ticks=rep_gaps,
             nonidentity_plaquettes=curvature_rows[character][1])

    control = {}
    for r in (-25, 0, 25):
        terms = source["index_requirements"](r)
        control[r] = {name: sum(indices[power, ZERO] for power in powers)
                      for name, powers in terms.items()}
    control_total = {name: control[0][name] if name in ("L", "e^c") else
                     sum(row[name] for row in control.values()) for name in control[0]}
    assert control_total == {name: 3 for name in control[0]}
    assert any(row[name] != 3 for row in control.values() for name in row)
    test_ring = [acb(0, 2 * r * angles[0]).exp() for r in control]
    assert all(abs(left - right) > arb(7) / 10
               for left, right in combinations(test_ring, 2))
    emit(kind="power_control", color_lines=control, total=control_total,
         origin_12_eigenvalue_separation_lower="7/10")
    emit(kind="summary", address_characters=len(CHARACTERS),
         excluded=len(CHARACTERS) - len(passing), passing=passing,
         full_gap_ticks=min(all_gaps), gap_scale=SCALE, independent_line_certificates=len(jobs)+1)


if __name__ == "__main__":
    main()
