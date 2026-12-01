"""用完整 Wilson 核的 Schur 惯性筛查按原编号排序的实际零点候选。"""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from importlib import import_module
from itertools import product
import json
from pathlib import Path

mag = import_module("ch39-fifth-root-index-torus")
zeros = import_module("ch39-free-reference-real-zero-candidates")
from flint import acb, arb, ctx

MANIFEST_SHA = "bb37365629841148e8c177eace2554afc9d66b776734ae388a9e819d4d9151aa"
SCALE = 10**12


def emit(entry):
    print(json.dumps(entry, separators=(",", ":"), sort_keys=True), flush=True)


def read_candidates(path):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == MANIFEST_SHA
    data = json.loads(raw)
    indices = data["frozen"]["candidate_indices"] + data["extension"]["candidate_indices"]
    assert len(indices) == 3625 and indices == sorted(set(indices))
    return indices


def prepare():
    edges, sites = mag.closed["paths"]()
    assert len(sites) == 259 and len(edges) == 425
    roots = mag.powers(mag.primitive13(), 13)
    for k in product(range(13), repeat=4):
        phases = [roots[j % 13] for j in (*k, -sum(k))]
        scalar = arb(61)/40 - sum(z.real for z in phases)
        sines = [z.imag for z in phases]
        square = scalar**2 + sum(s**2 for s in sines) - sum(sines)**2/5
        assert square > arb(1)/100

    g5, coeff = mag.spin_coefficients()
    green = mag.green_compression(sites, roots, g5, coeff)
    base, error = mag.inverse_certificate(green)
    del green
    assert error < arb(1)/10**9
    counts, gap = mag.prior["inertia_gap"](base)
    assert counts == [518, 518] and gap > error
    offset = {site: 4*i for i, site in enumerate(sites)}
    links = [(offset[x], offset[mag.shift(x, mag.STEPS[j])], j, p, q)
             for (x, j), (p, q) in edges.items()]
    return base, error, coeff, links


def certify(data, angles):
    base, error, coeff, links = data
    matrix = base*1
    hops = {}
    for i, j, k, p, q in links:
        key = (k, p, q)
        if key not in hops:
            phase = acb(0, p*angles[0]+q*angles[1]).exp()
            hops[key] = coeff[k]*(phase-1)
        hop = hops[key]
        for a, b in product(range(4), repeat=2):
            matrix[i+a, j+b] += hop[a, b]
            matrix[j+b, i+a] += hop[a, b].conjugate()

    try:
        inertia, shift = mag.prior["inertia_gap"](matrix)
    except (AssertionError, StopIteration, mag.np.linalg.LinAlgError):
        return {"status": "uncertified"}
    # 稳定的十进制有理下界，先预留共同逆误差的余量。
    schur = shift*9/10
    if not shift-error > schur:
        return {"status": "uncertified"}
    # Woodbury 公式，完整自由谱隙 > 1/10，五向厄米改边 ||K|| <= 20。
    full = 1/(10+100*(20+400/schur))
    schur_ticks = int((schur*SCALE).unique_fmpz())
    full_ticks = int((full*SCALE).lower().floor().unique_fmpz())
    assert schur_ticks > 0 and shift-error > arb(schur_ticks)/SCALE
    assert full_ticks > 0 and full > arb(full_ticks)/SCALE
    return {"status": "invertible", "negative": inertia[0], "positive": inertia[1],
            "I": inertia[0]-518, "schur_ticks": schur_ticks, "wilson_ticks": full_ticks}


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="候选筛查 --extend --indices 的 JSON")
    parser.add_argument("--first", type=int, default=1, help="候选序号（从 1 起，含）")
    parser.add_argument("--last", type=int, default=64, help="末候选序号（含）")
    args = parser.parse_args()
    indices = read_candidates(args.manifest)
    if not 1 <= args.first <= args.last <= len(indices):
        parser.error("候选序号须满足 1 <= first <= last <= 3625")
    selection = indices[args.first-1:args.last]
    ctx.prec = 160
    ctx.threads = 1
    codes = zeros.frozen_codes()
    if selection[-1] > len(codes):
        extra, _ = zeros.extension_codes()
        assert sha256(b"".join(c.to_bytes(12, "big") for c in extra)).hexdigest() == (
            "845ab8056696d8f11d5fdd8d7128e34f872135925b8698263e564eb612ccf15b")
        codes.extend(extra)
    base, a, b = [(1-arb(c)/1734).acos() for c in zeros.CHORDS]
    frequencies = a-base, b-base
    ctx.prec = 128
    data = prepare()
    emit({"first": args.first, "last": args.last, "free_inertia": [518,518],
          "free_wilson_gap_lower": "1/10", "inverse_error_upper": "1e-9", "gap_scale": SCALE})
    statuses, histogram = Counter(), Counter()
    for rank, index in enumerate(selection, args.first):
        height = zeros.height_ball(codes[index-1])
        result = certify(data, tuple(f*height for f in frequencies))
        statuses[result["status"]] += 1
        if result["status"] == "invertible":
            histogram[result["I"]] += 1
        emit({"rank": rank, "zero": index, **result})
    emit({"statuses": dict(statuses), "indices": dict(histogram),
          "new_exclusions": sum(n for i,n in histogram.items() if i != 3)})


if __name__ == "__main__":
    main()
