"""Replay the color-identity fifteen-weight test on the real-34 magnetic line."""

import argparse
from collections import Counter
from hashlib import sha256
from importlib import import_module
from itertools import product
import json
from pathlib import Path
import re


BOUND = 8
SINGLET_BOUND = 27
TARGET = 3
PHASE_RADIUS_DENOMINATOR = 10**5
HALF_DIMENSION = 2 * 13**4
ROOT = Path(__file__).resolve().parent
BASELINE = "9228ccda"
HEIGHT_FILE = "ch39-prime-two-zero-heights.u96be"
HASHES = {
    HEIGHT_FILE: "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef",
    "ch39-real34-curved-color-powers.md":
        "8fd83eb6cdb083a0736cf44a565e047497aa2c18404d944fe1fc5a15bfd987f6",
    "ch39-real34-color-singlet-witness.md":
        "8ec310fdb5a0386e0c13dc50f760901e6b87fb1f8ce9a9477e61aa58ef5004f6",
    "ch39-real34-equivariant-anomaly.py":
        "fb13df0c4d13f61a5f7266d06f428999d0edb337ce2d7f82e08a162d6abdd2b0",
    "ch39-real34-five-representation-indices.py":
        "06764ce5cdd8b191d1edc56ae4f3a085bebc881d61e44a2396ea82800edcf2f0",
}


def emit(**row):
    print(json.dumps(row, sort_keys=True), flush=True)


def checked_source(name):
    raw = (ROOT / name).read_bytes()
    if sha256(raw).hexdigest() != HASHES[name]:
        raise ValueError(f"SHA-256 mismatch for {name}")
    return raw


def frozen_indices(diagnostic):
    text = checked_source("ch39-real34-curved-color-powers.md").decode()
    pattern = r"^\| (\d+) \| \$\((\d+),(\d+),(\d+)\)\$ \| (\d+) \| (\d+) \|$"
    indices, gap_ticks = {}, {}
    for row in re.findall(pattern, text, re.MULTILINE):
        power, negative, positive, zero, index, ticks = map(int, row)
        assert power not in indices and zero == 0 and ticks > 0
        assert negative + positive == 2 * HALF_DIMENSION
        assert negative - HALF_DIMENSION == index
        indices[power] = index
        gap_ticks[power] = ticks
    assert set(indices) == set(range(19))
    extra = checked_source(diagnostic.INDEX_FILE).decode()
    for power, index in diagnostic.wilson_indices(extra).items():
        assert indices.get(power, index) == index
        indices[power] = index
    assert set(indices) == set(range(19)) | set(range(23, 28))
    # The published gap ticks are below the true Schur gap divided by 40000.
    # At radius 10^-5 the change of that Schur block is at most 30 |k| 10^-5.
    for power in range(1, BOUND + 1):
        assert 40000 * gap_ticks[power] * PHASE_RADIUS_DENOMINATOR > 30 * power * 10**12
    return indices


def powers_for(h, s, matter):
    numerators = [h * q + s * w for _, q, weights, _ in matter for w in weights]
    assert all(n % 2 == 0 for n in numerators)
    return [n // 2 for n in numerators]


def singlets(h, indices):
    return [indices[abs(h * factor)] for factor in (1, 2, 3)]


def certify_missing(frozen, box_powers):
    checked_source(HEIGHT_FILE)
    checked_source("ch39-real34-five-representation-indices.py")
    source = import_module("ch39-real34-five-representation-indices")
    from flint import ctx

    ctx.threads = 1
    ctx.prec = 160
    code, angles = source.clock()
    ctx.prec = 128
    kernel = source.free_kernel()
    indices = dict(frozen)
    fresh = []

    def certify(power):
        row = source.certificate(kernel, power, angles)
        negative, positive = row.pop("inertia")
        assert row["index"] == negative - 518
        assert negative + positive == 1036
        index = row["index"]
        row["schur_inertia"] = [negative, positive]
        row["wilson_inertia"] = [HALF_DIMENSION + index, HALF_DIMENSION - index, 0]
        if power in frozen:
            assert frozen[power] == index
        indices[power] = index
        fresh.append(power)
        emit(frozen_agreement=(power in frozen), **row)

    emit(zero=34, height_code=code, scale=source.SCALE, free_schur_inertia=[518, 518],
         free_wilson_inertia=[HALF_DIMENSION, HALF_DIMENSION, 0])
    missing = (set(range(SINGLET_BOUND + 1)) | box_powers) - indices.keys()
    for power in sorted(missing | {1, 2, 3, 6}):
        certify(power)
    candidates = [h for h in range(SINGLET_BOUND + 1) if indices[h] == TARGET]
    for power in sorted({factor * h for h in candidates for factor in (2, 3)}
                        - indices.keys()):
        certify(power)
    return indices, fresh, candidates


def classify(h, s, indices, matter):
    powers = powers_for(h, s, matter)
    line_indices = [indices[abs(power)] for power in powers]
    weights_at_target = 0
    totals = []
    start = 0
    for _, _, weights, color_sign in matter:
        width = len(weights)
        colors = 3 if color_sign else 1
        values = line_indices[start:start + width]
        weights_at_target += colors * values.count(TARGET)
        totals.append(colors * sum(values))
        start += width
    assert start == len(powers) == 7
    x, y = powers[:2]
    assert x + y == h
    progression = (x - 2 * h, x - h, x, x + h)
    via_progression = (all(value == TARGET for value in singlets(h, indices))
                       and all(indices[abs(power)] == TARGET for power in progression))
    assert via_progression == (weights_at_target == 15)
    return dict(h=h, s=s, powers=powers, indices=line_indices, totals=totals,
                weights_at_target=weights_at_target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", action="store_true", help="emit each of the 145 pair records")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Replay requires interval assertions")
    checked_source("ch39-real34-equivariant-anomaly.py")
    diagnostic = import_module("ch39-real34-equivariant-anomaly")
    matter = diagnostic.MATTER
    assert [name for name, *_ in matter] == ["Q", "L", "u^c", "d^c", "e^c"]
    assert [len(weights) * (3 if color else 1) for _, _, weights, color in matter] == [
        6, 2, 3, 3, 1
    ]
    frozen = frozen_indices(diagnostic)
    window = range(-BOUND, BOUND + 1)
    pairs = [(h, s) for h, s in product(window, repeat=2) if (h - s) % 2 == 0]
    assert len(pairs) == 145
    down_passes = [(h, s) for h, s in pairs if frozen[abs(h)] == TARGET]
    assert {h for h, _ in down_passes} == {-3, -1, 1, 3}
    assert all(frozen[abs(2 * h)] == 0 for h, _ in down_passes)
    box_powers = {abs(k) for h, s in pairs for k in powers_for(h, s, matter)}
    emit(baseline=BASELINE, test_pairs=len(pairs), frozen_down_fails=len(pairs) - len(down_passes),
         frozen_down_passes_but_up_fails=len(down_passes),
         missing_box_powers=sorted(box_powers - frozen.keys()))
    indices, fresh, candidates = certify_missing(frozen, box_powers)
    rows = [classify(h, s, indices, matter) for h, s in pairs]
    if args.grid:
        for row in rows:
            emit(**row)
    counts = Counter(row["weights_at_target"] for row in rows)
    passing = [[row["h"], row["s"]] for row in rows if row["weights_at_target"] == 15]
    assert not passing
    emit(representations=[name for name, *_ in matter], target_totals=[18, 6, 9, 9, 3],
         box_indices={k: indices[k] for k in sorted(box_powers)}, recomputed_powers=fresh,
         passing_pairs=passing, weights_at_target_histogram=dict(counts),
         best_pairs=[[row["h"], row["s"]] for row in rows
                     if row["weights_at_target"] == max(counts)],
         singlet_bound=SINGLET_BOUND,
         down_candidates={h: singlets(h, indices) for h in candidates},
         all_singlet_candidates=[h for h in candidates
                                 if singlets(h, indices) == [TARGET] * 3],
         any_s_box_radius_radians=f"1/{PHASE_RADIUS_DENOMINATOR}", any_s_box_bound=BOUND)


if __name__ == "__main__":
    main()
