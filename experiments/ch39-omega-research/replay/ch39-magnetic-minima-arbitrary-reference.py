"""Certify raw mirror gauge exclusion on two prescribed physical clock boxes."""

from functools import cache
from hashlib import sha256
import json
import os
from pathlib import Path
import runpy
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
BASE = "04e426558cb2dd6200d802023e858343a52c3359"
PINNED_SOURCES = {
    'ch39-actual-clock-square-roots.py': '239873e08878c5f59ed465c5d4f3480658d7258008c0005c00b281f57ccd5c80',
    'ch39-affine-scale-two-loop.py': 'b8c394e8108494c6b9ee24c2b3e562f42be27c3c1bb89f2d28f32370ce338995',
    'ch39-all-phase-light-tower-floor.py': '6c80927f55e44328aa5ebdf8b437c483c8ecb942f12211990bf8a24f34a3daee',
    'ch39-arc-relative-determinant.py': 'cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b',
    'ch39-charged-down-branches.py': '463938346680103e3efa7547696f9eb6ec2cc24e809a55827e9aec1be5e3c1c7',
    'ch39-charged-unification-decade.py': '6369858b23e856626b592c92e98d7ae019f978119477c1f35bd7a8cb186d50d5',
    'ch39-closed-down-transverse-roots.py': '03a77b41f7d4efb1d08d9a62db1b2ad02b66d34e9ebea94652623d2ea2a1cca2',
    'ch39-closed-down-two-loop-crossing.py': '26d05279b920932044cfc1cf36f9abef8d849fded737198d9428361b3291728d',
    'ch39-closed-five-link-three-clock38.py': 'a7696c4b71136c6e4a59c705806fadef42e7afe42780f6aa90033aab09605fb1',
    'ch39-closed-five-link-three-patches.py': 'f536462b52ae922d4081c44b227eade6eeeb2c360874742aac9b28bba686dc12',
    'ch39-continuum-arc-two-loop.py': '931d4a0879c53f5591f036128d8e381e5160edd90b23bb0a664d04ca3d49acb3',
    'ch39-continuum-charged-running.py': '889ac1104d17307c8a08b881c291c56a56e04de145b28da9e7d33b2c3f579640',
    'ch39-equal-determinant-two-loop.py': '0c01ea196b0b2849197f5c310172e1079d04d5900e5b1753a99afd151ff67d4b',
    'ch39-finite-phase-label-gauge.py': 'b19539e0544bca37d6b8d0c9ca2fe79066273187aca1a08ffef869a543d7b847',
    'ch39-flavour-symmetry-gap.py': 'bfc33ba61b9a55088cdb2018405986e2f63d34ba9969fd3f66289afdff4f6990',
    'ch39-free-reference-chiral-gauge.py': '8a28264ba1ac774c36c95e29b42bedf97e4ac44206c243600fefb1cd2c0b54c5',
    'ch39-full-index-three-local-patches.py': 'aade421b02533957a698a45f151e6cdd815b9cd246293e5040d53b088e84eedf',
    'ch39-gauge-density-projection-compensated.py': 'd623fbf42e76f5dd7f6e750702c30ae1a9c2edb7948bf1e20d6bc3e8fa3d0292',
    'ch39-global-density-gauge-exclusion-area.py': '5115bf6a99fb4cf120bf5a86582c63c41f6f05cdd27523a68c18e3369270a738',
    'ch39-joint-gauge-chiral-index-area.py': 'adc0a5af41837c3324734395e1f8616031bc50073bcdfc1cfa8a06bea339a237',
    'ch39-light-yukawa-full-magnetic-rectangles.py': 'bc4cf51fffac80a062daf363561473ba775498501b47d489771d5343cc81a250',
    'ch39-light-yukawa-magnetic-targets.py': 'eb962ae1bfddc446e89c88b872428d2b1bc3801f79dfd2e2baf3fcb92bc4bbfc',
    'ch39-local-weyl-coordination.py': '88f1e3c1c6cfd9902235b647cabc1d16401424908809f944bb452f2dd226fb5a',
    'ch39-native-color-masses.py': '56f4035c48dd1dd184537b5e54ab577c87505079b83e0683557ab2a7f4a25b39',
    'ch39-one-doubled-replica-full-feedback.py': '0689c10a31cc43f04d367dea58a6cb18b75d6de24db1701c300ca2a3260a937b',
    'ch39-prime-hardy-gram-gauge.py': 'a9b250a24ba140cce58d825666d2c570f6b0349571c05c125cda6b590fc08e28',
    'ch39-prime-only-thousand-gauge.py': 'a766dcff91eb55e773e7cfd21717fef97437b7c58ab68258c87b64353041b0ff',
    'ch39-raw-mirror-amplitude-gauge-meetings.py': 'eca61b7fc3a3ceb039d2fd76663dd72567e14bdb3d1ce7d4ebd852d2a9293db4',
    'ch39-refined-340-gauge.py': 'c9d4be61dd8cdafc764999419e6722ee4bfb495d0ebb6b7a8f2d196d33657acc',
    'ch39-refined-first-mass.py': '8abf7d04358b85755f93d2b44bc0f2b0ca97a0c23a2c596cb7802e0a15e81550',
    'ch39-refined-nine-thresholds.py': '01cf661ef8146dc4ebe0c09a40123972be6fa8168396e0d146199ccfd203857c',
    'ch39-rh-driven-local-index-certificate.py': '524caca70a954c863af95b3c0fe6ca70a48469f346463f933fa7df7b0442ea80',
    'ch39-rh-driven-local-index-search.py': 'd510f1a2fceb51e51ae926b448ef0a875a53ed4fae023e24e512c2ec60e71f02',
    'ch39-self-reference-global-joint.py': 'ff2376dcc87e1cd7c94ca852a287566953ee58a01b478a2cee17de5a1ebb73a0',
    'ch39-sharp-gauge-taylor.py': '106ae2da664de410cc5195f846986ac21bb07e1c569b5409416aa1c102733727',
    'ch39-six-moving-thresholds.py': '0e5a7683f69131c9d766018af07b9e3e0e610ae5238e35bc889b1c5f14efef89',
    'ch39-two-arc-dilation-cutoffs.py': '1e19e691964f5e6c46946ed366a929a565936a7612f6783060bdeadd5ad8a2fc',
    'ch39-two-loop-shell-separation.py': '11d59d36cd49f5a7991021546c3b760fe2bb806dbb199f9560c7bb8540160983',
    'ch39-unit-gauge-root-index-range-zero.py': '2cb9c0ec272e47ebe0fee5b7b099b0596892a38285f35aa919eb34130035edbd',
    'ch39-unit-joint-residual-exclusion.py': 'f6eee91d16784fb8ca78b4eb762eb48137c7ab06033d1f52bad743e129a97475',
    'ch39-weyl-full-clock-endpoint.py': '81a691e593868ed9251c323fc79de37e2719a0102360a81c602867feb2c46956',
    'ch39-weyl-two-zero-clocks.py': 'e345fb12f6341f689c4abe94277c760fefb3d2d1e855aaf1d1f4359524b52aaa',
}
CENTER = (3326776276600, 6823183639882)
DENOMINATOR = 10**13
RADIUS_DENOMINATOR = 2**21
CHARGES = (1, -4, 6, 2, -3)
GRID = 16
GUARD = 20000
TICKS = 10**12


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def floor_ticks(value):
    return int((value*TICKS).lower().floor().unique_fmpz())


def ticks(value):
    return [floor_ticks(value), -floor_ticks(-value)]


@cache
def public_source(name):
    data = (ROOT / name).read_bytes()
    assert sha256(data).hexdigest() == PINNED_SOURCES[name], name
    return data


def pinned_run(path):
    path = Path(path)
    assert path.parent == ROOT and path.suffix == ".py"
    namespace = {"__file__": str(path), "__name__": "<run_path>",
                 "__package__": "", "__spec__": None}
    exec(compile(public_source(path.name), str(path), "exec"), namespace)
    return namespace


def check_comparisons(model, square, coefficients):
    """Check graph and scalar hypotheses of the PSD, slope and guard estimates."""
    edges = model["edges"]
    potential = model["V"]
    assert len(model["sites"]) == len(potential) == 19 and len(edges) == 135
    assert all(0 <= i < j < 19 for i, j, _, _ in edges)
    assert len({(i, j) for i, j, _, _ in edges}) == 135
    assert sum(i < 9 <= j for i, j, _, _ in edges) == 66
    assert set(square["keys"]) == set(coefficients) == {724, 804}
    assert all(0 < c < 1 for row in coefficients.values() for c in row.values())
    assert all(abs(u).contains(1) for _, _, _, u in edges)
    assert min(potential[9:]) > 959990
    assert arb(66)/(959990-16) < arb(".00007")
    shape = [1]*6+[2]*3
    degrees = []
    for k in range(19):
        neighbors = [j if k == i else i for i, j, _, _ in edges if k in (i, j)]
        degrees.append(len(neighbors))
        if k < 9:
            light = [j for j in neighbors if j < 9]
            assert potential[k]+degrees[k] == len(light)
            assert len(light)*shape[k]+sum(shape[j] for j in light) <= 13*shape[k]

    weights = {d: model["rho"]*model["theta"](d) for _, _, d, _ in edges}
    assert all(w > 0 for w in weights.values())
    maximum = max(w.upper() for w in weights.values())
    assert max(degrees)*maximum < arb(".001") and 16*maximum < 1
    assert GUARD*maximum < arb.pi()**2

    # The normalized pencil gives the largest allowed modulus on each edge.
    matrix, _ = square["pencil"](model, dict.fromkeys(square["keys"], acb(1)), 1, arb(GUARD))
    gaps = []
    for i in range(19):
        center = matrix[i, i].real
        radius = sum(abs(matrix[i, j]) for j in range(19) if j != i)
        assert (center < 0 if i < 9 else center > 0) and abs(center) > radius
        gaps.append((abs(center)-radius).lower())
    return {"mixed_edges": 66, "degree_times_max_arc_weight_e12": ticks(max(degrees)*maximum),
            "first_pole_lower_e12": floor_ticks(arb.pi()**2/maximum),
            "guard_energy": GUARD, "guard_negative_count": 9,
            "guard_disk_margin_lower_e12": floor_ticks(min(gaps))}


def raw_spectra(tower, model, coefficients):
    original = tower["fixed_and_moving"]
    charge_bounds = tower["charge_bounds"]

    def fixed_and_moving(model, charge):
        fixed, moving = original(model, charge)
        # charge_bounds restores both unit diagonal entries for every moving edge.
        return fixed, [(i, j, axis, z*coefficients[(724, 804)[axis]][charge])
                       for i, j, axis, z in moving]

    reference, deleted = {}, {}
    for q in CHARGES:
        # x and y already represent the q-th powers, each ranging over S^1.
        roots = [acb(0, 2*arb.pi()*j/GRID).exp() for j in range(GRID)]
        with patch.dict(charge_bounds.__globals__, {"fixed_and_moving": fixed_and_moving}):
            deleted[q], reference[q] = charge_bounds(model, q, roots)

    targets = {}
    for sign in (1, -1):
        target = {}
        for q in CHARGES:
            # Physical turns feed the squared clocks in the gauge model.
            phases = [acb(0, 4*arb.pi()*q*sign*k/DENOMINATOR).exp() for k in CENTER]
            matrix, moving = fixed_and_moving(model, q)
            for i, j, axis, value in moving:
                matrix[i, i] += 1
                matrix[j, j] += 1
                matrix[i, j] = value*phases[axis]
                matrix[j, i] = matrix[i, j].conjugate()

            half = 4*arb.pi()*abs(q)/RADIUS_DENOMINATOR
            motion = (arb(8).sqrt()*2*(half/2).sin()).upper()
            levels = tower["ordered_eigenvalues"](matrix)
            target[q] = [
                (max(lo, ((level-motion-arb(".00007"))/arb("1.001")).lower()),
                 min(hi, (level+motion).upper()))
                for level, (lo, hi) in zip(levels, reference[q], strict=True)
            ]
            assert len(target[q]) == 9 and all(0 < lo < hi for lo, hi in target[q])
        targets[sign] = target
    return reference, deleted, targets


def replay():
    free = pinned_run(ROOT/"ch39-free-reference-chiral-gauge.py")
    raw = pinned_run(ROOT/"ch39-raw-mirror-amplitude-gauge-meetings.py")
    refined = pinned_run(ROOT/"ch39-refined-340-gauge.py")
    feedback = pinned_run(ROOT/"ch39-light-yukawa-full-magnetic-rectangles.py")
    point = pinned_run(ROOT/"ch39-light-yukawa-magnetic-targets.py")
    ckm = pinned_run(ROOT/"ch39-flavour-symmetry-gap.py")["ckm"]
    replica = pinned_run(ROOT/"ch39-one-doubled-replica-full-feedback.py")

    model = free["same"]["load_model"]()
    assert ctx.prec == 160
    assert free["CHARGES"] == raw["CHARGES"] == CHARGES
    coefficients = raw["mirror_coefficients"]()
    audit = check_comparisons(model, free["square"], coefficients)
    reference, deleted, targets = raw_spectra(free["tower"], model, coefficients)

    gauge = replica["fixed_table_flow"](refined, free)
    feedback["check_inputs"](gauge, point, ckm)
    high = arb(GUARD).log()/2-arb(32).log()
    assert gauge.charged["high"].overlaps(high)
    shifts = gauge.flow["mass_shifts"](gauge.window[0])
    strength = arb(0).union(1)
    boxes = {}
    for sign, target in targets.items():
        tables = free["make_tables"](reference, target)
        events = [entry+shift for row, shift in zip(tables, shifts, strict=True) for entry in row]
        gap = min((high+s).lower() for s in shifts)
        assert len(events) == 585 and all(-8 < e < 0 for e in events) and gap > 0
        proof = replica["certify_window"](gauge, refined, feedback, point, tables, strength)
        boxes[str(sign)] = {"target_energy_bands_e12": energy_record(target),
                            "light_threshold_offsets_e12": [
                                min(floor_ticks(e) for e in events),
                                max(-floor_ticks(-e) for e in events)],
                            "heavy_threshold_offset_lower_e12": floor_ticks(gap),
                            **proof}

    return {
        "public_commit": BASE, "charge_order": CHARGES, "grid_per_clock_per_charge": GRID,
        "towers": {"reference": 1, "target": 12}, "strength": [0, 1],
        "physical_center_turns_numerator": CENTER, "center_denominator": DENOMINATOR,
        "half_width_turns_denominator": RADIUS_DENOMINATOR,
        "window": [["-9/20", "-2/5"], ["12*log(10)", "13*log(10)"]],
        "residual_coordinates": ["A1-A2", "A3-A2"],
        "audit": audit, "boxes": boxes,
        "mirror_coefficients_e12": {str(d): [ticks(row[q]) for q in CHARGES]
                                    for d, row in coefficients.items()},
        "reference_energy_bands_e12": energy_record(reference),
        "deleted_edge_floor_lower_e12": {str(q): [floor_ticks(v) for v in deleted[q]]
                                        for q in CHARGES},
    }


def energy_record(bands):
    return {str(q): [[floor_ticks(lo), -floor_ticks(-hi)] for lo, hi in bands[q]]
            for q in CHARGES}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec, ctx.threads = 160, 1
    with patch.object(runpy, "run_path", pinned_run):
        print(canonical(replay()))
