"""Replay the two actual-zero witnesses and compose the pinned five-return census."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from urllib.request import urlopen
import json

from flint import __FLINT_VERSION__, __version__, acb, acb_mat, arb, ctx, fmpz_mat

RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
REPLAY = "experiments/ch39-omega-research/replay"
SHELL = "ch39-arc-relative-determinant.py"
GROUND = "ch39-grounded-shell-prime-transitions.json"
OUTER = "ch39-outer-actual-zero-exact-gauge.json"
LOW = "ch39-raw-moment-zero-id.json"
CENSUS = "ch39-shell-zero-alias-height-300b.json"
PINS = {
    SHELL: ("b0ad5e756167bdccf9670916d32b80f50c5a932c",
            "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b"),
    GROUND: ("0f66ffb57accee8b1a209ce261d3259de86f0de1",
             "0792cff1ab0e43f7cadf20401b8e14059aea1e715f9b72ce667ccb4885c3d126"),
    OUTER: ("688242e13c1839bb6661f45864855ebe06b970bf",
            "d50f9b739ce9639d077b33c7df8a29b3417e14b66af232e894e89e9dbe940616"),
    LOW: ("7c3fa614bab5b3b8a351c55cc3b3a1bc02b5052c",
          "eccc659b233277047e0b0f2dc09338b0de87f0160615094dc6a7149ed3ed6254"),
    CENSUS: ("ff96ff0f69548b4e759fb0ce6e395c471e931b14",
             "84b1ac1e71c9ef23f7c9660b78392ae3acd81a6136af8c2de6929a02e2b20ee3"),
}
REFERENCE, ALIAS = 2_852_211_511, 766_838_725_799
SITES = [0, 6, 9, 11, 14]
PART = 825
PART_FILE = "part-0825.json"
METHOD = "ch39-closed-polygon-rh-full-count-strip/v1"
HEIGHT_GRID = -52
OUTPUT_GRID = -44


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def digest(data):
    return sha256(data).hexdigest()


def canonical(value):
    return (json.dumps(value, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")


def read_pin(folder, name):
    data = (folder / name).read_bytes()
    require(digest(data) == PINS[name][1], f"SHA-256 mismatch for {name}")
    return data


def exact_integer(ball):
    candidate = ball.unique_fmpz()
    require(candidate is not None, f"could not certify an integer in {ball}")
    return int(candidate)


def interval_ticks(ball):
    return [exact_integer((ball.lower() * 2**-OUTPUT_GRID).floor()),
            exact_integer((ball.upper() * 2**-OUTPUT_GRID).ceil())]


def hardy_sign(height):
    theta = acb(arb(1)/4, height/2).lgamma().imag - height/2 * arb.pi().log()
    value = (acb(0, theta).exp() * acb(arb(1)/2, height).zeta())
    require(value.imag.contains(0), "Hardy Z enclosure misses the real line")
    require(value.real < 0 or value.real > 0, "Hardy Z sign is unresolved")
    return 1 if value.real > 0 else -1


def zero_witness(record):
    n = record["ordinal"]
    lo, hi, exponent = record["dyadic_height"]
    require(exponent == HEIGHT_GRID and hi == lo + 1, f"wrong grid cell for {n}")
    endpoints = (arb((lo, exponent)), arb((hi, exponent)))
    counts = [exact_integer(x.zeta_nzeros()) for x in endpoints]
    require(counts == [n-1, n] == record["height_endpoint_counts"], f"wrong counts for {n}")
    signs = [hardy_sign(endpoint) for endpoint in endpoints]
    require(signs[0] == -signs[1], f"no Hardy sign change for {n}")
    witness = {"ordinal": n, "height_ticks": [lo, hi], "counts": counts, "hardy_signs": signs}
    return witness, arb((lo+hi, exponent-1), (1, exponent-1))


def grounded_spectrum(shell, prior):
    pole = shell["sites"].index((17, 17, 17))
    lap = fmpz_mat(19, 19)
    for i, j, *_ in shell["edges"]:
        lap[i, i] += 1
        lap[j, j] += 1
        lap[i, j] = lap[j, i] = -1
    outer = [i for i in range(19) if i != pole]
    require(len(shell["sites"]) == 19 and len(shell["edges"]) == 135
            and lap[pole, pole] == 18, "unexpected shell geometry")
    b = fmpz_mat([[lap[i, j] for j in outer] for i in outer])
    coeffs = [int(c) for c in b.charpoly().coeffs()]
    require(coeffs == prior["graph"]["characteristic_polynomial_ascending"],
            "grounded characteristic polynomial differs")
    identity = fmpz_mat([[int(i == j) for j in outer] for i in outer])
    multiplicities = {p: 18 - (b - p*identity).rank() for p in (1, 2, 11, 17, 19)}
    require(multiplicities == {1: 1, 2: 0, 11: 3, 17: 3, 19: 3},
            "grounded multiplicities differ")
    return {"vertices": 19, "edges": 135, "grounded_pole": [17, 17, 17],
            "charpoly_ascending": coeffs, "spectral_multiplicities": multiplicities}


def raw_returns(shell, height):
    matrix = acb_mat(19, 19)
    phases = shell["phases"](height)
    for i, j, chord, berry in shell["edges"]:
        matrix[i, j] = berry * phases.get(chord, 1)
        matrix[j, i] = matrix[i, j].conjugate()
    cube = matrix*matrix*matrix
    require(all(cube[i, i].imag.contains(0) for i in SITES), "cubic diagonal must be real")
    return [cube[i, i].real for i in SITES]


def geometry(values):
    first, second = values
    eps = arb(1)/100_000
    witness = []
    changes = []
    for x, y in zip(first, second, strict=True):
        tick = exact_integer(((x+y).mid() * 2**(-OUTPUT_GRID-1) + arb(1)/2).floor())
        point = arb((tick, OUTPUT_GRID))
        require(abs(point-x) < eps and abs(point-y) < eps, "five-return boxes failed to overlap")
        witness.append(tick)
        changes.append(y-x)
    bound = max(abs(x).upper() for x in changes)
    require(bound < 2*eps, "raw distance is above the overlap threshold")
    return {"sites": SITES, "absolute_error_each": "1/100000",
            "readings": [[interval_ticks(x) for x in row] for row in values],
            "common_reading": witness, "alias_minus_reference": list(map(interval_ticks, changes)),
            "sup_distance": interval_ticks(max(abs(x).lower() for x in changes).union(bound))}


def prime_transport(heights):
    controls = {}
    radius, threshold = arb(109)/128, -arb(7)/256
    sign_radii = (arb(225)/256, arb(105)/128)
    for p in (2, 11, 17, 19):
        log_p = arb(p).log()
        x, y = [acb(0, -height*log_p).exp() for height in heights]
        gap = abs(y.real-x.real)
        distance = abs(y-x)
        scale = arb(p).sqrt()
        controls[p] = {
            "unit_transport_real_imag": [[interval_ticks(z.real), interval_ticks(z.imag)] for z in (x, y)],
            "cosine_gap": interval_ticks(gap),
            "complex_chord": interval_ticks(distance),
            "weighted_mellin_real_imag": [
                [interval_ticks(z.real/scale), interval_ticks(z.imag/scale)] for z in (x, y)
            ],
            "weighted_complex_chord": interval_ticks(distance/scale),
        }
        if p == 19:
            require(x.real < 0 < y.real and gap > arb(17)/10, "prime 19 sign or gap failed")
            require(x.real + radius < threshold < y.real - radius, "dyadic decision margin failed")
            require(x.real + sign_radii[0] < 0 < y.real - sign_radii[1], "sign margins failed")
            cosine_half_gap, complex_half_chord = interval_ticks(gap/2), interval_ticks(distance/2)
    return controls, {
        "prime": 19, "cosine_half_gap": cosine_half_gap,
        "complex_half_chord": complex_half_chord,
        "fixed_cosine_radius_each": "109/128", "fixed_cosine_decision_threshold": "-7/256",
        "certified_sign_radii_reference_then_alias": ["225/256", "105/128"],
    }


def census_witness(census, early, seal_path):
    lower, upper = 1_100_000_000, 300_000_000_000
    assembly = census["assembly"]
    parts = assembly["parts"]
    require(census["schema"] == "ch39-five-return-census-300b/v1"
            and assembly["verified"] == "receipt-structure-and-commitments"
            and assembly["height"] == [lower, upper]
            and len(parts) == assembly["strip_count"] == 1196
            and digest(canonical(parts)) == assembly["parts_sha256"], "census assembly differs")
    hits = []
    for index, part in enumerate(parts):
        start = lower + index*250_000_000
        require(part["part"] == index and part["height"] == [start, min(start+250_000_000, upper)]
                and part["receipts"], "gap or missing receipt in census")
        hits.extend(part["hits"])
    require(hits == parts[PART]["hits"] == assembly["hits"]
            and len(hits) == 1 and hits[0]["ordinal"] == ALIAS, "census alias list differs")
    require(early["ordinal"] == REFERENCE and early["height_upper"] == lower
            and early["native_five_sites"] == SITES
            and arb(early["critical_error_lower"]) > arb(1)/100_000, "early census is insufficient")
    seal = parts[PART]["receipts"][METHOD]
    require(seal["record_sha256"] == census["new_receipts_sha256"][PART_FILE], "part 825 seal differs")
    if seal_path is not None:
        data = seal_path.read_bytes()
        require(digest(data) == seal["record_sha256"], "local part 825 differs from its public seal")
        local = json.loads(data)
        commitment = local.pop("certificate_sha256")
        require(commitment == seal["method_digest"] == digest(canonical(local))
                and local["hits"] == hits and local["part"] == PART, "bad part 825 commitment")
    return hits[0], {
        "height": [0, upper], "reference": REFERENCE, "five_return_candidates": [REFERENCE, ALIAS],
        "six_readout_candidates_at_fixed_radius": [REFERENCE],
        "scope": "the reference error box among positive zeros counted with multiplicity",
        "evidence": "composition with pinned finite census and early nearest-neighbor certificate",
        "continuation_strips": len(parts), "continuation_parts_sha256": assembly["parts_sha256"],
        "part_825_sha256": seal["record_sha256"], "part_825_method_digest": seal["method_digest"],
    }


def replay(folder, seal_path):
    ctx.prec, ctx.threads = 192, 1
    read_pin(folder, SHELL)
    shell = run_path(str(folder / SHELL))
    ground, outer, early, census = (json.loads(read_pin(folder, name))
                                    for name in (GROUND, OUTER, LOW, CENSUS))
    alias, identification = census_witness(census, early, seal_path)
    reference = census["reference_self_match"]
    require(reference["ordinal"] == REFERENCE, "wrong census reference")
    witnesses, heights = zip(*(zero_witness(row) for row in (reference, alias)), strict=True)
    arithmetic = outer["actual_zeros"][str(REFERENCE)]["arithmetic"]
    lo, hi = (arb(tuple(pair)) for pair in arithmetic["height_dyadics"])
    ticks = [arb((tick, HEIGHT_GRID)) for tick in witnesses[0]["height_ticks"]]
    require(ticks[0] < lo < hi < ticks[1] and arithmetic["strip_counts"] == witnesses[0]["counts"]
            and [hardy_sign(lo), hardy_sign(hi)] == arithmetic["inner_hardy_signs"]
            == witnesses[0]["hardy_signs"], "pinned outer reference differs")
    prime, margins = prime_transport(heights)
    return {
        "schema": "ch39-prime19-zero-alias/v1", "precision_bits": ctx.prec,
        "python_flint": __version__, "flint": __FLINT_VERSION__,
        "pins": {name: {"commit": commit, "sha256": checksum}
                 for name, (commit, checksum) in PINS.items()},
        "height_tick_exponent": HEIGHT_GRID, "readout_tick_exponent": OUTPUT_GRID,
        "zeros_reference_then_alias": witnesses,
        "grounded_shell": grounded_spectrum(shell, ground),
        "five_cubic_returns": geometry([raw_returns(shell, height) for height in heights]),
        "prime_controls": prime, "separation": margins, "finite_identification": identification,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--inputs", type=Path, help="directory of the five pinned input files")
    mode.add_argument("--fetch", action="store_true", help="download only the five pinned files")
    parser.add_argument("--part-825", type=Path, help="also check the original part 825 receipt")
    args = parser.parse_args()
    if args.fetch:
        with TemporaryDirectory() as temp:
            folder = Path(temp)
            for name, (commit, _) in PINS.items():
                with urlopen(f"{RAW}/{commit}/{REPLAY}/{name}", timeout=30) as response:
                    (folder / name).write_bytes(response.read())
            result = replay(folder, args.part_825)
    else:
        result = replay(args.inputs, args.part_825)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
