"""Replay the charged-spoke deformation on the grounded prime family."""

from argparse import ArgumentParser
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from urllib.request import urlopen
import json

from flint import __FLINT_VERSION__, __version__, acb_mat, arb, ctx, fmpz_mat
from sympy import __version__ as sympy_version, fraction


RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
ROOT = "experiments/ch39-omega-research"
CHARGED = "a96ad9f9abc5ed2239fe8ef0ec86e855974a0b1e"
FAMILY = "c2391d0190a1906d4eb4cbf1a5e62872e6cff580"
LOCK = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
PINS = {
    "charged-replay.py": (CHARGED, "standalone/ch39-charged-origin-of-prime-readout/replay.py",
                          "db76d8481e9e177145ef2debd9877935f96d5f9a063f35158dc336f0c62001c8"),
    "charged-certificate.json": (CHARGED, "standalone/ch39-charged-origin-of-prime-readout/certificate.json",
                                  "c0a512586a0d7883ada28ae034aecae64be1f1708cab2bfde26e68cec7542405"),
    "ch39-grounded-free-overlap.json": (FAMILY, "replay/ch39-grounded-free-overlap.json",
                                       "b703a7107dad9febf9e18024ee08ff63307c3d46a13b9642f54a40e73cb9c024"),
    "ch39-first-clock-power.py": ("ab1b74d61c9b273ca38d062d3972a1902b4694a5",
                                  "standalone/ch39-first-clock-power/replay.py",
                                  "035e3628ca58af63bb8839d21a50c365c4ce56514bf5db54761d27a26bca8403"),
    "ch39-arc-relative-determinant.py": ("ff96ff0f69548b4e759fb0ce6e395c471e931b14",
                                         "replay/ch39-arc-relative-determinant.py",
                                         "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b"),
    "ch39-weighted-arc-zero-phase.py": (LOCK, "replay/ch39-weighted-arc-zero-phase.py",
                                       "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b"),
    "ch39-shell-zero-mass-hierarchy.py": (LOCK, "replay/ch39-shell-zero-mass-hierarchy.py",
                                         "cadfaa0a49e8d6004e059c90a49295494532941b0f7a2d39847783ecda1c2ed4"),
    "ch39-locking-coupling-match.py": (LOCK, "replay/ch39-locking-coupling-match.py",
                                      "3c8f7b5cc639dff7b014e71538ff011d0fe38dcd3a398b6d6797941adb53bee1"),
    "ch39-locking-scalar-spectrum.py": (LOCK, "replay/ch39-locking-scalar-spectrum.py",
                                        "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1"),
}
LEVELS = (11, 17, 19)


def check_pins(directory, download):
    for name, (commit, path, digest) in PINS.items():
        target = directory / name
        if download:
            with urlopen(f"{RAW}/{commit}/{ROOT}/{path}", timeout=15) as response:
                data = response.read()
        else:
            data = target.read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"source digest mismatch for {name}")
        if download:
            target.write_bytes(data)


def directed_interval(value, places=None):
    if places is None:
        order = Decimal(value.mid().str(16, radius=False)).adjusted()
        places = 12 - order
    scaled = value * (arb(10)**places)
    ends = (scaled.lower().floor(), scaled.upper().ceil())
    return [str(Decimal(int(endpoint.unique_fmpz())).scaleb(-places)) for endpoint in ends]


def check_family(grounded, sites, orbit, recorded):
    assert [list(site) for site in sites] == recorded["shell"]["grounded_site_order"]
    indices = [sites.index(point) for point in orbit]
    rotation = [sites.index((y, z, x)) for x, y, z in sites]
    assert {rotation[i] for i in indices} == set(indices)
    n = len(sites)
    assert all(grounded[i, j] == grounded[rotation[i], rotation[j]]
               for i in range(n) for j in range(n))
    rows = recorded["shell"]["retained_ground_to_target_windows"]
    vectors = [rows[str(level)]["fixed_line_vector"] for level in LEVELS]
    norms = [rows[str(level)]["fixed_line_vector_norm_squared"] for level in LEVELS]
    frame = fmpz_mat(vectors).transpose()
    for j, level in enumerate(LEVELS):
        assert all(sum(grounded[i, k]*frame[k, j] for k in range(n)) == level*frame[i, j]
                   and frame[i, j] == frame[rotation[i], j] for i in range(n))
    gram = frame.transpose()*frame
    assert norms == [6, 6, 90]
    assert gram == fmpz_mat([[norms[i]*int(i == j) for j in range(3)] for i in range(3)])
    restricted = fmpz_mat([[frame[i, j] for j in range(3)] for i in indices])
    assert restricted == fmpz_mat([[1, 0, 1]]*3)
    orbit_gram = restricted.transpose()*restricted
    diagonal = [Fraction(int(orbit_gram[j, j]), norms[j]) for j in range(3)]
    trace = sum(diagonal)
    square_minor_factor = -(LEVELS[2]-LEVELS[0])**2*diagonal[0]*diagonal[2]
    assert trace == Fraction(8, 15) and square_minor_factor == Fraction(-16, 15)
    return {
        "levels": LEVELS,
        "integer_frame_squared_norms": norms,
        "integer_frame_on_each_spoke": [1, 0, 1],
        "compression_diagonal": list(map(str, diagonal)),
        "nonzero_eigenvalue_of_compressed_orbit_projector": str(trace),
        "normalized_trace": str(trace/3),
        "square_function_active_minor_divided_by_epsilon_squared": str(square_minor_factor),
        "invariant_level": LEVELS[1],
    }, trace


def vector_threshold(g5, g10, ball):
    # Fixed Landau-gauge MS-bar spin-one determinant at mu=v_lock (6fcfbb4c).
    source, target = 3*g5**2, g10**2
    total = source + target
    gap = ((source-target)**2 + 4*g5**2*g10**2).sqrt()
    upper, lower = (total+gap)/2, (total-gap)/2
    p_upper = (1 + (source-target)/gap)/2
    def loop(value):
        return value.log() - ball("1/3")
    return 3*g5**2/(32*arb.pi()**2) * (
        ball("9/5")*source*loop(total)
        + 3*(p_upper*upper*loop(upper) + (1-p_upper)*lower*loop(lower))
    )


def replay(directory, download):
    if (__version__, __FLINT_VERSION__, sympy_version) != ("0.9.0", "3.6.0", "1.14.0") or not __debug__:
        raise ValueError("use the pinned library versions and leave assertions enabled")
    check_pins(directory, download)
    charged = run_path(str(directory / "charged-replay.py"))
    native = run_path(str(directory / "ch39-arc-relative-determinant.py"))
    soft = run_path(str(directory / "ch39-first-clock-power.py"))
    cubic = run_path(str(directory / "ch39-weighted-arc-zero-phase.py"))
    matching = run_path(str(directory / "ch39-shell-zero-mass-hierarchy.py"))
    prior = json.loads((directory / "charged-certificate.json").read_bytes())
    recorded = json.loads((directory / "ch39-grounded-free-overlap.json").read_bytes())
    ctx.threads, ctx.prec = 1, 256
    ball = charged["ball"]
    sites, edges = soft["shell_edges"]()
    pole = sites.index((17, 17, 17))
    assert sites == native["sites"] and len(sites) == 19
    assert pole == soft["POLE"] == prior["native_pole"] == 14
    interior = [i for i in range(len(sites)) if i != pole]
    active = [i for i in interior if soft["softened"](i, pole)]
    assert active == prior["softened_pole_neighbors"] == [0, 3, 4]
    orbit = [sites[i] for i in active]
    assert all(edges[i, pole] == (0, 0, (1, 0)) for i in active)
    rotate = [sites.index((y, z, x)) for x, y, z in sites]
    assert all(edges[rotate[i], rotate[j]] == data and
               soft["softened"](rotate[i], rotate[j]) == soft["softened"](i, j)
               for (i, j), data in edges.items())
    charges = soft["CHARGES"]
    assert list(charges) == prior["softened_charges"] == [-4, 2]
    terms = {q: soft["laplacian"](edges, q) for q in charges}
    orbit_projector = fmpz_mat([[int(i == j and i in active) for j in interior] for i in interior])
    assert len(edges) == 270 and orbit_projector.rank() == 3
    a, b = (soft[key] for key in ("DEFICIT_NUMERATOR", "DEFICIT_OFFSET"))
    assert a == Fraction(23, 25*2**20) and b == Fraction(1823, 60)
    cubic["graph_blocks"]()
    num, den = fraction(cubic["response"](3))
    _, _, locking_parameters = matching["parameters"]()
    result = {
        "schema": "ch39-grounded-soft-spoke-family/v1",
        "inputs_sha256": {name: pin[2] for name, pin in PINS.items()},
        "native_pole": pole,
        "native_spoke_neighbors": active,
        "native_spoke_coordinates": orbit,
        "charged_magnetic_laplacian_sectors": charges,
        "zero_rows": [],
    }
    assert [row["ordinal"] for row in prior["witnesses"]] == [2_852_211_511, 766_838_725_799]
    for witness in prior["witnesses"]:
        ordinal = witness["ordinal"]
        height, counts = charged["zero_height"]({
            "ordinal": ordinal,
            "dyadic_height": witness["height_dyadic"],
            "height_endpoint_counts": witness["zero_counts"],
        })
        charged_raw = charged["raw_hopping"](native, height)
        raw = charged["raw_laplacian"](charged_raw)
        assert all(raw[i, pole] == -1 for i in interior)
        grounded = charged["principal"](raw, interior, fmpz_mat)
        family, trace = check_family(grounded, [sites[i] for i in interior], orbit, recorded)
        if "family" in result:
            assert grounded == first_grounded and family == result["family"]
        else:
            result["family"] = family
            first_grounded = grounded
            for q in charges:
                charged["exact_soft_weights"](soft, terms[q], q, raw, pole)
        delta = ball(a)/(height**2 + ball(b))
        epsilon = 2*delta - delta**2
        for q in charges:
            kernel = charged["soft_hopping"](terms[q], q, native["phases"](height), delta, len(sites))
            measured = charged["principal"](charged["commutator_laplacian"](kernel), interior, acb_mat)
            expected = acb_mat(grounded) - acb_mat(orbit_projector)*epsilon
            assert all(measured[i, j].overlaps(expected[i, j])
                       for i in range(len(interior)) for j in range(len(interior)))
        raw_cube = charged_raw*charged_raw*charged_raw
        values = [raw_cube[i, i] for i in charged["RAW_SITES"]]
        scale = ball(prior["interval_unit"])
        assert all(value.imag.contains(0) and lo*scale < value.real and value.real < hi*scale
                   for value, (lo, hi) in zip(values, witness["raw_cubics"], strict=True))
        u = 1 - 1/(2*(height**2 + ball("1/4")))
        response = cubic["evaluated"](num, u)/cubic["evaluated"](den, u)
        _, lock, _, g5, g10 = locking_parameters(response, ball(1))
        vector = vector_threshold(g5, g10, ball)
        assert ball("0.436058866170") < vector < ball("0.436058866172")
        magnitude = lock**2*epsilon*ball(trace/3)
        result["zero_rows"].append({
            "ordinal": ordinal,
            "height_dyadic": witness["height_dyadic"],
            "endpoint_zero_counts": counts,
            "gamma": directed_interval(height, places=14),
            "raw_cubics": [directed_interval(value.real, places=13) for value in values],
            "delta": directed_interval(delta),
            "epsilon": directed_interval(epsilon),
            "cubic_locking_response": directed_interval(response, places=30),
            "benchmark_locking_scale_GeV": directed_interval(lock, places=9),
            "benchmark_g5": directed_interval(g5),
            "benchmark_v_sqrt_delta_GeV": directed_interval(lock*delta.sqrt()),
            "conditional_negative_trace_shift_magnitude_GeV2": directed_interval(magnitude),
            "benchmark_vector_threshold_over_v_squared": directed_interval(vector),
            "benchmark_vector_to_conditional_shift_ratio": directed_interval(vector/(epsilon*ball(trace/3))),
        })
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="directory containing the nine files listed in PINS")
    args = parser.parse_args()
    if args.pins is None:
        with TemporaryDirectory() as temp:
            certificate = replay(Path(temp), download=True)
    else:
        certificate = replay(args.pins, download=False)
    print(json.dumps(certificate, indent=2))
