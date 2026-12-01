"""Enumerate the closed five-link faces and certify a coordinate-trace collision."""

from hashlib import sha256
from importlib import import_module
from itertools import product
import json
import os
from pathlib import Path
from runpy import run_path
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import numpy as np
from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
SOURCES = {
    "ch39-zero36-compact-flux-and-index":
        "ef70c6ae23290bfcaf4a5916cf698ac46a5a35aa60d2f6b98fd1f9dbe1311a70",
    "ch39-free-torus-magnetic-cover":
        "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "ch39-zero36-first-certified-box-winding":
        "568aed3d356558f727a1d7f93e6b60077c4771246d78e76aee49cec93930d3e8",
    "ch39-free-reference-candidate-magnetic-index":
        "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328",
    "ch39-free-reference-real-zero-candidates":
        "4ec4bc044d4617e66412498c8dea3b44b04304764ae1656ef3b3114891319d34",
}
FACES = ((1, 0), (2, -1), (3, -1))
WINDING = 75


def emit(kind, **fields):
    print(json.dumps({"kind": kind, **fields}, sort_keys=True,
                     separators=(",", ":"), allow_nan=False), flush=True)


def face_catalog(cells):
    catalog = {}
    for (i, j), (addresses, codes) in cells.items():
        witnesses = []
        for code, address in enumerate(addresses):
            first = int(np.flatnonzero(codes == code)[0])
            site = tuple(map(int, np.unravel_index(first, codes.shape)))
            witnesses.append({"address": address, "z": site})
        catalog[i + 1, j + 1] = witnesses
    return catalog


def signed_chebyshev(cosine, winding):
    """Return cos(n a) and the polynomial factor in sin(n a) = factor sin(a)."""
    previous_cosine, next_cosine = 1, cosine
    previous_factor, next_factor = 0, 1
    for _ in range(abs(winding)):
        previous_cosine, next_cosine = next_cosine, 2*cosine*next_cosine-previous_cosine
        previous_factor, next_factor = next_factor, 2*cosine*next_factor-previous_factor
    return previous_cosine, -previous_factor if winding < 0 else previous_factor


def real_character(traces, address):
    first, second, total = traces
    p, q = address
    # (p,q) = (p+2q)(1,0) - q(2,-1).
    first_cos, first_sin_factor = signed_chebyshev(first, p+2*q)
    second_cos, second_sin_factor = signed_chebyshev(second, -q)
    return first_cos*second_cos - first_sin_factor*second_sin_factor*(first*second-total)


def check_endpoints(addresses):
    fourth_root_cosines = (1, 0, -1, 0)
    for alpha, beta in product(range(4), repeat=2):
        traces = tuple(fourth_root_cosines[k % 4] for k in (alpha, beta, alpha+beta))
        assert all(
            real_character(traces, (p, q)) ==
            fourth_root_cosines[((p+2*q)*alpha-q*beta) % 4]
            for p, q in addresses
        )


def phase(angles, address):
    p, q = address
    return (2*arb.pi())*(p*angles[0]+q*angles[1])


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    for name, expected in SOURCES.items():
        source = ROOT / (name + ".py")
        assert sha256(source.read_bytes()).hexdigest() == expected, source

    compact = run_path(str(ROOT / "ch39-zero36-compact-flux-and-index.py"))
    magnetic = run_path(str(ROOT / "ch39-free-torus-magnetic-cover.py"))
    counted = run_path(str(ROOT / "ch39-zero36-first-certified-box-winding.py"))
    certifier = import_module("ch39-free-reference-candidate-magnetic-index")
    cells, _, coordinate = compact["addresses"](magnetic)
    catalog = face_catalog(cells)
    addresses = set().union(*(values for values, _ in cells.values()))
    assert all(p == 0 or q == 0 for p, q in coordinate)
    assert all(any(entry["address"] == face for (_, j), rows in catalog.items()
                   if j == 5 for entry in rows) for face in FACES)
    first, second, total = FACES
    assert first[0]*second[1] - first[1]*second[0] == -1
    assert total == tuple(a+b for a, b in zip(first, second, strict=True))
    check_endpoints(addresses)
    emit("addresses", period=compact["PERIOD"], edge_sha256=magnetic["EDGE_SHA"],
         coordinate_addresses=coordinate, real_trace_basis=FACES)
    for (i, j), witnesses in catalog.items():
        emit("plane", i=i, j=j, witnesses=witnesses)

    ctx.prec, ctx.threads = 256, 1
    alpha = [(1-arb(d)/1734).acos() for d in (244, 724, 804)]
    slopes = [(clock-alpha[0])/(2*arb.pi()) for clock in alpha[1:]]
    source, height_guard = counted["counted_phase"](36, slopes)
    x, y = (compact["wrapped"](WINDING*turn) for turn in source)
    original, flipped = (x, y), (x, 1-y)
    emit("height", **height_guard, winding=WINDING)
    for label, turns in (("original", original), ("second_angle_flip", flipped)):
        traces = tuple(phase(turns, face).cos() for face in FACES)
        a, b, c = traces
        assert (a*a + b*b + c*c - 2*a*b*c).contains(1)
        assert all(real_character(traces, face).overlaps(phase(turns, face).cos())
                   for face in addresses)
        emit("trace", case=label, turns_e24=list(map(counted["outward"], turns)),
             real_traces_e24=list(map(counted["outward"], traces)))
    mixed_address = (2, -1)
    original_trace = phase(original, mixed_address).cos()
    flipped_trace = phase(flipped, mixed_address).cos()
    assert original_trace < flipped_trace or flipped_trace < original_trace

    ctx.prec = 128
    data = certifier.prepare()
    schur_size = data[0].nrows()
    assert schur_size == 1036 and data[-1] and len(data[-1]) == 425
    free_full_half = 2*compact["PERIOD"]**4
    for label, turns, expected in (("original", original, 3),
                                   ("second_angle_flip", flipped, 2)):
        result = certifier.certify(data, tuple(2*arb.pi()*turn for turn in turns))
        assert result["status"] == "invertible", result
        assert (result["negative"], result["positive"]) == (518+expected, 518-expected)
        assert result["I"] == expected and result["wilson_ticks"] > 0
        full_inertia = [free_full_half+result["I"], 0, free_full_half-result["I"]]
        emit("wilson", case=label, power=1, full_inertia=full_inertia, **result)


if __name__ == "__main__":
    main()
