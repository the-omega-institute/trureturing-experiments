"""Certify the four Wilson indices at one numbered positive zeta zero."""

from argparse import ArgumentParser
from hashlib import sha256
from importlib import import_module
import json
import os
from pathlib import Path

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
WITNESS = 43001
SOURCES = {
    "ch39-free-torus-magnetic-cover.py": "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "ch39-free-reference-candidate-magnetic-index.py": "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328",
    "ch39-free-reference-real-zero-candidates.py": "4ec4bc044d4617e66412498c8dea3b44b04304764ae1656ef3b3114891319d34",
}


def checked_sources(expected):
    for name, digest in expected.items():
        if sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch: {name}")


def dyadic(point):
    assert point.is_exact()
    return list(map(int, point.man_exp()))


def endpoints(ball):
    return [dyadic(ball.lower()), dyadic(ball.upper())]


def indexed_height(number):
    zero = acb.zeta_zero(number)
    height = zero.imag
    assert zero.real == arb(1)/2 and height > 0 and height.rad() < arb(2)**-120
    scale = 2**20
    cell = int((scale*height.mid()).floor().unique_fmpz())
    cuts = [arb(cell-1)/scale, arb(cell+2)/scale]
    assert cuts[0] < height < cuts[1]
    counts = [int(t.zeta_nzeros().unique_fmpz()) for t in cuts]
    assert counts == [number-1, number], (number, counts)
    return height, cuts, counts


def certify_dilations(magnetic, certifier, tau, turns):
    base, hops, links, degree = magnetic.prepare(magnetic.load_magnetic())
    assert base.nrows() == 1036 and len(links) == 425 and degree == 18
    error = arb(magnetic.INVERSE_ERROR.numerator)/magnetic.INVERSE_ERROR.denominator
    data = base, error, hops, links
    dilations = []
    for power in (1, 2, 3, 4):
        # Integer edge addresses allow a separate exact lift for each clock.
        lifted = [power*t for t in turns]
        angles = tuple(tau*(t - int(t.mid().floor().unique_fmpz())) for t in lifted)
        result = certifier.certify(data, angles)
        assert result["status"] == "invertible", (power, result)
        assert result["negative"] + result["positive"] == base.nrows()
        dilations.append({"power": power, **result})

    return dilations


def main():
    if not __debug__:
        raise SystemExit("Run without -O to retain the certificate checks.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("number", type=int, help=f"one-based positive zero number, e.g. {WITNESS}")
    args = parser.parse_args()
    if args.number < 1:
        parser.error("number must be positive")

    ctx.prec, ctx.threads = 160, 1
    height, cuts, counts = indexed_height(args.number)
    checked_sources(SOURCES)
    magnetic = import_module("ch39-free-torus-magnetic-cover")
    checked_sources(magnetic.SOURCES)
    clock = import_module("ch39-free-reference-real-zero-candidates")
    certifier = import_module("ch39-free-reference-candidate-magnetic-index")
    tau = 2*arb.pi()
    turns = tuple(height*slope for slope in clock.arb_slopes())
    turns = tuple(t - int(t.floor().unique_fmpz()) for t in turns)
    assert all(0 < t < 1 for t in turns)

    # Match the working precision of the published free magnetic certificate.
    with ctx.workprec(128):
        dilations = certify_dilations(magnetic, certifier, tau, turns)
    schur_dimension = dilations[0]["negative"] + dilations[0]["positive"]

    indices = [row["I"] for row in dilations]
    if args.number == WITNESS:
        assert indices == [3, 3, 0, 0], indices
    print(json.dumps({
        "zero": args.number,
        "height_precision_bits": ctx.prec,
        "matrix_precision_bits": 128,
        "height_dyadic": endpoints(height),
        "cut_dyadic": [dyadic(t) for t in cuts],
        "cut_counts": counts,
        "turns_dyadic": [endpoints(t) for t in turns],
        "model": {"h": 1, "s": 5, "color": "identity", "period": 13, "mass": "139/40",
                  "schur_dimension": schur_dimension, "free_schur_inertia": [518, 518],
                  "inverse_error_upper": str(magnetic.INVERSE_ERROR)},
        "sources_sha256": {**SOURCES, **magnetic.SOURCES},
        "gap_scale": certifier.SCALE,
        "dilations": dilations,
        "double_singlet": indices[:2] == [3, 3],
        "three_singlets": indices[:3] == [3, 3, 3],
        "fifteen_weights": indices == [3, 3, 3, 3],
    }, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
