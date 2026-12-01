"""Certify which actual zero heights can hit the published local gauge root."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx


SOURCE = "ch39-two-target-full-gauge-triple-reference-domain.md"
SOURCE_SHA = "ce0faf0232abde0ef8ea3dde52bc39ecdaecbf0c8f86d75a5cd0d46c67938725"
HEIGHT_CAP = 10**9
SCALE = 10**40
HEIGHT_DENOMINATOR = 2**24


def integer_floor(x):
    return int(x.floor().unique_fmpz())


def integer_ceil(x):
    return int(x.ceil().unique_fmpz())


def floor_sum(n, modulus, slope, offset):
    """Sum floor((slope*k+offset)/modulus) for 0 <= k < n."""
    total = 0
    while True:
        whole_slope, slope = divmod(slope, modulus)
        whole_offset, offset = divmod(offset, modulus)
        total += n * (n - 1) // 2 * whole_slope + n * whole_offset
        height = slope * n + offset
        if height < modulus:
            return total
        n, offset = divmod(height, modulus)
        modulus, slope = slope, modulus


def phase_boxes():
    data = Path(__file__).with_name(SOURCE).read_bytes()
    assert sha256(data).hexdigest() == SOURCE_SHA
    bounds = [
        ("0.145000178688", "0.145000188616"),
        ("0.381711389738", "0.381711424546"),
    ]
    for variable, (lo, hi) in zip(("u", "v"), bounds, strict=True):
        assert fr"\({variable}\)（周数） | \([{lo},{hi}]\)" in data.decode()
    return [arb(lo).union(arb(hi)) for lo, hi in bounds]


def theta(chord):
    return (1 - arb(chord) / 1734).acos()


def winding_candidates(nu, ratio, u, v, exhaustive):
    last = integer_ceil((nu * HEIGHT_CAP).upper())
    slope = integer_floor(ratio * SCALE)
    offset = 2 * (ratio * u - v)
    lower = integer_floor((SCALE * offset).lower()) - 1
    upper = integer_ceil((SCALE * offset).upper()) + last + 1
    assert 0 < upper - lower < SCALE

    def count(n):
        return (floor_sum(n, SCALE, slope, upper)
                - floor_sum(n, SCALE, slope, lower - 1))

    direct = sum((slope*k + upper)//SCALE - (slope*k + lower - 1)//SCALE
                 for k in range(1024))
    assert count(1024) == direct
    candidates = []
    for rank in range(1, count(last + 1) + 1):
        left, right = 0, last
        while left < right:
            middle = (left + right) // 2
            if count(middle + 1) >= rank:
                right = middle
            else:
                left = middle + 1
        assert count(left) == rank - 1 and count(left + 1) == rank
        candidates.append(left)
    if exhaustive:
        residue = upper % SCALE
        increment = slope % SCALE
        direct_candidates = []
        for k in range(last + 1):
            if residue <= upper - lower:
                direct_candidates.append(k)
            residue += increment
            if residue >= SCALE:
                residue -= SCALE
        assert direct_candidates == candidates
    return last, candidates


def certify(exhaustive):
    ctx.prec = 200
    u, v = phase_boxes()
    nu = (theta(724) - theta(244)) / arb.pi()
    ratio = (theta(804) - theta(244)) / (theta(724) - theta(244))
    assert 0 < 2*u < 1 and 0 < 2*v < 1 and 0 < nu and 1 < ratio
    last, candidates = winding_candidates(nu, ratio, u, v, exhaustive)
    rows = []
    for k in candidates:
        height = (k + 2*u) / nu
        lo = integer_floor((height * HEIGHT_DENOMINATOR).lower()) - 1
        hi = integer_ceil((height * HEIGHT_DENOMINATOR).upper()) + 1
        left = arb(lo) / HEIGHT_DENOMINATOR
        right = arb(hi) / HEIGHT_DENOMINATOR
        assert left < height < right
        count_left = left.zeta_nzeros().unique_fmpz()
        count_right = right.zeta_nzeros().unique_fmpz()
        assert count_left is not None and count_right == count_left
        rows.append([k, lo, hi, int(count_left), int(count_right)])
    assert len(rows) == 13
    return dict(height_cap=HEIGHT_CAP, last_winding_inclusive=last,
                height_denominator=HEIGHT_DENOMINATOR, zero_free_slabs=rows,
                phase_source_sha256=SOURCE_SHA)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all certificate checks execute")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--exhaustive", action="store_true",
                        help="also scan all 131178050 winding numbers directly")
    print(json.dumps(certify(parser.parse_args().exhaustive),
                     sort_keys=True, separators=(",", ":")))
