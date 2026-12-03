"""Certified finite-sample distance of the real prime-19 clock from shell triangle readouts."""
from collections import Counter
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
MODEL_INPUTS = {
    "ch39-shell-clock-holonomy.py": "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    "ch39-shell-zero-alias-census.py": "fba1db7afa0121691fb6f266d29beb27ff3b0aede12898f946679b428ed895d3",
}
HERE = Path(__file__).resolve().parent
ORDINALS = (1, 2, 3, 5, 8, 13, 21, 34)


def counts_by_clock():
    shell = run_path(str(HERE / "ch39-shell-clock-holonomy.py"))
    sites, edges, _ = shell["build"]()
    counts = Counter()
    for i, j, k in permutations(range(len(sites)), 3):
        path = i, j, k, i
        if all(edge in edges for edge in zip(path, path[1:])):
            address, _ = shell["transport"](path, edges)
            counts[address] += 1
    assert set(counts) == {(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)}
    return {f"{a},{b}": counts[a, b] for a, b in sorted(counts)}


def bounds(value):
    scaled = value * 10**6
    left = int(scaled.lower().floor().fmpz())
    right = int(scaled.upper().ceil().fmpz())
    assert right == left + 1
    assert arb(left) < scaled < arb(right)
    return [left, right]


def projection(rows, target):
    basis = arb_mat(rows)
    column = arb_mat([[v] for v in target])
    gram = basis.transpose() * basis
    rhs = basis.transpose() * column
    assert gram.det() > 0
    coefficients = gram.solve(rhs)
    energy = sum(y**2 for y in target)
    centered = energy - sum(target)**2 / len(target)
    residual = energy - (rhs.transpose() * coefficients)[0, 0]
    errors = column - basis * coefficients
    assert residual.overlaps(sum(errors[i, 0]**2 for i in range(len(rows))))
    assert 0 < residual < centered
    return {"count": len(rows),
            "unexplained_centered_variance": bounds(residual / centered),
            "minimum_root_mean_square_error": bounds((residual / len(rows)).sqrt())}


def main():
    for name, digest in MODEL_INPUTS.items():
        if sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    ctx.prec, ctx.threads = 192, 1
    counts = counts_by_clock()
    split, stop = 1561, 3573
    zeros = acb.zeta_zeros(1, stop + 1)
    assert arb(2048).zeta_nzeros() == split and arb(4096).zeta_nzeros() == stop
    assert zeros[split - 1].imag < 2048 < zeros[split].imag
    assert 0 < zeros[0].imag and zeros[stop - 1].imag < 4096 < zeros[stop].imag
    assert all(z.real == arb(1) / 2 for z in zeros)
    assert all(a.imag < b.imag for a, b in zip(zeros, zeros[1:]))
    angles = {k: (1 - arb(k) / 1734).acos() for k in (244, 724, 804)}
    freq = angles[724] - angles[244], angles[804] - angles[244]
    prime = arb(19).log()
    rows, target = [], []
    for z in zeros[:stop]:
        row = [arb(1)]
        for f in (freq[0], freq[1], freq[0] - freq[1]):
            s, c = (z.imag * f).sin_cos()
            row.extend((c, s))
        rows.append(row)
        target.append((prime * z.imag).cos())

    selected = [rows[n - 1] for n in ORDINALS]
    y = [target[n - 1] for n in ORDINALS]
    dual = [(-1)**i * arb_mat(selected[:i] + selected[i + 1:]).det() for i in range(8)]
    for col in range(7):
        assert sum(w * row[col] for w, row in zip(dual, selected)).contains(0)
    signed = sum(w * value for w, value in zip(dual, y))
    denominator = sum(abs(w) for w in dual)
    assert abs(signed) > 0 and denominator > 0
    return {"source": MODEL_PIN, "prime": 19, "precision_bits": ctx.prec,
            "rooted_oriented_triangles": counts, "output_interval_units": "1e-6",
            "ordinal_witness": list(ORDINALS),
            "eight_ordinate_uniform_error_lower_witness": bounds(abs(signed) / denominator),
            "heights_0_to_2048": projection(rows[:split], target[:split]),
            "heights_2048_to_4096": projection(rows[split:], target[split:]),
            "heights_0_to_4096": projection(rows, target)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions must be enabled")
    print(json.dumps(main(), indent=2))
