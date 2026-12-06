"""Shared Arb reporting, dual-precision comparison and CSV export."""

import argparse
import csv
from fractions import Fraction
import json
from pathlib import Path
import re

import flint
from flint import acb, acb_series, arb, ctx, fmpq


class Results:
    def __init__(self):
        self.balls = {}
        self.exact = {}

    def ball(self, key, value):
        assert key not in self.balls
        value = arb(value)
        assert value.is_finite(), (key, value)
        self.balls[key] = {
            "arb": value.str(70 if ctx.prec == 256 else 89),
            "lower": [int(v) for v in value.lower().man_exp()],
            "upper": [int(v) for v in value.upper().man_exp()],
            "relative_accuracy_bits": value.rel_accuracy_bits(),
        }

    def zero(self, key, value):
        assert value.contains(0), (key, value)
        self.ball(key, value)

    def fact(self, key, value):
        assert key not in self.exact
        self.exact[key] = value


def run(name, calculate):
    parser = argparse.ArgumentParser()
    parser.add_argument("--bits", type=int, choices=(256, 320), required=True)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    ctx.prec = args.bits
    ctx.threads = 1
    assert (flint.__version__, flint.__FLINT_VERSION__) == ("0.9.0", "3.6.0")
    results = Results()
    calculate(results)
    out = args.output / f"{name}-{args.bits}.json"
    out.write_text(json.dumps({
        "precision_bits": args.bits, "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__, "exact": results.exact,
        "balls": results.balls,
    }, indent=2, ensure_ascii=True) + "\n", encoding="ascii")
    print(f"{out}: {len(results.exact)} exact records, {len(results.balls)} Arb balls")


def maximum(values):
    """Natural interval extension of max, with exact equality handled by union."""
    values = list(values)
    return max(v.lower() for v in values).union(max(v.upper() for v in values))


def rounds_to(value, decimal):
    """Certify nearest rounding to a decimal string with no ties."""
    digits = len(decimal.partition(".")[2])
    center = fmpq(int(decimal.replace(".", "")), 10 ** digits)
    half_unit = fmpq(1, 2 * 10 ** digits)
    return arb(center - half_unit) < value < arb(center + half_unit)


def hardy_sign(t):
    """Sign of the real Hardy Z function, evaluated with acb.zeta."""
    phase = acb(arb(fmpq(1, 4)), t / 2).lgamma().imag - t * arb.pi().log() / 2
    z = acb(0, phase).exp() * acb(arb(fmpq(1, 2)), t).zeta()
    assert z.imag.contains(0)
    return int(z.real > 0) - int(z.real < 0)


def critical_zeros(count, results):
    """Half-integer sign scan, Newton proposals, signed dyadic enclosure."""
    halfway = arb(fmpq(1, 2))
    left = arb(10)
    left_sign = hardy_sign(left)
    assert left_sign and left.zeta_nzeros().unique_fmpz() == 0
    roots = []
    while len(roots) < count:
        assert left < 200, "The scan failed to isolate the requested zeros"
        right = left + halfway
        right_sign = hardy_sign(right)
        assert right_sign
        if left_sign != right_sign:
            lo, hi = left, right
            for _ in range(12):
                mid = (lo + hi) / 2
                sign = hardy_sign(mid)
                assert sign
                if sign == left_sign:
                    lo = mid
                else:
                    hi = mid
            t = (lo + hi) / 2
            for _ in range(8):
                s = acb(halfway, t)
                series = acb_series([s, acb(1)], 2).zeta()
                assert series[0].overlaps(s.zeta())
                t = (s - s.zeta() / series[1]).imag.mid()
            margin = arb(2) ** (18 - ctx.prec)
            tight_lo, tight_hi = (t - margin).mid(), (t + margin).mid()
            assert lo < tight_lo < tight_hi < hi
            assert hardy_sign(tight_lo) == left_sign
            assert hardy_sign(tight_hi) == right_sign
            gamma = tight_lo.union(tight_hi)
            residual = acb(halfway, gamma).zeta()
            assert residual.contains(0)
            index = len(roots) + 1
            results.ball(f"zero/{index}/gamma", gamma)
            results.zero(f"zero/{index}/zeta_re", residual.real)
            results.zero(f"zero/{index}/zeta_im", residual.imag)
            roots.append(gamma)
        left, left_sign = right, right_sign
    # The count in the full strip includes multiplicity. These disjoint
    # brackets each contain a critical-line zero, so all are simple and indexed.
    assert left.zeta_nzeros().unique_fmpz() == count
    results.fact("zero_index_certificate", {
        "first_scan_point": 10, "last_scan_point": str(left.fmpq()),
        "full_strip_count_below_last_scan_point": count,
        "disjoint_signed_brackets": count,
    })
    return roots


def dyadic(pair):
    mantissa, exponent = pair
    return Fraction(mantissa) * Fraction(2) ** exponent


def compare(root):
    report = {}
    for name in ("suite1", "suite2", "suite3"):
        path = root / f"{name}-256.json"
        narrow_path = root / f"{name}-320.json"
        low, high = (json.loads(file.read_text()) for file in (path, narrow_path))
        assert (low["precision_bits"], high["precision_bits"]) == (256, 320)
        assert low["exact"] == high["exact"], name
        assert low["balls"].keys() == high["balls"].keys(), name
        overlap_only = []
        narrower = 0
        for key, ball_low in low["balls"].items():
            ball_high = high["balls"][key]
            a, b = (dyadic(ball_low[side]) for side in ("lower", "upper"))
            c, d = (dyadic(ball_high[side]) for side in ("lower", "upper"))
            assert max(a, c) <= min(b, d), (name, key)
            if not a <= c <= d <= b:
                overlap_only.append(key)
            narrower += int(d - c < b - a)
        report[name] = {
            "exact_records": len(low["exact"]),
            "overlap": len(low["balls"]),
            "320_inside_256": len(low["balls"]) - len(overlap_only),
            "strictly_narrower_320": narrower,
            "overlap_only_keys": overlap_only,
        }
    out = root / "precision-agreement.json"
    out.write_text(json.dumps(report, indent=2) + "\n")
    for name, data in report.items():
        print(name, {k: v for k, v in data.items() if k != "overlap_only_keys"})
        assert not data["overlap_only_keys"], (name, data["overlap_only_keys"])


PRECISIONS = (256, 320)


def read(root, suite):
    return {bits: json.loads((root / f"suite{suite}-{bits}.json").read_text())
            for bits in PRECISIONS}


def values(data, key, names):
    return [data[bits]["balls"][f"{key}/{name}"]["arb"]
            for bits in PRECISIONS for name in names]


def write(root, name, fields, rows):
    with (root / f"{name}.csv").open("w", newline="", encoding="ascii") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def columns(names):
    return [f"{name}_{bits}" for bits in PRECISIONS for name in names]


def export_channels(root):
    data = read(root, 3)
    keys = data[256]["balls"]
    energy_fields = ("radial", "directional", "total", "directional_share")
    bias_fields = ("quadratic_bias_energy", "directional_minus_quadratic_bias", "directional_over_quadratic_bias")
    energy_rows = []
    gap_rows = []
    for key in keys:
        if match := re.fullmatch(r"q(\d+)/y(\d+)/(floor|exp)/(\w+)_energy/radial", key):
            case = key.removesuffix("/radial")
            q, y, convention, channel = match.groups()
            benchmark = []
            for bits in PRECISIONS:
                balls = data[bits]["balls"]
                prefix = f"q{q}/y{y}/{convention}"
                benchmark.extend(
                    balls[key]["arb"] if key in balls else ""
                    for key in (f"{prefix}/quadratic_bias_energy", *(f"{case}/{name}" for name in bias_fields[1:]))
                )
            energy_rows.append([q, y, convention, channel, *values(data, case, energy_fields), *benchmark])
        if match := re.fullmatch(r"q(\d+)/y(\d+)/(floor|exp)/QR(\d+)_QNR(\d+)/gap", key):
            case = key.removesuffix("/gap")
            gap_rows.append([*match.groups(), *values(data, case, ("gap", "gap_minus_target"))])
    write(root, "channel-energies", ["q", "y", "X_convention", "F", *columns(energy_fields), *columns(bias_fields)], energy_rows)
    write(root, "channel-qr-qnr-gaps", ["q", "y", "X_convention", "QR", "QNR", *columns(("gap", "gap_minus_target"))],
          gap_rows)

    residue_fields = ("theta", "psi", "psi_minus_theta_over_sqrtX",
                      "psi_minus_theta_over_sqrtX_minus_c_over_phi",
                      "Pi_minus_pi_over_half_Li_sqrtX",
                      "Pi_minus_pi_over_half_Li_sqrtX_minus_c_over_phi",
                      "Pi_minus_pi_times_logX_over_sqrtX",
                      "Pi_minus_pi_times_logX_over_sqrtX_minus_c_over_phi",
                      "Cheb_cube_component", "Cheb_exponents_ge_4_component",
                      "Pi_cube_component_over_half_Li_sqrtX", "Pi_exponents_ge_4_component_over_half_Li_sqrtX",
                      "Cheb_cube_offset", "Pi_cube_offset", "R3_psi_minus_theta", "R3_Pi_minus_pi")
    exact_fields = ("pi", "Pi", "Pi_minus_pi", "c", "c_over_phi", "power_counts_by_exponent")
    cube_fields = ("c3", "c3_over_phi", "prime_cube_count", "Pi_cube_component", "Pi_exponents_ge_4_component")
    residue_rows = []
    for key, row in data[256]["exact"].items():
        if match := re.fullmatch(r"q(\d+)/y(\d+)/(floor|exp)/a(\d+)", key):
            cube = data[256]["exact"][f"{key}/cube"]
            residue_rows.append([*match.groups(), *(row[field] for field in exact_fields),
                                 *(cube[field] for field in cube_fields),
                                 *values(data, key, residue_fields)])
    write(root, "channel-residues", ["q", "y", "X_convention", "a", *exact_fields, *cube_fields, *columns(residue_fields)], residue_rows)


def export_spectra(root):
    data = read(root, 2)
    rows = []
    for key in data[256]["balls"]:
        if match := re.fullmatch(r"g(\d+)/d([0-9.]+)/N(\d+)/parity(-?1)/lambda_plus", key):
            case = key.removesuffix("/lambda_plus")
            rows.append([*match.groups(), *values(data, case, ("lambda_plus", "lambda_minus"))])
    write(root, "quartet-spectra", ["zero_index", "delta", "N", "parity", *columns(("lambda_plus", "lambda_minus"))], rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path, default=Path(__file__).parent)
    parser.add_argument("--tables", action="store_true", help="also generate the four CSV tables")
    args = parser.parse_args()
    compare(args.output)
    if args.tables:
        export_channels(args.output)
        export_spectra(args.output)


if __name__ == "__main__":
    main()
