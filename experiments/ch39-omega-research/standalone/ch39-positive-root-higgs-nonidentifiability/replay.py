"""Enclose the Higgs deformation at the certified nineteen-site gauge root."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

from flint import arb, arb_series, ctx


ANCHOR = "dddd962e13793d2321c3d68979c9350863ba709d"
ANCHOR_SHA256 = "10394de7bdab5a10d8334c6cf0feb59eca9f57c3fa366bf495bd76560a59c031"
ANCHOR_URL = (
    "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/"
    f"{ANCHOR}/experiments/ch39-omega-research/standalone/"
    "ch39-cubic-absolute-gauge-masses/certificate.json"
)
ROOT_CENTER = ["2.4518431564591534616914", "-0.2594291257594691488139"]
SECTORS = ("X", "E", "C")
DIMENSIONS = (3, 1, 6)
INDEX_ROWS = (("4/5", "3/5", "1/10"), (0, 0, "3/2"), ("1/2", 0, 1))


def read_anchor(path):
    if path is None:
        with urlopen(ANCHOR_URL, timeout=30) as response:
            data = response.read()
    else:
        data = path.read_bytes()
    if sha256(data).hexdigest() != ANCHOR_SHA256:
        raise ValueError("Anchor certificate digest mismatch")
    return json.loads(data)


def from_ticks(pair, tick=arb(1)):
    lower, upper = map(arb, pair)
    return (lower * tick).union(upper * tick)


def outward_ticks(value, tick=arb(1)):
    scaled = value / tick
    return [
        str(scaled.lower().floor().unique_fmpz()),
        str(scaled.upper().ceil().unique_fmpz()),
    ]


def bridge_thresholds(masses, scale, c):
    # y = H^dagger H / v^2. The coefficient of y in V/v^4 gives m^2/v^2.
    factor = 1 + c * arb_series([0, 1])
    potential = arb_series([0])
    mass_moment, quartic_moment, log_moment = arb(0), arb(0), arb(0)
    log_sums = []
    for dimension, sector_masses in zip(DIMENSIONS, masses, strict=True):
        threshold_sum = arb(0)
        for mass in sector_masses:
            z = (mass / scale) ** 2
            squared_mass = z * factor**2
            assert (squared_mass[0] - z).contains(0)
            threshold_sum += (1 / squared_mass[0].sqrt()).log()
            potential -= dimension * squared_mass**2 * (squared_mass.log() - arb(3) / 2)
            weight = dimension * z**2
            mass_moment += weight * (z.log() - 1)
            quartic_moment += weight * (3 * z.log() - 1)
            log_moment += weight
        log_sums.append(threshold_sum)

    pi_squared = arb.pi() ** 2
    potential /= 16 * pi_squared
    mass = -c * scale**2 * mass_moment / (4 * pi_squared)
    quartic = -c**2 * quartic_moment / (8 * pi_squared)
    log_slope = c * scale**2 * log_moment / (2 * pi_squared)
    assert mass.overlaps(scale**2 * potential[1])
    assert quartic.overlaps(potential[2])

    gauge = [
        arb(4) / 3 * sum(arb(index) * value for index, value in zip(row, log_sums, strict=True))
        for row in INDEX_ROWS
    ]
    return mass, quartic, log_slope, gauge


def certify(anchor):
    assert anchor["u_limit"] == 1
    assert anchor["root_center_decimal"] == ROOT_CENTER
    assert anchor["charge_order_X_E_C"] == [-4, 6, 1]
    scale = from_ticks(anchor["locking_scale_GeV_ticks_1e-2"], arb("0.01"))
    masses = [[from_ticks(cell) for cell in row] for row in anchor["selected_masses_GeV"]]
    masses[2][0] = from_ticks(anchor["minimum_mass_GeV_ticks_1e-3"], arb("0.001"))
    assert [len(row) for row in masses] == [3, 3, 3]
    assert all(1000 < m < (4 * arb.pi()).sqrt() * scale for row in masses for m in row)

    zero_mass, zero_quartic, zero_slope, zero_gauge = bridge_thresholds(masses, scale, arb(0))
    assert zero_mass.is_zero() and zero_quartic.is_zero() and zero_slope.is_zero()
    mass, quartic, slope, gauge = bridge_thresholds(masses, scale, arb(1) / 1000)
    assert mass < 0 and quartic < 0 and slope > 0
    gauge_ticks = [outward_ticks(x, arb("0.00001")) for x in gauge]
    assert gauge_ticks == [outward_ticks(x, arb("0.00001")) for x in zero_gauge]
    return {
        "anchor": ANCHOR,
        "anchor_certificate_sha256": ANCHOR_SHA256,
        "u": anchor["u_limit"],
        "root_center_decimal": anchor["root_center_decimal"],
        "root_radian_outward_ticks_1e-23": anchor["root_radian_outward_ticks_1e-23"],
        "locking_scale_GeV_ticks_1e-2": anchor["locking_scale_GeV_ticks_1e-2"],
        "sector_order": list(SECTORS),
        "charge_order_X_E_C": anchor["charge_order_X_E_C"],
        "gauge_order": anchor["gauge_order"],
        "selected_masses_GeV_ticks_1": anchor["selected_masses_GeV"],
        "refined_C1_GeV_ticks_1e-3": anchor["minimum_mass_GeV_ticks_1e-3"],
        "matching_scale": "mu = v",
        "c_reference": "0",
        "c_witness": "1/1000",
        "bridge_gauge_threshold_both_actions_2pi_alpha_inv_ticks_1e-5": gauge_ticks,
        "bridge_delta_m_H_squared_GeV2_ticks_1e21": outward_ticks(mass, arb("1e21")),
        "bridge_delta_lambda_ticks_1e-10": outward_ticks(quartic, arb("1e-10")),
        "bridge_delta_m_H_squared_log_mu_slope_GeV2_ticks_1e21": outward_ticks(slope, arb("1e21")),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--anchor-certificate", type=Path, help="Offline copy of the pinned input")
    options = parser.parse_args()
    ctx.prec, ctx.cap, ctx.threads = 256, 3, 1
    print(json.dumps(certify(read_anchor(options.anchor_certificate)), indent=2))
