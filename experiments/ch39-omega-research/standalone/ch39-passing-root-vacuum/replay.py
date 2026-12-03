"""Directed proper-time coefficients at the published passing gauge root."""
import argparse
import contextlib
from dataclasses import dataclass
from hashlib import sha256
import io
import json
from pathlib import Path
from urllib.request import urlopen

from flint import arb, ctx

BASE = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
RESEARCH = "experiments/ch39-omega-research"
ANCHOR = "dddd962e13793d2321c3d68979c9350863ba709d"
SPECTRA = "7ebb6f8fe2e16a76e997f43403ac4cb47ae7f898"
AVERAGE = "6be7e2c2b92400e8076ec07e8982b434d77cad57"
PINS = {
    "gauge": (ANCHOR, "standalone/ch39-cubic-absolute-gauge-masses/certificate.json",
              "10394de7bdab5a10d8334c6cf0feb59eca9f57c3fa366bf495bd76560a59c031"),
    "scalar": (SPECTRA, "replay/ch39-locking-scalar-spectrum.py",
               "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1"),
    "vector": (SPECTRA, "replay/ch39-locking-vector-spectrum.py",
               "65a4b48c33fe8948d00061838a210c84020d4d659a041362750600e56909bf40"),
}
ROOT = ("2.4518431564591534616914", "-0.2594291257594691488139")
PLANCK = "1.22089e19"


def load(key, directory):
    oid, path, digest = PINS[key]
    if directory is None:
        with urlopen(f"{BASE}/{oid}/{RESEARCH}/{path}", timeout=20) as response:
            data = response.read()
    else:
        data = (directory / oid / path).read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Source digest mismatch: {oid}:{path}")
    if key == "gauge":
        return json.loads(data)
    namespace = {"__name__": "_pinned_source", "__file__": path}
    exec(compile(data, path, "exec"), namespace)
    return namespace


def enclosure(bounds, places=0):
    lower, upper = map(arb, bounds)
    return lower.union(upper) / 10**places


@dataclass(frozen=True)
class Block:
    mass2: arb
    count: int
    volume_weight: int
    curvature_weight_times_six: int


def spectrum(gauge, scalar, vector):
    assert gauge["root_center_decimal"] == list(ROOT) and gauge["u_limit"] == 1
    assert gauge["charge_order_X_E_C"] == [-4, 6, 1]
    with contextlib.redirect_stdout(io.StringIO()):
        vector["verify"]()
    counts, indices = scalar["spectrum"]()
    assert counts == {(1, 0): 112, (1, -2): 66, (1, -4): 49, (1, -10, 12): 24,
                      (1, -6): 96, (1, -10): 14, (1, -12): 14, (1, -48): 1}
    assert indices[1, -12][0] > 0 and indices[1, -48] == [0, 0, 0]

    v = enclosure(gauge["locking_scale_GeV_ticks_1e-2"], 2)
    unit = enclosure(gauge["matched_unit_GeV_ticks_1e-2"], 2)
    low = enclosure(gauge["g_low_ticks_1e-15"], 15)
    high2 = (2*low)**2
    vectors = [Block(arb(0), 12, 2, -4)]
    for eigenvalue, count in ((4*high2, 12), ((2-arb(2).sqrt())*high2, 12),
                              ((2+arb(2).sqrt())*high2, 12), (high2, 75)):
        vectors.append(Block(eigenvalue, count, 3, -3))

    goldstones = 24 + 99 - 12
    assert sum(row.count for row in vectors[1:]) == goldstones
    scalars = [Block(arb(0), counts[1, 0]-goldstones, 1, 1),
               Block(arb(0), 4, 1, 1), Block(arb(1), 6, 1, 1)]
    for polynomial, count in counts.items():
        if polynomial == (1, -10, 12):
            scalars.extend(Block(5+sign*arb(13).sqrt(), count, 1, 1) for sign in (-1, 1))
        elif polynomial != (1, 0):
            scalars.append(Block(arb(-polynomial[1]), count, 1, 1))
    assert sum(row.count for row in scalars) == 299
    scalar_mass_sum = sum(row.count*row.mass2 for row in scalars)
    assert abs(scalar_mass_sum-1506) < arb("1e-40")

    diracs = []
    for bounds, eigenvalues, count in zip(gauge["selected_masses_GeV"],
                                          gauge["selected_positive_eigenvalues_ticks_1e-16"],
                                          (3, 1, 6), strict=True):
        for mass_bounds, spectrum_bounds in zip(bounds, eigenvalues, strict=True):
            mass = enclosure(mass_bounds)
            assert mass.overlaps(unit*enclosure(spectrum_bounds, 16))
            assert 1000 < mass and mass < (4*arb.pi()).sqrt()*v
            diracs.append(Block((mass/v)**2, count, -4, 2))
    assert sum(row.count for row in diracs) == 30
    assert all(row.mass2 < 12 for row in vectors+diracs)

    # The scalar certificate identifies a charged 12v² block and a neutral 48v² singlet.
    groups = {"vectors": vectors, "physical_scalars": scalars, "heavy_Diracs": diracs,
              "light_Weyl": [Block(arb(0), 45, -2, 1)]}
    return v, low, groups


def kernel(argument, order):
    if order == 0:
        return (-argument).exp()
    if argument.is_zero():
        return arb(1)/(order-1)
    return argument.expint(order)


def trace(rows, order, weight, lower, upper=None):
    if upper is None:
        upper = lower
    total = arb(0)
    for row in rows:
        argument = row.mass2 / lower.union(upper)
        value = kernel(argument.lower(), order).union(kernel(argument.upper(), order))
        total += getattr(row, weight)*row.count*value
    return total


def signed_counts(rows, weight):
    return sum(row.count*getattr(row, weight) for row in rows)


def grid_sign(func, first, last, denominator, sign):
    for index in range(first, last):
        lower, upper = arb(index)/denominator, arb(index+1)/denominator
        assert sign*func(lower, upper) > 0, (index, denominator)


def ticks(value, scale):
    lower = (value/arb(scale)).lower().floor().unique_fmpz()
    upper = (value/arb(scale)).upper().ceil().unique_fmpz()
    return [str(lower), str(upper)]


def certify(gauge, scalar, vector):
    v, low, groups = spectrum(gauge, scalar, vector)
    rows = [row for group in groups.values() for row in group]
    volume_weight = "volume_weight"
    curvature_weight = "curvature_weight_times_six"
    massless = [row for row in rows if row.mass2.is_zero()]
    assert (signed_counts(rows, volume_weight), signed_counts(rows, curvature_weight)) == (446, 23)
    assert (signed_counts(massless, volume_weight), signed_counts(massless, curvature_weight)) == (-61, 2)
    positive_volume = [row for row in rows if row.volume_weight > 0]
    massive = [row for row in rows if not row.mass2.is_zero()]
    negative_massive_curvature = [row for row in massive if row.curvature_weight_times_six < 0]
    positive_curvature = [row for row in rows if row.curvature_weight_times_six > 0]
    assert signed_counts(positive_volume, volume_weight) == 656
    assert signed_counts(positive_curvature, curvature_weight) == 404

    def volume(lower, upper=None):
        return trace(rows, 3, volume_weight, lower, upper)

    def curvature(lower, upper=None):
        return trace(rows, 2, curvature_weight, lower, upper)/6

    one_eighth = arb(1)/8
    assert -arb(61)/2 + trace([row for row in positive_volume if not row.mass2.is_zero()],
                              3, volume_weight, one_eighth) < 0
    grid_sign(volume, 4, 64, 32, -1)
    # For y >= 2 each positive exponential increases and negative weights cost at most 210.
    assert trace(positive_volume, 0, volume_weight, arb(2)) - 210 > 0
    vacuum = ("2.3180466", "2.3180469")
    assert volume(arb(vacuum[0])) < 0 < volume(arb(vacuum[1]))

    assert 2 + trace(negative_massive_curvature, 2, curvature_weight, one_eighth) > 0
    grid_sign(curvature, 4, 56, 32, 1)
    grid_sign(lambda left, right: trace(rows, 0, curvature_weight, left, right), 56, 64, 32, -1)
    grid_sign(curvature, 64, 2304, 32, -1)
    # For y >= 72, 6*d(y*S_R)/dy >= 23 - positive mass moment/y.
    positive_mass_moment = sum(row.count*row.curvature_weight_times_six*row.mass2
                               for row in positive_curvature)
    assert 23-positive_mass_moment/72 > 0
    einstein_low = ("1.8196793", "1.8196796")
    einstein_high = ("85.98124", "85.98128")
    for bounds, sign in ((einstein_low, -1), (einstein_high, 1)):
        assert sign*curvature(arb(bounds[0])) < 0 < sign*curvature(arb(bounds[1]))

    planck = arb(PLANCK)
    pi = arb.pi()
    scale = (v/planck)**2

    def k(y):
        return y*scale*curvature(y)/(2*pi)

    z_max = 48*scale
    a_plus, a_abs = arb(404)/6, arb(785)/6
    d = 2*pi/a_plus
    assert z_max < arb("2e-7")
    assert arb(23)/6-a_abs*z_max/d > 0
    assert 223-656*z_max/d > 0
    newton = ("422346244.81", "422346244.83")
    assert arb(newton[0])*scale > d
    assert k(arb(newton[0])) < 1 < k(arb(newton[1]))

    # A lower bound valid even when the induced Einstein term is negative.
    global_k_lower_bound = -a_plus**2*z_max/(2*pi*(arb(23)/6))
    assert global_k_lower_bound > arb("-0.00007")

    def point(y):
        sr, s0 = curvature(y), volume(y)
        einstein = v**2*y*sr/(32*pi**2)
        rho = -v**4*y**2*s0/(32*pi**2)
        return {
            "Q_GeV_ticks_1e6": ticks(v*y.sqrt(), "1e6"),
            "Q_over_M_P_ticks_1e-12": ticks((scale*y).sqrt(), "1e-12"),
            "S_R_ticks_1e-10": ticks(sr, "1e-10"),
            "S_0_ticks_1e-10": ticks(s0, "1e-10"),
            "Einstein_prefactor_of_minus_R_GeV2_ticks_1e16": ticks(einstein, "1e16"),
            "K_ind_times_1e12": ticks(k(y), "1e-12"),
            "rho_loop_GeV4_ticks_1e51": ticks(rho, "1e51"),
            "C_loop_ticks_1e-24": ticks(8*pi*rho/planck**4, "1e-24"),
            "rho_offset_for_zero_Lambda_GeV4_ticks_1e51": ticks(-rho, "1e51"),
            "trace_by_species_ticks_1e-10": {
                name: [ticks(trace(group, 2, curvature_weight, y)/6, "1e-10"),
                       ticks(trace(group, 3, volume_weight, y), "1e-10")]
                for name, group in groups.items()
            },
        }

    def transition(bounds):
        return {"y_bracket": list(bounds),
                "Q_over_v_ticks_1e-9": ticks(enclosure(bounds).sqrt(), "1e-9"),
                "Q_GeV_ticks_1e9": ticks(v*enclosure(bounds).sqrt(), "1e9")}

    v_zero = enclosure(vacuum)
    charged = arb(12)
    assert arb(einstein_low[1]) < v_zero < charged < arb(einstein_high[0])
    assert k(charged) < 0 < volume(charged)
    required_rho = arb("1e-122")*planck**4/(8*pi)
    return {
        "evidence": "Conditional written proof with directed Arb intervals",
        "gauge_anchor": ANCHOR,
        "charged_response_anchor": AVERAGE,
        "root_center_decimal": ROOT,
        "u": 1,
        "M_P_GeV": PLANCK,
        "matched_unit_GeV_ticks_1e-2": gauge["matched_unit_GeV_ticks_1e-2"],
        "locking_scale_GeV_ticks_1e-2": gauge["locking_scale_GeV_ticks_1e-2"],
        "equal_high_couplings_ticks_1e-15": ticks(2*low, "1e-15"),
        "Einstein_low_zero": transition(einstein_low),
        "vacuum_zero": transition(vacuum),
        "Einstein_high_zero": transition(einstein_high),
        "observed_Newton_positive_cutoff_pure_induction": point(enclosure(newton)),
        "observed_Newton_y_bracket": newton,
        "cutoff_equal_to_observed_M_P": point(1/scale),
        "cutoff_equal_to_maximum_charged_mass": point(charged),
        "cutoff_equal_to_maximum_mass": point(arb(48)),
        "cutoff_response_at_vacuum_zero_ticks_1e-8": {
            "exp": ticks(kernel(charged/v_zero, 0), "1e-8"),
            "E1": ticks(kernel(charged/v_zero, 1), "1e-8"),
        },
        "observed_positive_density_GeV4_ticks_1e-50_at_Lambda_G_1e-122":
            ticks(required_rho, "1e-50"),
        "origin_subtraction_offset_GeV4_ticks_1e51": ticks(-19*v**4, "1e51"),
        "global_K_ind_lower_bound_ticks_1e-9": ticks(global_k_lower_bound, "1e-9"),
        "original_unification_questions_solved": 0,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="offline inputs at <commit>/<research-relative path>")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    print(json.dumps(certify(*(load(key, args.pins) for key in PINS)), indent=2))


if __name__ == "__main__":
    main()
