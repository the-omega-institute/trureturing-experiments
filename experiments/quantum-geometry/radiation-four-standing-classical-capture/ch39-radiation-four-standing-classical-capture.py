"""Check the actual outward four-standing angular equations across three radii."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

import mpmath as mp

CUBIC_SHA = "735c1b3cf80fe55112656006d35f0ffdfad3d3635729aea290970a014fa946bc"
DISCOUNT = 10**6


def angular_rows(family, h, chart, x):
    """Evaluate the scaled symbol and its fixed-angular derivatives."""
    c_time = chart[0]**2
    conformal = c_time*(1-(DISCOUNT+1)*h/c_time)**(mp.mpf(1)/(DISCOUNT+1))
    from_critical = c_time-conformal
    clock_factor = (c_time/conformal)**DISCOUNT
    energy = family(from_critical)
    scaled = {powers: coefficient*clock_factor*x**(powers[0]+mp.mpf(sum(powers[1:]))/2-3)
              for powers, coefficient in energy.items()}
    return scaled


def angular_evaluation(symbol, point, evaluate, derivative):
    value = evaluate(symbol, point)
    dx = evaluate({powers: coefficient*(powers[0]+mp.mpf(sum(powers[1:]))/2-3)
                   for powers, coefficient in symbol.items()}, point)
    derivatives = mp.matrix([evaluate(derivative(symbol, i), point) for i in range(1, 8)])
    return value, dx, derivatives


def evaluate_sample(family, chart, frozen, evaluate, h, x, y, normal):
    step = h*mp.mpf("1e-22")
    base = angular_rows(family, h, chart, x)
    left = angular_rows(family, h-step, chart, x)
    right = angular_rows(family, h+step, chart, x)
    h_row = {powers: h*(right[powers]-left[powers])/(2*step) for powers in base}
    derivative = frozen["derivative"]
    point = [1, y, *normal]
    axial = [1, y, *([0]*6)]
    f, vf_v, gradient = angular_evaluation(base, point, evaluate, derivative)
    f0, vf0_v, gradient0 = angular_evaluation(base, axial, evaluate, derivative)
    # h_row holds x fixed. Changing to fixed v subtracts v∂_v.
    hf_h = evaluate(h_row, point)-vf_v
    hf0_h = evaluate(h_row, axial)-vf0_v
    fy, fZ = gradient[0], gradient[1:]
    j = f0-f
    delta = 1/(h*x**mp.mpf("1.5"))
    v_velocity_ratio = fy-delta
    y_velocity = -3*f-vf_v+(mp.matrix(normal).T*fZ)[0]/2
    fast_direction = mp.sqrt(x)*frozen["symplectic"](3)*fZ
    z_velocity = fast_direction-fy*mp.matrix(normal)/2
    assert abs((fZ.T*fast_direction)[0]) < mp.mpf("1e-70")

    exact_derivative = (-delta*hf_h + v_velocity_ratio*vf_v
                        + y_velocity*fy + (fZ.T*z_velocity)[0])
    # x^-9/2 A_t = -δ h*d_h f|x.
    f_identity = exact_derivative+3*fy*f+delta*evaluate(h_row, point)
    assert abs(f_identity) < mp.mpf("1e-70")
    j_derivative = (-delta*(hf0_h-hf_h) + v_velocity_ratio*(vf0_v-vf_v)
                    + (gradient0[0]-fy)*y_velocity - (fZ.T*z_velocity)[0])
    drift = -evaluate(h_row, point)*(h*x)**3
    return abs(j_derivative+fy*j), drift, v_velocity_ratio


def run_samples(family, chart, frozen, evaluate, a):
    a0 = family(0)
    cubic = a0[(3,)+(0,)*7]
    step = mp.mpf("1e-25")
    kappa = -(family(step)[(4,)+(0,)*7]-family(-step)[(4,)+(0,)*7])/(2*step)
    assert cubic > 0 and kappa > 0 and a > 0
    ratios = (mp.mpf("0.15"), mp.mpf("0.4"))
    normal_rows = (
        [mp.mpf("0.00001")*n for n in (1, -2, 3, 0, -1, 1)],
        [mp.mpf("0.00001")*n for n in (0, 2, -1, 2, 1, -3)],
    )
    previous = None
    count = 0
    for h in map(mp.mpf, ("1e-27", "1e-30", "1e-33")):
        residual_max = mp.mpf(0)
        drift_min = mp.inf
        for normal, place in product(normal_rows, ("cubic", *ratios)):
            if place == "cubic":
                x = 10**5*h**(-mp.mpf(2)/3)
                v = h*x
            else:
                v = place*cubic/kappa
                x = v/h
            assert 0 < v < cubic/(2*kappa)
            y = -mp.sqrt((cubic-kappa*v)/a)
            action_error, drift, speed = evaluate_sample(
                family, chart, frozen, evaluate, h, x, y, normal
            )
            residual_max = max(residual_max, action_error)
            assert speed > 0
            if place != "cubic":
                assert drift > 0
                drift_min = min(drift_min, drift/v**4)
            count += 1
        if previous is not None:
            assert residual_max < previous/3
        previous = residual_max
        print("h", mp.nstr(h), "max transverse-action remainder", mp.nstr(residual_max, 10),
              "min slab drift / v^4", mp.nstr(drift_min, 10))
    print(count, "actual full-symbol angular and outward drift checks")


def main():
    mp.mp.dps = 85
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    names = {
        "cubic-scale": "radiation-four-standing-cubic-scale",
        "incoming": "radiation-four-standing-incoming-loss",
        "frozen": "radiation-four-standing-frozen-channels",
        "threshold": "radiation-four-standing-threshold",
        "two": "radiation-two-standing-drift",
    }
    for key, name in names.items():
        parser.add_argument("--"+key, type=Path, default=sibling/name/f"ch39-{name}.py")
    parser.add_argument("--root-seed", type=Path,
                        default=sibling/names["threshold"]/"root-seed.json")
    args = parser.parse_args()
    assert sha256(args.cubic_scale.read_bytes()).hexdigest() == CUBIC_SHA
    cubic_scale = run_path(str(args.cubic_scale))
    load = cubic_scale["pinned_source"]
    incoming = load(args.incoming, cubic_scale["INCOMING_SHA"])
    frozen = load(args.frozen, incoming["FROZEN_SHA"])
    threshold = load(args.threshold, frozen["THRESHOLD_SHA"])
    two = load(args.two, threshold["PINS"]["two"][1])
    root_bytes = args.root_seed.read_bytes()
    assert sha256(root_bytes).hexdigest() == frozen["ROOT_SHA"]
    root = list(map(mp.mpf, loads(root_bytes)["center"]))
    cubic, quartic = threshold["tables"](two["FourierPolynomial"], two["interpolate"])
    a, family = incoming["physical_family"](frozen, cubic, quartic, root)
    run_samples(family, root, frozen, cubic_scale["evaluate"], a)


if __name__ == "__main__":
    main()
