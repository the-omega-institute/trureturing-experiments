"""Exact replay of the flavor stabilizer, anomaly tensors and light operators."""

import hashlib
import json
import runpy
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path


HERE = Path(__file__).resolve().parent
EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension"
OLD = "ch39-native-three-mode-light-flavor-anomaly"
SOURCES = {
    EXTENSION + ".md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    EXTENSION + ".py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    OLD + ".md": "40d2bc2adc0eca8454b4c58acff70bc526e626be850bdcd35d631e310b73170b",
    OLD + ".py": "d481fc7b8e7b2856f2c8c25a34cb9faad25db66fc5772cca0c568c9240c468be",
    "ch39-remnant-baryon-operator-bound.md":
        "60e3312fa10ec393d68990db540f9514d8adbfea914b99fec12e45d53facd1ed",
    "ch39-three-family-flux-proton-remnant-mass-obstruction.md":
        "9a666d3e1b655105b3edf1cdd48fd3d464634f2b8d84a7db5e70a56a8af74571",
}
WEIGHTS = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (-1, -1, -1, -1))
X = WEIGHTS[2]
ZERO = (0, 0, 0, 0)
INDICES = tuple(range(len(X)))
SYMMETRIC_PAIRS = tuple(combinations_with_replacement(INDICES, 2))
SYMMETRIC_TRIPLES = tuple(combinations_with_replacement(INDICES, 3))
SCALAR_COLUMNS = ("C2X", "W2X", "q2X", "qX2", "X3", "gravX")


def scale(k, weight):
    return tuple(k * x for x in weight)


def wedge_index(flux):
    a, b, c, d, e, f = flux
    return a * f - b * e + c * d


def geometry():
    u = (1, 0, 0, 0, 0, 0)
    v = (0, 1, -1, 1, -1, 3)
    w = scale(-1, tuple(a + b for a, b in zip(u, v)))
    fluxes = (u, v, w, u, scale(-1, u))
    assert tuple(map(sum, zip(*fluxes))) == (0,) * 6
    assert tuple(map(wedge_index, fluxes)) == (0, 0, 3, 0, 0)
    assert tuple(map(wedge_index, (scale(-1, f) for f in fluxes))) == (0, 0, 3, 0, 0)
    coincident_curvature = [
        (i, j) for i, j in combinations(range(5), 2) if fluxes[i] == fluxes[j]
    ]
    assert coincident_curvature == [(0, 3)]
    kappa = (Fraction(1, 6), Fraction(1, 3))
    assert min(n for n in range(1, 7) if all((n * a) % 1 == 0 for a in kappa)) == 6
    assert kappa[0] % 1 != 0
    x, y = Fraction(1, 3), Fraction(1, 6)
    center_l = tuple(
        tuple((s * a + b) % 1 for a, b in zip((x + kappa[0], y + kappa[1]),
                                             (-3 * (x - y), 3 * (x - y))))
        for s in (1, -1)
    )
    assert center_l == ((0, 0), (0, 0))
    assert tuple(map(sum, zip(*WEIGHTS))) == ZERO
    assert scale(-12, w) == (12, 12, -12, 12, -12, 36)
    return {
        "fluxes": fluxes, "indices": list(map(wedge_index, fluxes)), "weights": WEIGHTS,
        "equal_curvature_lines_1_based": [[1, 4]], "distinguishing_flat_order": 6,
        "parallel_block_sizes": [1] * 5, "light_character": X,
        "c1_Det_for_weak_cancellation": scale(12, w),
    }


def row(name, sm, weight, count=1):
    color, weak, q, color_sign = sm[name]
    return color, weak, q, color_sign, weight, count


def anomaly_tensors(rows):
    linear = {"C2F": [0] * 4, "W2F": [0] * 4, "q2F": [0] * 4, "gravF": [0] * 4}
    quadratic = [0] * len(SYMMETRIC_PAIRS)
    cubic = [0] * len(SYMMETRIC_TRIPLES)
    pure_sm = [0] * 5
    doublets = 0
    for color, weak, q, color_sign, weight, count in rows:
        mult = count * color * weak
        coefficients = (count * weak * (color == 3), count * color * (weak == 2),
                        mult * q**2, mult)
        for entries, coefficient in zip(linear.values(), coefficients):
            for i in INDICES:
                entries[i] += coefficient * weight[i]
        for pos, (i, j) in enumerate(SYMMETRIC_PAIRS):
            quadratic[pos] += mult * q * weight[i] * weight[j]
        for pos, (i, j, k) in enumerate(SYMMETRIC_TRIPLES):
            cubic[pos] += mult * weight[i] * weight[j] * weight[k]
        sm_terms = (weak * color_sign, weak * q * (color == 3),
                    color * q * (weak == 2), color * weak * q**3, color * weak * q)
        for i, term in enumerate(sm_terms):
            pure_sm[i] += count * term
        doublets += count * color * (weak == 2)
    return {**linear, "qFF": quadratic, "FFF": cubic, "pure_SM": pure_sm,
            "weak_doublets": doublets}


def trace_scalar(rows):
    tensor = anomaly_tensors(rows)
    pair = SYMMETRIC_PAIRS.index((2, 2))
    triple = SYMMETRIC_TRIPLES.index((2, 2, 2))
    return (tensor["C2F"][2], tensor["W2F"][2], tensor["q2F"][2],
            tensor["qFF"][pair], tensor["FFF"][triple], tensor["gravF"][2])


def field_rows(uv, sterile, weights):
    fields = uv["WEYL"] if sterile else uv["WEYL"][:-1]
    signs = uv["flavor_signs"](1, 1)
    return [row(name, uv["SM"], scale(signs[name], weight), count)
            for name in fields for weight, count in weights]


def vectorlike_checks():
    light_pairs = []
    mixed_kinetic = []
    for weight in WEIGHTS[3:]:
        pair = ((1, 2, -3, 0, weight, 1), (1, 2, 3, 0, scale(-1, weight), 1))
        tensor = anomaly_tensors(pair)
        assert tensor.pop("weak_doublets") == 2
        assert all(not any(entries) for entries in tensor.values())
        for i in INDICES:
            mixed_kinetic.append(sum(c * w * q * f[i] * n for c, w, q, _, f, n in pair))
        light_pairs.extend(pair)
    summed = tuple(a + b for a, b in zip(mixed_kinetic[:4], mixed_kinetic[4:]))
    assert summed == (12, 12, 12, 0)
    return light_pairs, summed


def finite_and_operators(uv, old, sterile):
    fields = uv["WEYL"] if sterile else uv["WEYL"][:-1]
    # Integral lift: 3B + L_1 + L_2 - 11 L_3, with all three N^c.
    lift = []
    for lepton in (1, 1, -11):
        signs = uv["flavor_signs"](1, lepton)
        lift.extend(row(name, uv["SM"], scale(signs[name], X)) for name in uv["WEYL"])
        assert all((signs[name] - uv["flavor_signs"](1, 1)[name]) % 12 == 0
                   for name in uv["WEYL"])
    lifted = anomaly_tensors(lift)
    assert lifted.pop("weak_doublets") == 12
    assert all(not any(entries) for entries in lifted.values())

    weak_orders = [n for n in range(1, 13) if 12 % n == 0]
    dim6_forbidden = [n for n in weak_orders if 4 % n]
    cubic = sum(uv["SM"][name][0] * uv["SM"][name][1] *
                uv["flavor_signs"](1, 1)[name] ** 3 for name in fields) * 3
    k3_index = 2 * cubic
    # On the order-three spin lens space eta(+1)=-1/9 and eta(-1)=1/9.
    lens_eta = Fraction(-cubic, 9)
    finite_orders = [n for n in weak_orders
                     if (n % 3 != 0 or lens_eta % 1 == 0) and k3_index % n == 0]
    assert finite_orders == (weak_orders if sterile else [1, 2])
    assert dim6_forbidden == [3, 6, 12]
    # Pull back the three missing sterile characters to charges -3 on Z_18.
    # The Spin × Z_n linear and cubic indicators are independent congruences.
    lifts = {}
    for n in (9, 18):
        linear = (2 * 3 * (-3)) % n
        cubic_indicator = ((n**2 + 3*n + 2) * 3 * (-3)**3) % (6*n)
        assert (linear, cubic_indicator) == (0, 0)
        lifts[n] = {"image_order": n // 3, "linear": linear, "cubic": cubic_indicator}

    # For B=-1,L=+3 at dimension nine there are three antiquarks and
    # three leptons. Hypercharge zero forces an odd dotted-spinor count.
    triples = [(a, b, 3 - a - b) for a in range(4) for b in range(4 - a)]
    neutral = [(a, b, c, r, s, t) for (a, b, c), (r, s, t) in product(triples, repeat=2)
               if (sterile or not t) and a + 2*b + r + 2*s == 2]
    assert all((a + s + t) % 2 == 1 for a, b, c, r, s, t in neutral)
    coefficients = old["operator_checks"](uv)
    assert coefficients == {"6": 4, "9": -1, "10": 1, "11": 8, "16": 16}
    return {
        "weak_test_orders": weak_orders, "forbid_dim6_after_weak_test": dim6_forbidden,
        "anomaly_free_spin_G6_split_image_orders": finite_orders,
        "sterile_difference_on_finite_lifts": lifts,
        "anomaly_free_image_orders_with_some_lift": weak_orders if sterile else [1, 2, 3, 6],
        "K3_phase_numerator": k3_index, "lens_Z3_reduced_eta": str(lens_eta),
        "neutral_dim9_wrong_chirality_compositions": len(neutral),
        "lowest_dim_by_weak_test_order": {n: 10 if n == 12 else 9 if n in (3, 6) else 6
                                          for n in weak_orders},
        "Grassmann_coefficients": coefficients,
    }


def minimal_singlet_completion(sterile, uv, pairs):
    # One extra weak pair fixes its sum to -12. Its q^2X has the same
    # sign as the light anomaly, so neutral singlets alone cannot suffice.
    # If exactly one charged singlet pair has q=±6k, its sum is 12/k^2.
    ks = [k for k in range(1, 4) if 12 % k**2 == 0]
    assert ks == [1, 2] and 12 // 2**2 % 2 == 1
    # qXX requires d_singlet=k*d_doublet. At k=2 an even difference
    # cannot accompany the odd singlet sum. Thus k=1.
    s = 6 if sterile else 1
    doublet_x = (-6 + s, -6 - s)
    charged_x = (6 + s, 6 - s)
    charged = [(1, weak, q, 0, scale(charge, X), 1)
               for weak, hypercharge, charges in ((2, 3, doublet_x), (1, 6, charged_x))
               for q, charge in zip((hypercharge, -hypercharge), charges)]
    light = field_rows(uv, sterile, ((X, 3),))
    bare = trace_scalar(light + pairs + charged[:2])
    assert bare[1:3] == (0, -432)
    remaining = trace_scalar(light + pairs + charged)
    assert remaining == (0, 0, 0, 0, -432 - 36*s**2 + (0 if sterile else 3),
                         -12 if sterile else -9)
    cube, total = -remaining[-2], -remaining[-1]
    if sterile:
        assert total != 0 and total**3 == cube
    else:
        # One or two charges with sum 9 have cube sum divisible by 9.
        assert total == 9 and (429 % 9, 36 % 9, cube % 9) == (6, 0, 6)
    singlets = (12,) if sterile else (-13, 11, 11)
    added = [(1, 1, 0, 0, scale(charge, X), 1) for charge in singlets]
    finished = anomaly_tensors(light + pairs + charged + added)
    assert finished.pop("weak_doublets") == 18
    assert all(not any(entries) for entries in finished.values())
    return {"doublet_X_for_q_3_minus_3": doublet_x,
            "charged_singlet_X_for_q_6_minus_6": charged_x,
            "required_neutral_X_moments": [total, cube],
            "minimal_neutral_singlets_for_one_charged_pair": singlets}


def main():
    if not __debug__:
        raise SystemExit("Run without -O so assertions are evaluated.")
    for name, digest in SOURCES.items():
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    old = runpy.run_path(str(HERE / (OLD + ".py")))
    uv = old["load_certificate"](old["UV"], old["SOURCES"][old["UV"]])
    pairs, qf = vectorlike_checks()
    results = {}
    for sterile in (False, True):
        label = "SM16" if sterile else "SM15"
        rows = field_rows(uv, sterile, ((X, 3),))
        tensor = anomaly_tensors(rows)
        cubic = 0 if sterile else 3
        assert tensor == {
            "C2F": [0] * 4, "W2F": [0, 0, 12, 0], "q2F": [0, 0, -216, 0],
            "gravF": [0, 0, cubic, 0], "qFF": [0] * 10,
            "FFF": [cubic * X[i] * X[j] * X[k] for i, j, k in SYMMETRIC_TRIPLES],
            "pure_SM": [0] * 5, "weak_doublets": 12,
        }
        assert anomaly_tensors(rows + pairs) == {**tensor, "weak_doublets": 16}
        parent = anomaly_tensors(field_rows(uv, sterile, tuple((f, 1) for f in WEIGHTS)))
        assert parent.pop("weak_doublets") == 20
        parent_cubic = [
            (not sterile) * sum(f[i] * f[j] * f[k] for f in WEIGHTS)
            for i, j, k in SYMMETRIC_TRIPLES
        ]
        assert parent.pop("FFF") == parent_cubic
        assert all(not any(entries) for entries in parent.values())
        results[label] = {
            "tensors": tensor, "UV_FFF_in_fundamental_units": int(not sterile),
            "UV_Cartan_cubic": parent_cubic,
            "finite_and_baryon": finite_and_operators(uv, old, sterile),
            "minimal_cancellation": minimal_singlet_completion(sterile, uv, pairs),
        }
    print(json.dumps({"geometry": geometry(), "scalar_columns": SCALAR_COLUMNS,
                      "qF_kinetic_trace_two_light_Dirac_pairs": qf, "spectra": results,
                      "sha256": SOURCES}, ensure_ascii=False, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
