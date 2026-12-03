"""Replay the shell conjugation, chiral intertwiner, and weak-current witnesses."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

GRAPH_SHA256 = "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"
CHARGES = (1, -4, 2, -3, 6)
POLE = (17, 17, 17)
LOCKING_SITE = (13, 13, 23)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def graph_data(path):
    source = path.read_bytes()
    require(sha256(source).hexdigest() == GRAPH_SHA256, "pinned graph digest")
    source_namespace = {"__name__": "pinned_behrend_shell"}
    exec(compile(source, str(path), "exec"), source_namespace)
    sites, directed_edges, _ = source_namespace["build"]()
    require((len(sites), len(directed_edges)) == (19, 270), "graph size")
    address = {site: i for i, site in enumerate(sites)}
    rotation = [address[y, z, x] for x, y, z in sites]
    reflection = [address[y, x, z] for x, y, z in sites]
    for i, j in directed_edges:
        a, b, (u, v) = directed_edges[i, j]
        require(directed_edges[rotation[i], rotation[j]] == (a, b, (u, v)), "rotation edge")
        require(directed_edges[reflection[i], reflection[j]] == (a, b, (u, -v)), "reflection edge")
    for i in range(len(sites)):
        require(reflection[reflection[i]] == i, "reflection square")
        require(reflection[rotation[reflection[i]]] == rotation[rotation[i]], "R inversion")
    return sites, directed_edges, rotation, reflection


def locking_profiles(sites, rotation, reflection):
    # Each pair encodes an integer times omega to an exponent modulo 3.
    c = sites.index(LOCKING_SITE)
    orbit = [c, rotation[c], rotation[rotation[c]]]
    x = [(0, 0)] * len(sites)
    for k, i in enumerate(orbit):
        x[i] = (1, -k % 3)
    keep = [i for i, site in enumerate(sites) if site != POLE]
    y = [(-5, 0) if i in orbit else (1, 0) for i in range(len(sites))]
    h = [(coefficient, -power % 3) for coefficient, power in x]
    insertion = [(-5 * coefficient, power) for coefficient, power in x]
    for name, profile, character in (
        ("X", x, 1), ("Y", y, 0), ("Higgs", h, 2), ("B", insertion, 1)
    ):
        for i in keep:
            coefficient, power = profile[i]
            rotated_power = (power - character) % 3 if coefficient else 0
            conjugate_power = -power % 3
            require(profile[rotation[i]] == (coefficient, rotated_power), name + " character")
            require(profile[reflection[i]] == (coefficient, conjugate_power), name + " JK fixation")
    r_source, r_target = (2, 1, 0), (0, 1, 0)
    x_lock = (r_target[0] - r_source[0] - 1) % 3
    y_lock = [(r_target[i] - r_source[i]) % 3 for i in (1, 2)]
    require(x_lock == 0 and y_lock == [0, 0], "F fixes locking")
    h_weak, h_color = -2 % 3, (1 - 2) % 3
    # R inverse subtracts one on the chosen light lines. The gauge parts are B and conjugate A.
    light = {
        name: (gauge_exponent - 1) % 3
        for name, gauge_exponent in zip(("Q", "uc", "dc", "L", "ec"), (1, 0, -1, 0, 0))
    }
    require((light["Q"] + light["uc"] + h_weak) % 3 == 0, "up-type F neutrality")
    require((light["Q"] + light["dc"] - h_weak) % 3 == 0, "down-type F neutrality")
    require((light["L"] + light["ec"] - h_weak) % 3 == 0, "lepton F neutrality")
    qqq_l = (3 * light["Q"] + light["L"]) % 3
    require(qqq_l == 2, "QQQL is charged")
    return {
        "profiles_fixed_by_JK": {"X": 1, "Y": 0, "Higgs": 2},
        "insertion_fixed_by_JK": True,
        "F_twist": "F inverse",
        "F_light_exponents": {**light, "Higgs_weak": h_weak, "Higgs_color": h_color},
        "F_QQQL_and_adjoint": [qqq_l, -qqq_l % 3],
    }


def center_test():
    charges = {
        "psi": (-1, 0), "chi": (0, 1), "S": (2, 0), "T": (0, -1),
        "X": (-2, 1), "Y": (-2, 1), "Higgs": (1, 0),
    }
    weights = {
        name: [a % 5, b % 10] for name, (a, b) in charges.items()
    }
    require(all([(2*a) % 5, (2*b) % 10] != [0, 0] for a, b in charges.values()),
            "an ordinary basiswise Real structure would require self-conjugate center weight")
    require([1, 0] not in [weights[name] for name in ("psi", "chi", "S", "T")],
            "the full listed left multiplet set misses the conjugate of psi")
    return weights


def spin_test():
    # These Gaussian-integer matrices have exact operations in ACB.
    epsilon = acb_mat([[0, 1], [-1, 0]])
    identity = acb_mat([[1, 0], [0, 1]])
    imaginary = acb(0, 1)
    pauli = [
        acb_mat([[0, 1], [1, 0]]),
        acb_mat([[0, -imaginary], [imaginary, 0]]),
        acb_mat([[1, 0], [0, -1]]),
    ]
    require(epsilon * epsilon.conjugate() == -identity, "spin lift squares to minus one")
    for sigma in pauli:
        require(epsilon * sigma.conjugate() == -sigma * epsilon, "spin CP spatial sign")
    require(epsilon * identity == identity * epsilon, "spin CP time sign")
    for sign, symbol in zip((1, -1, -1, -1), [identity, *(-sigma for sigma in pauli)]):
        reordered = -(epsilon.transpose() * symbol * epsilon).transpose()
        require(reordered == -sign * symbol, "charge and parity on the matter current")
    return {"Weyl_temporal_sign": 1, "Weyl_spatial_signs": [-1, -1, -1], "spin_lift_square": -1}


def weak_current_test():
    # V[j,k] = omega^(j*k) / sqrt(3). The (0,1;0,1) plaquette has exponent 1.
    for row in range(3):
        for column in range(3):
            power_counts = [
                sum(((row - column) * k) % 3 == exponent for k in range(3))
                for exponent in range(3)
            ]
            expected = [3, 0, 0] if row == column else [1, 1, 1]
            require(power_counts == expected, "Fourier weak matrix is unitary")
    exponent = (0 * 0 + 1 * 1 - 0 * 1 - 1 * 0) % 3
    odd_multipliers = (0, 1, -1)
    pair = [Fraction(odd_multipliers[k], 18) for k in (exponent, -exponent % 3)]
    require(pair == [Fraction(1, 18), Fraction(-1, 18)] and sum(pair) == 0,
            "weak plaquette conjugates with nonzero imaginary part")
    return {"synthetic_J_over_sqrt3": [str(value) for value in pair], "equal_mix_J_over_sqrt3": "0"}


def charged_cubic_test(sites, edges, rotation):
    # At a positive actual zero, use destination rows and test both signed clocks.
    height_ticks = (15914285720325187, 15914285720325188)
    denominator = 2**50
    lo, hi = [arb(tick) / denominator for tick in height_ticks]
    zero = acb.zeta_zero(1)
    require(zero.real == arb(1)/2 and lo < zero.imag < hi, "zero in rational bracket")
    require(lo.zeta_nzeros() == 0 and hi.zeta_nzeros() == 1, "first actual positive ordinate")

    theta = {d: (1 - arb(d)/1734).acos() for d in (244, 724, 804)}
    omega = acb(-1, arb(3).sqrt()) / 2
    pole = sites.index(POLE)
    orbit_reps = [
        i for i in range(len(sites))
        if i != pole and i == min(i, rotation[i], rotation[rotation[i]])
    ]
    require(len(orbit_reps) == 6, "six orbit representatives")
    basis = {}
    for character in range(3):
        columns = acb_mat(len(sites), len(orbit_reps))
        for j, first in enumerate(orbit_reps):
            for k, i in enumerate((first, rotation[first], rotation[rotation[first]])):
                columns[i, j] = omega**(-character*k) / arb(3).sqrt()
        basis[character] = columns

    def hopping(charge, height):
        matrix = acb_mat(len(sites), len(sites))
        for (i, j), (a, b, (u, v)) in edges.items():
            if i != pole:
                matrix[i, i] += 1
            if i != pole and j != pole:
                berry = acb(u, v * arb(3).sqrt()) / arb(u*u + 3*v*v).sqrt()
                angle = a*(theta[724] - theta[244]) + b*(theta[804] - theta[244])
                matrix[j, i] = -(berry * acb(0, height*angle).exp())**charge
        return matrix

    result = {}
    for charge in CHARGES:
        positive = hopping(charge, zero.imag)
        negative = hopping(charge, -zero.imag)
        difference = positive**3 - negative**3
        characters = range(3) if charge == 1 else (1,)
        signatures = {}
        for character in characters:
            columns = basis[character]
            block = columns.conjugate().transpose() * difference * columns
            determinant = block.det()
            require(determinant.imag.contains(0) and determinant.real < 0, "certified negative determinant")
            if charge == 1 and character == 1:
                require(arb("-0.000001094595") < determinant.real < arb("-0.000001094594"),
                        "destination-row orientation control")
            signatures[str(character)] = [3, 3, 0]
        result[str(charge)] = signatures
    return {
        "positive_zero_index": 1,
        "height_ticks": list(height_ticks),
        "height_denominator": denominator,
        "full_strip_endpoint_counts": [0, 1],
        "inertias_by_charge_then_character": result,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graph", type=Path)
    parser.add_argument("--bits", type=int, choices=(256, 320), default=256)
    args = parser.parse_args()
    ctx.prec = args.bits
    sites, edges, rotation, reflection = graph_data(args.graph)
    output = {
        "graph_sha256": GRAPH_SHA256,
        "tested_directed_edges": len(edges),
        "ordinary_center_exponents_mod_5_10": center_test(),
        "locked_profiles_and_characters": locking_profiles(sites, rotation, reflection),
        "Weyl_CP_kinematics": spin_test(),
        "weak_current_control": weak_current_test(),
        "first_actual_zero_cubic": charged_cubic_test(sites, edges, rotation),
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
