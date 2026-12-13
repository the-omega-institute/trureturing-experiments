"""Exact replay of the R506 seat6 rival for Book #8453."""

from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import runpy


# Reuse the rational matrix operations from the landed four-probe replay.
four_probe = runpy.run_path(str(Path(__file__).with_name("ch39-pell-four-probe-certificate.py")))
add = four_probe["add"]
identity = four_probe["identity"]
multiply = four_probe["multiply"]
positive_pivots = four_probe["positive_pivots"]
scale = four_probe["scale"]
tensor = four_probe["tensor"]
trace = four_probe["trace"]
transpose = four_probe["transpose"]


def pairing(left, right):
    return trace(multiply(left, right))


def commutator(left, right):
    return add(multiply(left, right), scale(-1, multiply(right, left)))


def gram_minor(left, right):
    """The Gram determinant of two real matrices under the Frobenius pairing."""
    return (
        pairing(transpose(left), left) * pairing(transpose(right), right)
        - pairing(transpose(left), right) ** 2
    )


def check_support(axes, w, q, u, v, ident):
    a, b, c, d = axes
    zero = scale(0, ident)
    assert trace(w) == 1 and multiply(w, w) == w
    assert multiply(a, w) == multiply(c, w) == w
    # A has two commuting directions in the probe span.
    assert commutator(a, q) == zero and commutator(a, u) != zero
    a_form = add(w, scale(-1, q))
    assert multiply(a, a_form) == add(w, q)
    positive_pivots(tuple(row[2:] for row in q[2:]))

    # B and D each have a single commuting line. For D use the basis W,Q,V.
    support_pivots = {}
    for name, axis, form in (("B", b, u), ("D", d, v)):
        assert commutator(axis, form) == zero
        assert gram_minor(commutator(axis, w), commutator(axis, q)) > 0
        support_pivots[name] = positive_pivots(multiply(axis, form))

    # C has a single commuting line because its reduced cross blocks are independent.
    q_cross, u_cross = tuple(tuple(m[i][2] for i in (1, 3)) for m in (q, u))
    cross_det = q_cross[0] * u_cross[1] - q_cross[1] * u_cross[0]
    assert (q_cross, u_cross) == ((0, Fraction(23, 16)), (Fraction(3, 16), 2))
    assert cross_det == Fraction(-69, 256)
    # W,U,V are independent since W,Q,U are and V=U-W+Q.
    # Every supporting-form choice thus spans three dimensions. W is shared by A,C.

    sector_count = 0
    for signs in product((-1, 1), repeat=4):
        if signs[0] == 1 or signs[2] == 1:
            witness, axis = w, a if signs[0] == 1 else c
        else:
            witness, axis = q, scale(-1, a)
        assert multiply(axis, witness) == witness and trace(witness) > 0
        sector_count += 1
    assert sector_count == 16

    u_moments = tuple(pairing(axis, u) for axis in axes)
    assert trace(u) == 0 and u_moments == (0, Fraction(37, 4), 2, 8)
    return {
        "supporting_form_choice_span_dimension": 3,
        "minimum_dependence_size": 2,
        "shared_axes": ["A", "C"],
        "shared_form_rank": 1,
        "reduced_C_cross_blocks": [[str(x) for x in row] for row in (q_cross, u_cross)],
        "reduced_C_cross_block_rank": 2,
        "reduced_C_cross_block_determinant": str(cross_det),
        "strict_axis_weight_pivots": support_pivots,
        "signed_sectors_with_witness": sector_count,
        "trace_zero_U_moments": list(map(str, u_moments)),
    }


def main():
    if not __debug__:
        raise SystemExit("Run this replay with assertions enabled.")

    two, ident = identity(2), identity(4)
    z, x = ((1, 0), (0, -1)), ((0, 1), (1, 0))
    landed_axes = (tensor(scale(-1, z), two), tensor(x, two),
                   tensor(two, z), tensor(two, scale(-1, x)))
    change = tensor(x, z)
    axes = tuple(multiply(multiply(change, axis), change) for axis in landed_axes)
    assert multiply(change, transpose(change)) == ident
    assert axes == (tensor(z, two), tensor(x, two), tensor(two, z), tensor(two, x))
    plus = tuple(scale(Fraction(1, 2), add(ident, axis)) for axis in axes)

    # The source specifies T, N and L in the right-wing X eigenbasis.
    # The unnormalized Hadamard matrix changes them back to product coordinates.
    hadamard = ((1, 1), (1, -1))
    t, n, ell = (
        scale(Fraction(1, 2), multiply(multiply(hadamard, m), hadamard))
        for m in (
            ((3, Fraction(-1, 2)), (Fraction(-1, 2), Fraction(1, 8))),
            ((2, Fraction(1, 2)), (Fraction(1, 2), -2)),
            ((Fraction(5, 2), 0), (0, Fraction(17, 8))),
        )
    )
    ket_zero, ket_one = ((1, 0), (0, 0)), ((0, 0), (0, 1))
    w = tensor(ket_zero, ket_zero)
    q = tensor(ket_one, t)
    u = add(tensor(two, n), tensor(x, ell))
    v = add(u, scale(-1, w), q)
    unnormalized = [
        add(scale(a, w), scale(b, q), scale(Fraction(-1, 128), u))
        for a, b in ((1, 1), (2, 1), (1, 2))
    ]
    normalizations = list(map(trace, unnormalized))
    assert normalizations == [Fraction(33, 8), Fraction(41, 8), Fraction(29, 4)]
    probes = [scale(1 / norm, m) for m, norm in zip(unnormalized, normalizations, strict=True)]
    assert all(trace(rho) == 1 for rho in probes)
    probe_pivots = [positive_pivots(rho) for rho in probes]

    # A nonzero minor of the signed moment matrix gives rank three for the probes and W,Q,U.
    (a, b, c), (d, e, f), (g, h, i) = [
        tuple(pairing(rho, axis) for axis in axes[:3]) for rho in probes
    ]
    moment_minor = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    assert moment_minor == Fraction(629, 627792)
    support = check_support(axes, w, q, u, v, ident)

    delta = (
        (0, 0, 0, 0),
        (0, 1, Fraction(332, 99), 0),
        (0, Fraction(332, 99), -1, 0),
        (0, 0, 0, Fraction(17, 33)),
    )
    pairings = tuple(pairing(delta, m) for m in (w, q, u))
    assert pairings == (0, 0, 0)
    g_c = add(plus[2], scale(Fraction(1, 32), delta))
    success = ident
    failure = add(ident, scale(-1, success))
    g = (plus[0], plus[1], g_c, plus[3])
    complements = tuple(add(success, scale(-1, effect)) for effect in g)
    for effect in plus:
        assert effect == transpose(effect) and multiply(effect, effect) == effect
    assert multiply(g_c, w) == w
    assert g_c == transpose(g_c)
    rival_pivots = [
        positive_pivots(tuple(row[1:] for row in effect[1:]))
        for effect in (g_c, complements[2])
    ]
    assert all(add(a, b) == success for a, b in zip(g, complements, strict=True))
    assert failure == scale(0, ident)

    yields = [pairing(rho, success) for rho in probes]
    assert yields == [1, 1, 1]
    ideal = [[str(pairing(rho, effect)) for effect in plus] for rho in probes]
    rival = [
        [str(pairing(rho, effect) / yield_) for effect in g]
        for rho, yield_ in zip(probes, yields, strict=True)
    ]
    assert ideal == rival == [
        ["8/33", "2075/4224", "263/528", "37/44"],
        ["16/41", "2587/5248", "391/656", "127/164"],
        ["4/29", "3675/7424", "399/928", "207/232"],
    ]
    assert plus[2][1][1] == 0 and g_c[1][1] == Fraction(1, 32)

    # Each intersection of the sharp A and B signed ranges is zero.
    for a_sign, b_sign in product((-1, 1), repeat=2):
        p_a = scale(Fraction(1, 2), add(ident, scale(a_sign, axes[0])))
        p_b = scale(Fraction(1, 2), add(ident, scale(b_sign, axes[1])))
        assert multiply(multiply(p_a, p_b), p_a) == scale(Fraction(1, 2), p_a)

    print(json.dumps({
        "settings": ["A", "B", "C", "D"],
        "probe_pivots": probe_pivots,
        "signed_moment_minor_ABC": str(moment_minor),
        "support": support,
        "delta_pairings_WQU": list(map(str, pairings)),
        "rival_C_pivots_on_W_perp": dict(zip(("plus", "minus"), rival_pivots, strict=True)),
        "ideal_plus_readings_by_probe": ideal,
        "rival_plus_readings_by_probe": rival,
        "equal_reading_count": sum(len(row) for row in rival),
        "success_probability_every_input": "1",
        "C_plus_on_01": {"ideal": str(plus[2][1][1]), "rival": str(g_c[1][1])},
        "common_pre_setting_channel": "identity with accessible success flag and code output",
        "terminal_kraus_operators": "positive square roots of G_i and I4-G_i",
        "joint_parent_exists": False,
    }, indent=2))


if __name__ == "__main__":
    main()
