"""Directed bounds for the cubic bridge under the original 1 TeV gauge ranges."""
from fractions import Fraction
from hashlib import md5, sha256
from itertools import chain
import json
from struct import Struct
import sys
from types import ModuleType
from urllib.request import Request, urlopen

from flint import acb, acb_mat, arb, ctx

SOURCE_COMMIT = "de55a9686a50625afd4bd8f6bf9575b09f3d7bc6"
SOURCE_URL = (
    "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/"
    f"{SOURCE_COMMIT}/experiments/ch39-omega-research/"
    "standalone/ch39-signed-gauge-physical-all-ordinates"
)
SOURCE_HASHES = {
    "zeros": "aa3a04f88e0d4fe3212be35898480a8f5e8283f8643ec038e92104faaac6546f",
    "replay": "067d7ea025d15ca8307b6987367032dd4fbd1178ebe4b2911a5480d2b7e1e6af",
}
L = (115, -333, 218)
W = (5, 3, -8)
CHARGES = (-4, 6, 1)
G = (("0.467426", "0.467480"), ("0.63808", "0.63814"), ("1.0553", "1.0613"))
MP = 12_208_900_000_000_000_000
BOX_DIGEST = "31d24576fafc1c4c891dd296b34c94d2c987f46520e2a2a616c294eaa1ec9000"

def load_reference():
    for name, digest in SOURCE_HASHES.items():
        url = f"{SOURCE_URL}/{name}.py"
        with urlopen(url, timeout=45) as response:
            data = response.read()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"Source digest mismatch: {url}")
        module = ModuleType(f"_input_box_reference_{name}")
        module.__file__ = url
        if name == "zeros":
            sys.modules["zeros"] = module
        exec(compile(data, url, "exec"), module.__dict__)
    return module


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def hull(low, high):
    return low.union(high)


def setup(base):
    anchor = base.load(base.ANCHOR, None)
    joint = base.load(anchor["JOINT"], None)
    sources = {key: base.load(pin, None) for key, pin in joint["PINS"].items()}
    gauge = joint["Gauge"](sources)
    selector = base.load(anchor["SELECTOR"], None)
    geometry = selector["shell"]()
    terms = [selector["orbit_terms"](geometry, charge) for charge in CHARGES]
    _, quadratic, linear = selector["selector"](dict(zip(CHARGES, terms, strict=True)))
    determinants = [base.KrylovDeterminant(term) for term in terms]
    angles = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    frequencies = tuple(a - angles[0] for a in angles[1:])
    regge = base.load(base.REGGE, None)
    epsilon, _ = regge["verify_response"](sources["chords"])
    return gauge, (selector, terms, quadratic, linear, determinants, frequencies), epsilon


def reference(gauge, inputs, eps):
    gauge.flow.initial[:3] = [1 / g**2 for g in inputs]
    gauge.initial = [gauge.factor * x for x in gauge.flow.initial[:3]]
    gauge_inputs = [y - s for y, s in zip(gauge.initial, gauge.scalar, strict=True)]
    z_constant = (2 - 804 * eps.log()) / 42
    z_rates = [arb(li) / 42 for li in L]
    # W times the pinned vector thresholds is exactly 63 z - 3.
    t_constant = (3 - 63 * z_constant) / 67
    t_rates = [(wi - 63 * dz) / 67 for wi, dz in zip(W, z_rates, strict=True)]

    def log_scale(z_multiple):
        return (t_constant + z_multiple * z_constant
                + dot([dt + z_multiple * dz
                       for dt, dz in zip(t_rates, z_rates, strict=True)], gauge_inputs))

    z = z_constant + dot(z_rates, gauge_inputs)
    time = log_scale(0)
    low = z.exp() / arb(2).sqrt()
    v = 1000 * time.exp()
    product_v_low = 1000 * log_scale(1).exp() / arb(2).sqrt()
    factor = 8 * arb.pi() / (3 * arb(5).sqrt()) * (arb(1000) / MP)**2 * (2 * log_scale(-1)).exp()
    return z, time, low, v, factor, product_v_low


def projected_targets(gauge, time, eps, ball):
    """Integrate the two projected displacements on a verified trajectory tube."""
    flow = gauge.flow
    q = [arb(li) / 804 - arb(wi) / 16 for li, wi in zip(L, W, strict=True)]
    weights = ([ball(li) / 804 for li in L], q)
    gauge_weights = [[dot(w, col) for col in zip(*flow.gauge)] for w in weights]
    yukawa_weights = [[dot(w, col) for col in zip(*flow.yukawa)] for w in weights]
    state = flow.initial
    total = [arb(0), arb(0)]
    covering = [None, None]
    steps = 512
    end = time.upper()
    step = end / steps
    padding = tuple(map(ball, (".02", ".02", ".02", ".02", ".00002", ".00002")))
    for index in range(steps):
        padded = [x + arb(0, pad) for x, pad in zip(state, padding, strict=True)]
        assert all(x > 0 for x in padded)
        rates = flow.jets(padded, 1)[1]
        assert all(abs(step * f) < pad for f, pad in zip(rates, padding, strict=True))
        portion = hull(arb(0), step)
        tube = [x + portion * f for x, f in zip(state, rates, strict=True)]
        assert all(x > 0 for x in tube)
        veloc = [gauge.factor * (dot(g, [1 / x for x in tube[:3]]) + dot(y, tube[3:]))
                 for g, y in zip(gauge_weights, yukawa_weights, strict=True)]
        if not (index + 1) * step < time.lower():
            for k, f in enumerate(veloc):
                here = total[k] + portion * f
                covering[k] = here if covering[k] is None else hull(covering[k], here)
        total = [a + step * f for a, f in zip(total, veloc, strict=True)]
        state = flow.advance(state, step)
    return [-eps.log() - d for d in covering]


def verified_prefix(base):
    blocks = list(base.ordinate_blocks())
    raw = "".join(json.dumps(block, separators=(",", ":")) + "\n" for block in blocks)
    assert sha256(raw.encode()).hexdigest() == BOX_DIGEST
    return blocks


def prefix_boxes(base, blocks):
    for first, rows in blocks:
        for ordinal, (lo, hi) in enumerate(rows, first):
            yield ordinal, base.height_box(lo, hi)


def logs_at(shell, gamma):
    _, _, _, _, determinants, frequencies = shell
    results = []
    for charge, determinant in zip(CHARGES, determinants, strict=True):
        z, w = (acb(0, charge * gamma * freq).exp() for freq in frequencies)
        size = abs(determinant.evaluate(z, w))
        assert size > 0
        results.append(size.log() / 3)
    return results


def inputs_and_heat(base, gauge, eps_at):
    ball, enc = base.ball, base.enclosure
    eps_bottom = eps_at(1 - arb(2) / (4 * 14**2 + 1))
    eps = hull(eps_bottom, gauge.epsilon[1])
    full_box = [hull(ball(lo), ball(hi)) for lo, hi in G]
    g3lo, g3hi = (Fraction(s) for s in G[2])
    targets = [None, None]
    for i in range(8):
        g_lower = g3lo + (g3hi - g3lo) * i / 8
        g_upper = g3lo + (g3hi - g3lo) * (i + 1) / 8
        inputs = [*full_box[:2], hull(ball(g_lower), ball(g_upper))]
        _, time, _, _, _, _ = reference(gauge, inputs, eps)
        bounds = projected_targets(gauge, time, eps, ball)
        targets = [bound if old is None else hull(old, bound)
                   for old, bound in zip(targets, bounds, strict=True)]
    _, time, _, _, _, gv = reference(gauge, full_box, eps)
    assert 0 < time < 30
    low_corner = [ball(G[0][0]), ball(G[1][1]), ball(G[2][0])]
    high_corner = [ball(G[0][1]), ball(G[1][0]), ball(G[2][1])]
    _, _, _, v_low, k_low, _ = reference(gauge, low_corner, eps_bottom)
    _, _, _, v_high, k_high, _ = reference(gauge, high_corner, gauge.epsilon[1])
    assert ball("8.03e13") < v_low < v_high < ball("7.09e15")
    assert ball(MIN_KAPPA) < k_low < k_high < ball("1.715e-4")
    assert gv < ball("5.3e14"), gv
    v = v_high
    # Three positive volume weights per vector, and g5 = g10 = 2*g_low.
    trace = 1506 * (v / MP)**2 + 3 * (72 + 99) * (2 * gv / MP)**2
    induced = arb(404) / 6 * trace / (223 * 2 * arb.pi())
    assert induced < ball("2.5e-5")
    return targets, (v_low, k_low), {
        "targets_ticks_1e-8": [enc(t) for t in targets],
        "v_ticks_GeV": [enc(v_low, 0)[0], enc(v_high, 0)[1]],
        "kappa_ticks_1e-23": [enc(k_low, 23)[0], enc(k_high, 23)[1]],
        "gv_ticks_GeV": enc(gv, 0),
        "induced_upper_bound_ticks_1e-10": enc(induced, 10)[1],
    }


def eigen_bounds(shell, gamma):
    selector, terms, quadratic, linear, _, frequencies = shell
    boxes = []
    for charge, term, determinant in zip(CHARGES, terms, shell[4], strict=True):
        clocks = [acb(0, charge * gamma * freq).exp() for freq in frequencies]
        a, b = selector["matrices"](term, *clocks)
        operator = a**3 - b**3 + quadratic * (a**2 - b**2) + linear * (a - b)
        mid = acb_mat([[acb(operator[i, i].real.mid()) if i == j else
                        operator[i, j].mid() if i < j else
                        operator[j, i].mid().conjugate()
                        for j in range(6)] for i in range(6)])
        error = max(sum(abs(operator[i, j] - mid[i, j])
                        for j in range(6)).upper() for i in range(6))
        vals = sorted((value.real for value in mid.eig()), key=lambda val: val.mid())
        middle, largest = [value + arb(0, error) for value in vals[-2:]]
        assert 0 < middle < largest
        smallest = abs(determinant.evaluate(*clocks)) / (middle * largest)
        assert 0 < smallest < middle
        boxes += [smallest, middle, largest]
    return boxes


def original_line_counterexample(base, blocks, gauge, shell, eps_at):
    ball, enc = base.ball, base.enclosure
    extreme = [ball(G[0][0]), ball(G[1][1]), ball(G[2][0])]
    for n, gamma in prefix_boxes(base, blocks):
        if n != 4847:
            continue
        eps = eps_at(1 - 2 / (4 * gamma**2 + 1))
        _, time, low, v, factor, _ = reference(gauge, extreme, eps)
        r, target_pair = projected_targets(gauge, time, eps, ball)
        b = factor * (gamma**2 + arb(1823)/60)
        x, e, c = logs_at(shell, gamma)
        f = x - (109 * e + 159 * c) / 268
        log_r = x + (23 * e - 90 * c) / 67
        eigs = eigen_bounds(shell, gamma)
        smallest = min(item.lower() for item in eigs)
        largest = max(item.upper() for item in eigs)
        mass_unit = arb(1001) / smallest
        assert mass_unit * largest < (4 * arb.pi()).sqrt() * v, (n, smallest, largest, v)
        assert all(1000 < mass_unit * eigen < (4 * arb.pi()).sqrt() * v for eigen in eigs)
        l_margin = r - log_r - ball("1.06") * (ball("1.27") - b)
        pair_affine = f - 4 * (b - 1)
        pair_margin = target_pair - f + 4 * (b - 1) - ball(".988")
        assert l_margin < ball("-.508") and pair_margin < ball("-.729")
        assert pair_affine > ball("7.1250")
        return {
            "ordinal": n,
            "v_ticks_GeV": enc(v, 0),
            "g_low_ticks_1e-8": enc(low),
            "b_ticks_1e-8": enc(b),
            "mass_unit_ticks_GeV": enc(mass_unit, 0),
            "max_mass_bound_ticks_GeV": enc(mass_unit * largest, 0)[1],
            "L_margin_ticks_1e-8": enc(l_margin),
            "pair_affine_ticks_1e-8": enc(pair_affine),
            "pair_margin_ticks_1e-8": enc(pair_margin),
        }
    raise AssertionError("No ordinate 4,847 in the supplied table")


PLATT = {
    26000: "7fc16c2ba5ba195e26bdd6fb189d0a36",
    236000: "ddfbc9694c23222e3407cb55c10f8477",
    446000: "9a9ae274153bf74c5000600e3d3c2934",
}
TABLE_URL = "https://beta.lmfdb.org/data/riemann-zeta-zeros"
T = 2_400_000
MIN_KAPPA = "1.95068e-12"
SLOPE = 2


def tail_bound(gauge_limits):
    v_min, kappa_min = gauge_limits
    # For every Y coordinate, and for log(epsilon), the derivative of t
    # agrees in sign with that of t-z and is smaller in absolute value.
    z_rates = [Fraction(li, 42) for li in L] + [-Fraction(804, 42)]
    t_rates = [(wi - 63 * dz) / 67 for wi, dz in zip((*W, 0), z_rates, strict=True)]
    assert all(0 < dt / (dt - dz) < 1 for dt, dz in zip(t_rates, z_rates, strict=True))
    b_min = kappa_min * (T**2 + arb(1823) / 60)
    assert 2 * SLOPE * b_min > 1
    ceiling = ((4 * arb.pi()).sqrt() * v_min / 1000).log()
    return ceiling - SLOPE * b_min


def extra_boxes():
    header = Struct("<ddQQ")
    radius = arb(0, arb(2)**-102)
    expected = 49_396
    last_height = arb(40_000)
    for start, checksum in PLATT.items():
        request = Request(f"{TABLE_URL}/zeros_{start}.dat", headers={"Cookie": "human=1"})
        with urlopen(request, timeout=75) as response:
            raw = response.read()
        assert md5(raw).hexdigest() == checksum
        block_count = int.from_bytes(raw[:8], "little")
        offset = 8
        got_cutoff = False
        n = None
        for _ in range(block_count):
            lower, upper, n0, n1 = header.unpack_from(raw, offset)
            assert n is None or n0 == n
            n = n1
            offset += header.size
            assert lower < upper and n0 < n1
            if upper <= 40_000:
                offset += 13 * (n1 - n0)
                continue
            ticks = 0
            for ordinal in range(n0 + 1, n1 + 1):
                ticks += int.from_bytes(raw[offset:offset + 13], "little")
                offset += 13
                if ordinal < 49_396:
                    continue
                height = arb(lower) + arb(ticks) * arb(2)**-101 + radius
                assert last_height < height < upper
                last_height = height
                assert ordinal == expected
                if height > T:
                    got_cutoff = True
                    break
                assert height < T
                yield ordinal, height
                expected += 1
            if got_cutoff:
                break
        if got_cutoff:
            assert arb(T).zeta_nzeros() == expected - 1
            return
    raise AssertionError("Platt tables failed to reach the cutoff")


def scan(base, blocks, shell):
    best = None
    min_kappa = base.ball(MIN_KAPPA)
    for ordinal, gamma in chain(prefix_boxes(base, blocks), extra_boxes()):
        x, e, c = logs_at(shell, gamma)
        f = x - (109 * e + 159 * c) / 268
        b_bound = min_kappa * (gamma**2 + arb(1823) / 60)
        value = f - SLOPE * b_bound
        if best is None or value.upper() > best[0].upper():
            best = value, ordinal, gamma
    return ordinal, best


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    ctx.prec, ctx.threads = 160, 1
    base = load_reference()
    ball, enc = base.ball, base.enclosure
    gauge, shell, epsilon = setup(base)
    prefix = verified_prefix(base)
    targets, limits, bounds = inputs_and_heat(base, gauge, epsilon)
    target_lo = ball("7.1025")
    assert targets[1] > target_lo
    tail = tail_bound(limits)
    witness = original_line_counterexample(base, prefix, gauge, shell, epsilon)
    with ctx.workprec(96):
        # Build the determinant coefficients at the same precision as the finite scan.
        _, shell, _ = setup(base)
        count, (finite, ordinal, gamma) = scan(base, prefix, shell)
    affine_upper = ball("4.142")
    assert count == 4_527_553 and ordinal == 18_139
    assert finite < affine_upper and tail < affine_upper
    required_bare_mean = (target_lo - affine_upper) / SLOPE
    pair_mean_lower = target_lo - affine_upper - SLOPE * ball("1.000025")
    assert pair_mean_lower > 0
    norm = sum(abs(Fraction(l, 804) - Fraction(w, 16)) for l, w in zip(L, W, strict=True))
    assert norm == Fraction(310, 201)
    result = {
        "parameters": bounds,
        "counterexample": witness,
        "cutoff_height": T,
        "checked_ordinates": count,
        "slope": SLOPE,
        "uniform_affine_upper_bound": "4.142",
        "finite_affine_upper_bound_ticks_1e-8": enc(finite)[1],
        "finite_upper_bound_witness_ordinal": ordinal,
        "finite_upper_bound_witness_height_ticks_1e-8": enc(gamma),
        "tail_affine_upper_bound_ticks_1e-8": enc(tail)[1],
        "necessary_bare_mean_for_exact_gauge_ticks_1e-8": enc(required_bare_mean)[0],
        "pair_mean_lower_bound_at_newton_cap_ticks_1e-8": enc(pair_mean_lower)[0],
        "max_component_mean_lower_bound_ticks_1e-8": enc(pair_mean_lower / ball(norm))[0],
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
