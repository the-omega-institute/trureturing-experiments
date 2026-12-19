"""Independent exact computation in the normalized reader coordinates."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys


SOURCE = Path("/tmp/ch39-8453-evidence/sshx-r657-portable-boundaries.oDCY95ku/c58-separating-jet")
PRIOR = Path("/tmp/ch39-8453-evidence/sshx-r656-forward-models.3kzpVUKf/c57-uniform-audit")
sys.path.insert(0, str(PRIOR))
from bounds_audit import real_derivatives
from jets import InletJet, Series
from native_audit import native


R = Q(1, 2**16)
CUTOFF = Q(1, 2**30 * 54**2 * 124**54)
DEPTH = 57
REFLECT = str.maketrans("01", "10")


def walk(rows, inlet, masses=(0, 0, 0)):
    """Propagate the state with p+q=1 and axes A=(U+V)/2, H=(V-U)/2."""
    value = inlet.value if isinstance(inlet, InletJet) else inlet
    eta = Series((0, 1)).resize(value.size)
    if isinstance(inlet, InletJet):
        zero = Series.constant(0, value.size)
        eta = InletJet(eta, zero, zero)
    b, q, t = [mass * (eta * eta) for mass in masses]
    inlet_squared = inlet * inlet
    scale = (1 - 2 * b - q) / (1 + inlet_squared)
    a, h = (1 - inlet_squared) * scale, 2 * inlet * scale
    for row in rows:
        u, v = a - h, a + h
        if row == "2":
            v, t = (1 - eta) * v, (1 - eta) * t
        else:
            e = 1 if row == "0" else -1
            q = q + eta * (Q(1, 2) - q)
            exchange = eta * (v - e * t) / 2
            u, v, t = (1 - eta) * u, v - exchange, t + e * exchange
        p = 1 - q
        a, h = (u + v) / 2, (v - u) / 2
        minus_trace = q * q + t * t / 2
        inverse = (p * p + a * a + h * h + minus_trace).reciprocal()
        factor = 2 * p * inverse
        q, t = minus_trace * inverse, 2 * q * t * inverse
        a, h = a * factor, h * factor
    return h / a, 1 - a


def differentiated(rows, inlet, masses):
    size = inlet.size
    return walk(rows, InletJet(inlet, Series.constant(1, size), Series.constant(0, size)), masses)


def solve(rows, degree, target=None, masses=(0, 0, 0)):
    """Lift the stationary inlet, or the inlet with the given terminal z."""
    precision = degree // 2 + 1 if target is None else target.size
    inlet = Series.constant(0, 1)
    while inlet.size < precision:
        inlet = inlet.resize(min(precision, 2 * inlet.size))
        phase, loss = differentiated(rows, inlet, masses)
        if target is None:
            assert loss.quadratic.values()[0] == 2
            inlet -= loss.linear / (2 * loss.quadratic)
        else:
            assert phase.linear.values()[0] == 2
            inlet += (target.resize(inlet.size) - phase.value) / phase.linear
    phase, loss = differentiated(rows, inlet, masses)
    if target is None:
        assert not any(loss.linear.coefficients)
    else:
        assert phase.value.values() == target.values()
    return walk(rows, inlet.resize(degree + 1), masses)[1].values(), phase.value, loss.linear


def separation(lower, upper, degree, gap, extend=False):
    common = next(i for i, (x, y) in enumerate(zip(lower[::-1], upper[::-1], strict=True)) if x != y)
    assert gap > 0 and degree >= common + 2
    majorant = (32 if len(lower) == common + 1 else 64) * 31**common
    remainder = 2 * majorant * R**(common + 1 - degree)
    extension = 64 * 31**len(lower) if extend else 0
    if extend:
        assert degree == len(lower) + 1
    ratio = (remainder + extension) * CUTOFF / gap
    assert ratio < Q(1, 2)
    return dict(lower=lower, upper=upper, depth=len(lower), degree=degree, gap=gap,
                common_tail=common, taylor_bound=remainder, extension_bound=extension,
                error_over_gap_at_cutoff=ratio)


def compare_pair(lower, upper, jets, extend=False):
    gaps = [hi - lo for lo, hi in zip(jets[lower], jets[upper], strict=True)]
    degree, gap = next((i, gap) for i, gap in enumerate(gaps) if gap)
    return separation(lower, upper, degree, gap, extend)


def derive_ranking(prior):
    # The inherited jets are verified byte for byte by the upstream exact replay.
    survivors = ["1"]
    reference = "1"
    first_losses = []
    for depth in range(2, 56):
        record = prior["depths"][str(depth)]
        previous = reference
        reference = record["winner"]
        candidates = {row + suffix for suffix in survivors for row in "012"}
        gaps = {word: Q(gap) for word, gap in record["gaps"].items()}
        assert candidates == gaps.keys() and reference[1:] == previous
        survivors = sorted(word for word, gap in gaps.items() if not gap)
        assert survivors == record["survivors"] and reference in survivors
        first_losses.extend(separation(reference, word, depth + 1, gap, extend=True)
                            for word, gap in sorted(gaps.items()) if gap)
    polynomial = tuple(map(Q, record["polynomial"]))
    tree = {}
    for depth in (56, 57):
        # Even truncation degree 60 supplies a terminal phase through degree 30.
        branches = {row + suffix: solve(row + suffix, 58 if depth == 56 else 60)
                    for suffix in survivors for row in "012"}
        jets = {word: branch[0][:depth+3] for word, branch in branches.items()}
        assert all(jet[:depth+1] == polynomial for jet in jets.values())
        reference_next = min(jets, key=jets.__getitem__)
        assert reference_next[1:] == reference
        assert sum(jet == jets[reference_next] for jet in jets.values()) == 1
        reference = reference_next
        polynomial = jets[reference][:depth+2]
        survivors = sorted(word for word, jet in jets.items() if jet[:depth+2] == polynomial)
        if depth == 56:
            first_losses.extend(compare_pair(reference, word, jets, extend=True)
                                for word in sorted(jets) if word not in survivors)
        tree[depth] = dict(reference=reference, survivors=survivors, jets=jets)
    order = sorted(jets, key=jets.__getitem__)
    frontier_pairs = [compare_pair(lo, hi, jets) for lo, hi in combinations(order, 2)]
    branches = {word: (jet[:60], phase, slope) for word, (jet, phase, slope) in branches.items()}
    return polynomial, tree, order, first_losses, frontier_pairs, branches


def numerical_bounds(polynomial):
    # Complex bounds for the row formulas used in the analytic comparison.
    h, z = Q(1, 10000), Q(1, 4)
    a, dp, dt, delta = Q(13, 10), Q(51, 100), Q(7, 10), Q(17, 5)
    assert ((1 + 3*h) * (1 + z))**2 < a*a*(1 - z*z)
    assert (a + h)/2 < a and Q(1, 2) + h < dp and (a + h)/2 < dt
    assert (2 + h)*a*a < delta
    radius_error = 6*h + 9*h*h + h*delta
    assert radius_error < Q(1, 1000)
    radius_sum = 2 - 3*h - radius_error
    assert radius_sum > Q(199, 100)
    p_error = h * (1 + dp)
    trace_error = (2*p_error + 2*p_error*p_error + radius_error + h*h*(1 + dt)**2/2)/2
    assert trace_error < Q(1, 1000)
    b, q, t = 1 + (dp + delta/radius_sum)/2, 1 + dp, 1 + dt
    assert max(b*b, q*q/2 + t*t/4, q*t) < 5*(1 - trace_error)
    denom = Q(19, 10)
    assert (2*(1 - 3*h))**2 > (denom + 2*h*a)**2*(1 + z*z)
    assert 2*(1 + z)*a < 2*denom
    assert all(bound <= radius*cap for bound, radius, cap in
               [(5, Q(1, 2), 30), (5, Q(1, 8), 40), (2, Q(1, 2), 12), (2, Q(1, 8), 16)])

    drift = 2*DEPTH*R
    assert R < h and 5*R < Q(1, 2) and drift < Q(1, 32) and Q(3, 32) + drift < Q(1, 8)
    critical = Q(1, 32)
    assert Q(15, 16)**2 < 1 - Q(1, 16)**2
    assert 512*R*R < Q(1, 64) and 32768*R*R < Q(1, 4)
    assert Q(1, 64)**2*(1 + critical**2)**3 < critical**2
    assert Q(3, 4)**2*(1 + critical**2)**5 < (1 - 2*critical**2)**2
    assert 1 + Q(16, 15) + 16*R*R < 3
    assert 47*R < 1 and 30 + 480*R/(1 - 47*R) < 31 and 31*R < Q(1, 2)

    box, epsilon, test = Q(1, 2**19), Q(1, 2**12), Q(1, 2**29)
    assert 0 < CUTOFF < test < box < R/2
    largest_eigenvalue = Q(189, 200)
    assert (1 - box)*(1 - 2*box**2) > largest_eigenvalue
    assert (1 + 2*box)**2 < 2*largest_eigenvalue**2
    assert largest_eigenvalue > box + 2*box**2 and 2*Q(3, 2) == 3
    assert 2*Q(5, 7)**2 > 1 and Q(5, 7) + 2*box**2 < Q(4, 5)
    short_ratio = Q(3, 4)/(1 - (DEPTH - 1)*box)
    assert short_ratio < Q(6, 7) and Q(13**2, 170) < Q(999, 1000)**2
    floor = epsilon**2/64
    assert floor == Q(1, 2**30) < min(Q(1, 1000), Q(1, 5))
    floor_test = sum(abs(c)*test**i for i, c in enumerate(polynomial))
    assert floor_test < floor

    assert epsilon/2 + DEPTH*box < epsilon < critical and 3*box < epsilon
    phase_absorption = 2*DEPTH*box
    assert phase_absorption < Q(1, 2) and 2 + 2*DEPTH*box < 3
    assert 3*box < 1
    return dict(complex_radius=R, maximum_eta=CUTOFF, depth57_complex_phase_drift=drift,
                real_box=dict(eta=box, phase_and_scaled_mass=epsilon),
                real_derivative_enclosures=real_derivatives(), real_derivative_caps=[2, 1, 1, 2],
                short_word_ratio=short_ratio, floors=[Q(1, 5), Q(1, 1000), floor],
                absolute_coefficient_sum=floor_test, absolute_sum_test_eta=test,
                physical_constant=9*3**DEPTH, Taylor_constant=6*R**-59)


def check_source(source, result, tree, branches, y, prior):
    assert result["P58_low_to_high"] == tuple(map(Q, source["P58_low_to_high"]))
    assert result["C58"] == Q(source["C58"])
    assert y == tuple(map(Q, source["Y30_low_to_high"]))
    assert result["strict_order_ending1"] == source["strict_order_ending1"]
    for word, values in source["loss_jets_through59"].items():
        actual = branches[word][0] if word in branches else solve(word, 59)[0]
        assert actual == tuple(map(Q, values))
    assert result["strict_reference"] == source["strict_reference"]
    assert result["strict_reflection"] == source["strict_reflection"]
    for actual, expected in zip(result["partition"], source["degree58_partition"], strict=True):
        assert actual == {key: Q(value) if key == "gap" else value
                          for key, value in expected.items()}
    assert result["degree58_prepend_increments"] == {
        word: Q(value) for word, value in source["prepended_degree58_increments"].items()
    }
    for word, jet in prior["frontier"].items():
        assert tree[56]["jets"][word] == tuple(map(Q, jet))
    records = result["separation"]
    for actual, expected in zip(records["first_losses"][:211], prior["first_gaps"], strict=True):
        expected = {key: Q(value) if isinstance(value, str) and key not in ("lower", "upper") else value
                    for key, value in expected.items()}
        expected["taylor_bound"] = expected.pop("taylor_error_coefficient")
        expected["extension_bound"] = expected.pop("extension_error_coefficient")
        assert actual == expected
    for actual_set, expected_set in (
        (records["first_losses"][211:], source["separation"]["first_losses_at_depth56"]),
        (records["frontier_pairs"], source["separation"]["depth57_pairwise"]),
    ):
        lookup = {(record["lower"], record["upper"]): record for record in actual_set}
        assert len(lookup) == len(expected_set)
        for expected in expected_set:
            actual = lookup[expected["lower"], expected["upper"]]
            assert all(actual[key] == (value if key in ("lower", "upper") else Q(value))
                       for key, value in expected.items())
    assert records["maximum_ratio"] == Q(source["separation"]["maximum_error_over_gap_at_cutoff"])
    bounds = result["bounds"]
    lower = source["lower_bound"]
    for actual, expected in [("maximum_eta", "eta_max_included"), ("absolute_sum_test_eta", "polynomial_test_eta"),
                             ("absolute_coefficient_sum", "polynomial_absolute_sum_at_test_eta"),
                             ("Taylor_constant", "Taylor_tail")]:
        assert bounds[actual] == Q(lower[expected])
    assert bounds["physical_constant"] == source["physical"]["depth57_equal_phase_error_bound"]


def audit():
    prior = json.loads((PRIOR / "ranking.json").read_text())
    polynomial, tree, order, first_losses, frontier_pairs, branches = derive_ranking(prior)
    a, b = "10"*27 + "21", "00" + "10"*26 + "21"
    assert set(tree[56]["survivors"]) == {a, b}
    assert order == ["0"+a, "1"+a, "2"+a, "1"+b, "0"+b, "2"+b]
    reference = order[0]
    reflection = reference.translate(REFLECT)
    target = branches[reference][1]
    y = ((1 + target)/(1 - target)).log()
    assert all(branches[word][1].values() == target.values() for word in order)
    for word in order:
        reflected, reflected_target, _ = solve(word.translate(REFLECT), 60)
        assert reflected[:60] == branches[word][0]
        assert reflected_target.values() == target.values()

    groups = {}
    increments = {}
    for word in order:
        coefficient = branches[word][0][58]
        groups.setdefault(coefficient - polynomial[58], []).append(word)
        increments[word] = coefficient - tree[56]["jets"][word[1:]][58]
        assert increments[word] == Q(4 if word[0] == "2" else 1, 2**116)
    partition = [dict(gap=gap, suffixes=words, reflected_suffixes=[word.translate(REFLECT) for word in words],
                      count_with_reflections=2*len(words)) for gap, words in groups.items()]
    assert tuple(groups) == (0, Q(3, 2**116), Q(268435453, 2**112), Q(268435453, 2**112) + Q(3, 2**116))
    ties = [record["gap"] for record in frontier_pairs if record["degree"] == 59]
    assert ties == [Q(335544317, 2**114), Q(1409286129, 2**114)]

    assert y[29] == Q(736839821802076641151737173897, 2**81)
    phase_controls = {}
    for label, displacement in [("Y28", -y[29]), ("Y29", 0), ("Y29_minus_eta29", -1), ("Y29_plus_eta29", 1)]:
        shift = Series.constant(Q(displacement, 2), 1)
        shifted_target = target + Series((0,)*29 + shift.coefficients + (0,), shift.shift)
        loss, _, slope = solve(reference, 58, shifted_target)
        assert not any(slope.values()[:29])
        assert loss[:58] == polynomial[:58] and loss[58] - polynomial[58] == Q(displacement)**2/8
        phase_controls[label] = loss[58] - polynomial[58]
    mixed, _, slope = solve(reference, 59, target, (Q(1, 64), Q(3, 16), Q(1, 4)))
    assert not any(slope.coefficients)
    reference_loss = branches[reference][0]
    assert mixed[:59] == reference_loss[:59] and mixed[59] - reference_loss[59] == Q(1, 2**118)

    graph = native(PRIOR / "evidence/inputs/c56-uniform/inputs/pinned.lean")
    attachment = graph.pop("attachments")[1]
    assert len(attachment["addresses"]) == 61 and attachment["rows"][-57:] == reference
    graph["attachment"] = attachment
    signed_weak_slack = graph["min_slack"]
    assert signed_weak_slack == {1: 0, -1: 0}
    bounds = numerical_bounds(polynomial)
    assert len(first_losses) == 215 and len(frontier_pairs) == 15
    worst = max(first_losses + frontier_pairs, key=lambda record: record["error_over_gap_at_cutoff"])
    assert worst["error_over_gap_at_cutoff"] == Q(961, 8748)

    result = dict(
        P58_low_to_high=polynomial, C58=polynomial[58],
        negative_degrees=[i for i, c in enumerate(polynomial) if c < 0],
        zero_degrees=[i for i, c in enumerate(polynomial) if c == 0],
        positive_degrees=[i for i, c in enumerate(polynomial) if c > 0],
        parents=dict(a=a, b=b),
        strict_reference=reference, strict_reflection=reflection, strict_order_ending1=order,
        partition=partition, degree58_prepend_increments=increments,
        depth57_loss_jets_through59={word: branches[word][0] for word in order},
        degree59_tie_breaks=ties, degree29_phase=y[29], Y30_low_to_high=y,
        phase_controls=phase_controls, depth57_side_transfer=mixed[59] - reference_loss[59],
        separation=dict(first_losses=first_losses, frontier_pairs=frontier_pairs,
                        maximum_ratio=worst["error_over_gap_at_cutoff"], worst=worst),
        bounds=bounds, native=graph,
    )
    source = json.loads((SOURCE / "c58-certificate.json").read_text())
    for path, digest in source["input_sha256"].items():
        assert sha256(Path(path).read_bytes()).hexdigest() == digest
    for record in source["phase_controls"]:
        assert phase_controls[record["target"]] == Q(record["loss_gap_degree58"])
    check_source(source, result, tree, branches, y, prior)
    return result


if __name__ == "__main__":
    print(json.dumps(audit(), default=str, allow_nan=False, indent=2))
