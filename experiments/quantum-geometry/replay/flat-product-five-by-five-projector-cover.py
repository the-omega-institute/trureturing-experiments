"""Reconstruct the complete exact closed cover at inclusive 19.0035."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import runpy
from types import SimpleNamespace

residual = SimpleNamespace(**runpy.run_path(str(
    Path(__file__).with_name("flat-product-five-by-five-residual-cover.py"))))
GRID, ETA, ROOT = residual.GRID, residual.ETA, residual.ROOT
encode, volume = residual.encode, residual.volume
energy, polynomial_energy = residual.energy, residual.polynomial_energy
sqrt_lo, sqrt_hi = residual.sqrt_lo, residual.sqrt_hi

ROOT_PARTITION_SHA = "e058ba8f1e63c738d55dc8eaae882859c04ccc92c0fc94d8c202e75eb6ec1b68"
CERTIFICATES_SHA = "420ee0ea9aa32e7efd2fa0c64b0174964d039a7a3eef863ea7229cae7299bc1b"
MAX_DEPTH = 5
RELAXED_ALLOWANCE = Q(1, 100000)
SIMPLEX = ((Q(1), Q(0), Q(0)), (Q(0), Q(1), Q(0)), (Q(0), Q(0), Q(1)))

# The registered traversal uses reasons 0 through 258 and -1 for open leaves.
COVARIANCE_REASON = 259
PROJECTOR_REASONS = {"projector-support": 260, "energy-corner": 261}


def enclosure(box, eta=ETA):
    sl, _, tl, th, rl, rh = (Q(a, GRID) for a in box)
    if not 0 < tl <= th < rl <= rh < 1:
        return None
    if (sqrt_lo((1-th)/rh)+sqrt_lo(tl/(1-rl)) < 2
            or sqrt_lo(rl/(1-tl))+sqrt_lo((1-rh)/th) < 2):
        return None
    hlo = eta+3*sl**2
    fhi = energy(tl, rh)[1]
    epsilon = fhi-hlo
    if epsilon < 0:
        assert polynomial_energy(tl, rh, hlo)
        return 'energy-corner', -epsilon
    flo = max(hlo, energy(th, rl)[0])
    khi = min(th, 2*th-rl)
    qhi = khi-hlo-Q(43, 2000)
    if not (0 < qhi <= tl and 0 <= epsilon < flo and epsilon < 2):
        return None
    dlo, dhi = 1-th, 1-tl
    star_lo = sqrt_lo(dlo*rl)
    qt = sqrt_hi(qhi*dhi)
    m1 = sqrt_lo((1-qhi)*tl)-qt
    m2 = 1-sqrt_hi(th)-qt
    if min(m1, m2, star_lo) <= 0:
        return None
    mlo = m1*m2
    w = 1-sqrt_lo(tl)+qt/2
    c2lo = (rl+dlo+flo)/2
    e2hi = max(Q(0), (rh+dhi+fhi)/2-star_lo)
    center_j = (max(2*(1-sqrt_lo(1-rh)), 2*(1-sqrt_lo(1-qhi)))
                + sqrt_hi(rh*qhi))/2
    ptlo, pthi = sqrt_lo(tl*dhi), sqrt_hi(th*dlo)
    r_near_half = max(rl, min(rh, Q(1, 2)))
    center = max(Q(0), sqrt_hi(r_near_half*(1-r_near_half))-ptlo)
    sqrt_t = sqrt_lo(tl)
    trace_a = 1-hlo-Q(43, 2000)-sl**2
    assert trace_a > 0 and 0 < tl <= th <= Q(1,2)

    def margin(v, m_budget, loss):
        m = m_budget/flo
        wnorm = sqrt_lo(1-m)
        diagonal_sq = dlo-epsilon-2*w*v/mlo-2*dhi*m
        if diagonal_sq <= 0:
            return None
        diagonal = sqrt_lo(diagonal_sq)
        core_error = sqrt_hi((rh+2*dhi)*m+e2hi*m_budget/star_lo)
        core_min = min(sqrt_lo(c2lo)*wnorm, diagonal)-core_error
        cross = sqrt_hi(w*v/mlo+center_j*m)
        leak = Q(1)
        if core_min > 0:
            leak = min(leak, (cross+sqrt_hi(loss/2))/core_min)
        rhs = sqrt_hi(qhi*(trace_a+loss+2*leak**2))
        return sqrt_t*diagonal - rhs - center*sqrt_hi(m) - 2*pthi*(1-wnorm)

    return 'projector-support', (epsilon, margin)


def subdivide(vertices):
    a, b, c = vertices
    ab, bc, ca = (tuple((x+y)/2 for x, y in zip(first, second))
                  for first, second in ((a,b), (b,c), (c,a)))
    return ((a,ab,ca), (ab,b,bc), (ca,bc,c), (ab,bc,ca))


def projector_certificate(box, reverse):
    data = enclosure(box)
    if data is None:
        return None
    label, bounds = data
    corner_gap = None
    projector_eta = ETA
    if label == 'energy-corner':
        corner_gap = bounds
        projector_eta = ETA - corner_gap - RELAXED_ALLOWANCE
        assert Q(1,400) < projector_eta < ETA
        data = enclosure(box, projector_eta)
        assert data is not None and data[0] == 'projector-support'
        assert data[1][0] == RELAXED_ALLOWANCE
        bounds = data[1]
    epsilon, margin = bounds
    pending = [('', SIMPLEX)]
    leaves = []
    while pending:
        address, vertices = pending.pop()
        upper = [max(values)*epsilon for values in zip(*vertices)]
        gap = margin(*upper)
        if gap is not None and gap > 0:
            leaves.append((address, gap))
        elif len(address) < MAX_DEPTH:
            children = [(address+str(i), child) for i, child in enumerate(subdivide(vertices))]
            pending.extend(children if reverse else reversed(children))
        else:
            return None
    minimum = min(gap for _, gap in leaves)
    return [box, label, str(corner_gap if corner_gap is not None else minimum),
            str(projector_eta), str(minimum), [(path, str(gap)) for path, gap in sorted(leaves)]]


def simplex_upper(address):
    # Use integer barycentric vertices with denominator 2**depth.
    a, b, c = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    for index in address:
        ab, bc, ca = (tuple(x+y for x, y in zip(u, v))
                      for u, v in ((a, b), (b, c), (c, a)))
        a2, b2, c2 = (tuple(2*x for x in vertex) for vertex in (a, b, c))
        a, b, c = ((a2, ab, ca), (ab, b2, bc), (ca, bc, c2), (ab, bc, ca))[int(index)]
    return tuple(Q(max(column), 2**len(address)) for column in zip(a, b, c))


def verify_projector_certificates(cells, certificates):
    assert [row[0] for row in certificates] == cells
    for box, reason, primary, eta, projector, witnesses in certificates:
        computed_reason, bounds = enclosure(box)
        assert reason == computed_reason and Q(primary) > 0
        if reason == "energy-corner":
            assert Q(primary) == bounds
            assert Q(1, 400) < Q(eta) == ETA - bounds - RELAXED_ALLOWANCE < ETA
            relaxed_reason, bounds = enclosure(box, Q(eta))
            assert relaxed_reason == "projector-support" and bounds[0] == RELAXED_ALLOWANCE
        else:
            assert reason == "projector-support" and Q(eta) == ETA and Q(primary) == Q(projector)
        epsilon, margin = bounds
        addresses = [address for address, _ in witnesses]
        assert addresses == sorted(set(addresses)) and addresses
        assert all(len(p) <= MAX_DEPTH and set(p) <= set("0123") for p in addresses)
        address_set = set(addresses)
        assert all(p[:i] not in address_set for p in addresses for i in range(len(p)))
        assert sum(Q(1, 4**len(p)) for p in addresses) == 1
        for address, gap in witnesses:
            actual = margin(*(epsilon*u for u in simplex_upper(address)))
            assert actual is not None and actual == Q(gap) > 0
        assert Q(projector) == min(Q(gap) for _, gap in witnesses)


def exact_partition(leaves, driver):
    # Consume the closed boxes in the registered binary tree. This checks
    # endpoint coverage and disjoint interiors in addition to total volume.
    pending = [(ROOT, 0)]
    unvisited = set(leaves)
    splits, max_depth = 0, 0
    while pending:
        box, depth = pending.pop()
        max_depth = max(depth, max_depth)
        if box in unvisited:
            unvisited.remove(box)
            assert depth == leaves[box][0]
            continue
        assert depth < 31
        children = driver["bisect_box"](box, driver["split_axis"](box))
        pending.extend((child, depth+1) for child in children)
        splits += 1
    assert not unvisited and splits+1 == len(leaves)
    root_volume = sum(map(volume, leaves))
    assert root_volume == volume(ROOT)
    # Use the registered audit's sorted (six endpoints, reason) encoding.
    digest = sha256(encode([(*box, leaves[box][1]) for box in sorted(leaves)])[:-1]).hexdigest()
    return {"leaves": len(leaves), "splits": splits, "max_depth": max_depth,
            "volume": root_volume, "partition_sha256": digest}


def close_partition(leaves, root_frontier, output, reverse, driver):
    original = exact_partition(leaves, driver)
    assert (original["leaves"], original["splits"], original["max_depth"]) == (125573, 125572, 30)
    assert original["partition_sha256"] == ROOT_PARTITION_SHA
    cells = residual.load_frontier(root_frontier)
    assert sorted(box for box, (_, reason) in leaves.items() if reason == -1) == cells
    children, covariance, remainder, _ = residual.replay_residual(
        cells, output/"r106", reverse, driver)
    certificates = [projector_certificate(box, reverse)
                    for box in (reversed(remainder) if reverse else remainder)]
    assert all(cert is not None for cert in certificates), "unclosed projector cell"
    certificates.sort()
    verify_projector_certificates(remainder, certificates)
    certificate_bytes = encode(certificates)
    assert sha256(certificate_bytes).hexdigest() == CERTIFICATES_SHA
    counts = Counter(row[1] for row in certificates)
    assert counts == {"projector-support": 1981, "energy-corner": 517}
    simplex_leaves = sum(len(row[5]) for row in certificates)
    assert simplex_leaves == 6215

    assert leaves.pop(residual.R105_CELL) == (30, -1)
    for child, reason in zip(children, (131, 1)):
        assert child not in leaves
        leaves[child] = (31, reason)
    for box, reason in ([(box, COVARIANCE_REASON) for box in covariance]
                        + [(row[0], PROJECTOR_REASONS[row[1]]) for row in certificates]):
        assert leaves[box] == (30, -1)
        leaves[box] = (30, reason)
    assert all(reason >= 0 for _, reason in leaves.values())
    complete = exact_partition(leaves, driver)
    assert (complete["leaves"], complete["splits"], complete["max_depth"]) == (125574, 125573, 31)
    report = {
        "grid": GRID, "threshold_inclusive": str(19+ETA),
        "registered_traversal_exit": 1, "registered_partition": original,
        "root_frontier_sha256": residual.ROOT_FRONTIER_SHA,
        "r105_split": {"parent": residual.R105_CELL, "children": children, "reasons": (131, 1)},
        "r106_covariance": len(covariance), "r107_exclusions": dict(sorted(counts.items())),
        "r106_remaining_sha256": residual.REMAINING_SHA, "certificates_sha256": CERTIFICATES_SHA,
        "simplex_leaves": simplex_leaves, "remaining": 0, "complete_partition": complete,
        "strict_upper_bound": str(19+ETA),
    }
    (output/"certificates.json").write_bytes(certificate_bytes)
    (output/"remaining.json").write_bytes(encode(residual.frontier([])))
    (output/"report.json").write_bytes(encode(report))
    return report


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for regenerated frontiers and certificates")
    parser.add_argument("--reverse", action="store_true", help="visit children in reverse order")
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    driver = runpy.run_path(str(residual.DRIVER))
    leaves = {}

    def record_leaf(box, depth, reason):
        assert box not in leaves
        leaves[box] = (depth, reason)

    root_frontier = args.output/"root-frontier.json"
    unresolved = driver["check_weighted_cover"](
        150000, driver["RESIDUAL_NUMERATOR"], reverse=args.reverse, lift=True,
        outer_depth=30, report=root_frontier, record_leaf=record_leaf)
    assert unresolved is True
    report = close_partition(leaves, root_frontier, args.output, args.reverse, driver)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
