"""Independent native matrix and exact rational bounds checks for the Pell suffix certificate."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import re
import runpy

PINNED = Path("inputs/pinned.lean")


def matrix_literals(text):
    return [tuple(Q(item.strip()) for item in re.split("[,;]", literal))
            for literal in re.findall(r"!!\[([^\]]+)\]", text)]


def transpose(matrix):
    return tuple(matrix[4 * j + i] for i in range(4) for j in range(4))


def multiply(left, right):
    return tuple(sum(a * b for a, b in zip(left[i:i+4], right[j::4]))
                 for i in range(0, 16, 4) for j in range(4))


def congruence(basis, matrix):
    return multiply(transpose(basis), multiply(matrix, basis))


def scale(matrix, coefficient):
    return tuple(coefficient * x for x in matrix)


def chart(p, q, u, v, t):
    return (p+v, u, 0, 0, u, p-v, 0, 0, 0, 0, q+t, 0, 0, 0, 0, q-t)


def native(strict):
    source = PINNED.read_text()
    ident = tuple(int(i % 5 == 0) for i in range(16))
    gates = [tuple(map(int, scale(matrix, 2))) for matrix in
             matrix_literals(source.split("private def gateTable")[1].split("private theorem")[0])]
    frames = [scale(ident, 2)] + [tuple(map(int, scale(matrix, 2))) for matrix in
             matrix_literals(source.split("def frame :")[1].split("/--")[0])]
    assert len(gates) == 64 and len(frames) == 3
    # Construct ZZ+ZX+XZ-XX directly in the computational basis.
    reader = (1, 1, 1, -1, 1, -1, -1, -1, 1, -1, -1, -1, -1, -1, -1, 1)
    basis = (1, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, -1, -1, 0, 1, 0)
    assert multiply(multiply(reader, reader), reader) == scale(reader, 8)
    assert congruence(basis, reader) == chart(0, 0, 4, 4, 0)
    seed = (2, 1, 1, -2)
    assert congruence(basis, tuple(Q(a*b, 10) for a in seed for b in seed)) == chart(1, 0, Q(4,5), Q(3,5), 0)
    assert all(congruence(m, ident) == scale(ident, 4) for m in gates + frames)
    for label, frame in enumerate(frames):
        rotation = multiply(transpose(basis), frame)
        for j in range(5):
            p, q, u, v, t = (int(j == i) for i in range(5))
            diagonal = congruence(rotation, chart(p, q, u, v, t))[::5]
            projected = congruence(transpose(rotation), tuple(diagonal[i//5] if i % 5 == 0 else 0
                                                              for i in range(16)))
            sign = (-1)**label
            expected = chart(p, q, u, 0, 0) if label == 2 else chart(
                Q(p+q, 2), Q(p+q, 2), 0, Q(v+sign*t, 2), Q(t+sign*v, 2))
            assert projected == scale(expected, 64)

    start = scale(ident, 2)
    states = [start]
    labels = {start: 0}
    edges = {}
    signed = {1: set(), -1: set()}
    for current in states:
        dest = []
        for gate in gates:
            raw = multiply(gate, current)
            assert all(x % 2 == 0 for x in raw)
            nxt = tuple(x // 2 for x in raw)
            if nxt not in labels:
                matches = [row for row, frame in enumerate(frames)
                           if sorted(map(abs, multiply(nxt, frame))) == [0]*12+[4]*4]
                label, = matches
                labels[nxt] = label
                states.append(nxt)
            dest.append(nxt)
        edges[current] = dest
        for sign in signed:
            pulled_reader = scale(congruence(current, reader), Q(sign, 4))
            if pulled_reader == reader:
                signed[sign].add(current)
            else:
                plus = congruence(basis, pulled_reader)
                c, d, e = (plus[0]+plus[5])/4, (plus[0]-plus[5])/4, plus[1]/2
                assert c <= 2 and (2-c)**2 >= max(d, 0)**2 + max(e, 0)**2
    assert len(states) == 576
    assert all(Counter(labels[s] for s in targets) == {0:4, 1:4} for targets in signed.values())

    def trace(addresses):
        current, rows = start, []
        for address in addresses:
            current = edges[current][address]
            rows.append(str(labels[current]))
        return current, ''.join(rows)

    assert trace([0, 10]) == (start, "00")
    lifts = []
    for winner in strict:
        # Forward shortest lexicographic address search with up to four padding rows.
        for padding in range(5):
            constraint = "*" * padding + winner
            frontier = {start: b""}
            for label in constraint:
                advance = {}
                for current, path in sorted(frontier.items(), key=lambda item: item[1]):
                    for address, nxt in enumerate(edges[current]):
                        if label == "*" or label == str(labels[nxt]):
                            advance.setdefault(nxt, path + bytes([address]))
                frontier = advance
            winners = [path for current, path in frontier.items() if current in signed[1]]
            if winners:
                address = min(winners)
                end, rows = trace(address)
                assert end in signed[1] and rows.endswith(winner)
                pullback = scale(congruence(end, reader), Q(1,4))
                assert pullback == reader
                lifts.append(dict(addresses=list(address), rows=rows, suffix=winner, padding=padding,
                                  cumulative_twice_matrix=end, pullback_matrix=pullback))
                break
        else:
            raise AssertionError(winner)
    chosen = min(lifts, key=lambda lift: (len(lift["addresses"]), lift["addresses"]))
    return {"states": len(states), "addressed_transitions": 64 * len(states),
            "signed_incompatible_checks": 2 * len(states) - 16,
            "prefix_pair": [0, 10], "selected": chosen, "reflected_lifts": lifts}



def derivative_enclosures(limit, coordinate_limit):
    # Reuse only rational interval and automatic-differentiation types.
    tools = runpy.run_path("inputs/interval.py")
    interval, dual, constant = (tools[k] for k in ("Interval", "Dual", "constant"))
    eta = dual.make(interval(0, limit))
    j_b, j_q, j_t, z = (dual.make(interval(-coordinate_limit, coordinate_limit), i)
                        for i in range(4))
    zero, one, half = map(constant, (0, 1, Q(1, 2)))
    bounds = []
    for row in range(3):
        p, q, t = one - eta*j_q, eta*j_q, eta*j_t
        radius = p - (one+one)*eta*j_b
        normalizer = (one + z*z).sqrt()
        u, v = radius*(one-z)/normalizer, radius*(one+z)/normalizer
        if row == 2:
            dp, du, dv, dt = zero, zero, zero-v, zero-t
        else:
            sign = constant((-1)**row)
            dp, du, dv, dt = (q-p)*half, zero-u, (sign*t-v)*half, (sign*v-t)*half
        axis_increment = u*du + v*dv + eta*(du*du+dv*dv)*half
        pinched_radius_squared = radius*radius + eta*axis_increment
        scanned_b = j_b + half*(dp - axis_increment/(pinched_radius_squared.sqrt()+radius))
        scanned_q, scanned_t = j_q-dp, j_t+dt
        pinched_p = p + eta*dp
        pinched_q, pinched_t = eta*scanned_q, eta*scanned_t
        trace = half*(pinched_p*pinched_p + pinched_radius_squared
                      + pinched_q*pinched_q + half*pinched_t*pinched_t)
        mass = (scanned_b*scanned_b/trace,
                half*(scanned_q*scanned_q + half*scanned_t*scanned_t)/trace,
                scanned_q*scanned_t/trace)
        phase = ((dv-du)-z*(du+dv))/(u+v+eta*(du+dv))
        grad_mass = [[x.magnitude() for x in item.gradients] for item in mass]
        grad_phase = [x.magnitude() for x in phase.gradients]
        measured = [max(sum(item[:3]) for item in grad_mass), max(item[3] for item in grad_mass),
                    sum(grad_phase[:3]), grad_phase[3]]
        assert all(a < b for a, b in zip(measured, (2, 1, 1, 2)))
        bounds.append([str(Q(-((-a.numerator*1000)//a.denominator), 1000)) for a in measured])
    return bounds


def uniform(data):
    depth, degree = data["depth"], data["degree"]
    eta = data["rank"]["cutoff"]
    eps, radius = Q(1, 2**12), Q(1, 2**16)
    box, geom = Q(1, 2**19), Q(1, 2**29)
    assert 0 < eta < geom < box < radius/2
    assert (1-Q(1,20))*(1-2*Q(1,20)**2) > Q(189,200)
    assert (Q(11,10)/Q(189,200))**2 < 2
    short_ratio = Q(3,4)/(1-(depth-1)*box)
    assert short_ratio < Q(6,7)
    assert Q(13)**2 < 170*Q(999,1000)**2
    assert Q(5,7) + 2*box**2 < Q(4,5)
    polynomial_abs = sum(abs(c)*geom**k for k, c in enumerate(data["polynomial"]))
    assert polynomial_abs < eps**2/64 < min(Q(1,5), Q(1,1000))
    assert eps/2+depth*box < eps and 3*box < eps
    assert 2*depth*box < Q(1,2) and 2+2*depth*box < 3 and 3*box < 1

    assert Q(1,16)+2*depth*radius < Q(1,8)
    perturbation = Q(1,125)+2*depth*radius
    assert perturbation < Q(1,32)
    exp_displacement = Q(1,64)/(1-Q(1,64))
    assert exp_displacement/(2-exp_displacement) <= Q(1,125)
    assert 9216/(1-8*eps) < 33792
    curvature_error = 12*128**2*(geom/radius)**2 + 33792*eps**2
    assert curvature_error == Q(81,16384) < Q(1,8)
    assert 384*(geom/radius)**2 < eps/8
    phase = data["stationary_phase_Y24"]
    phase_norm = sum(abs(c)*radius**k for k, c in enumerate(phase))
    assert phase[:3] == (0,)*3 and phase_norm < min(eps/2, radius)
    transfer = 9*3**depth
    taylor = int(6*radius**-(degree+1))
    slope = 768*radius**-25
    correction = 4*slope**2*eta**(50-(degree+1))
    remainder = transfer + int(7*radius**-(degree+1))
    assert transfer+taylor+correction < remainder

    m = len(data["native"]["selected"]["addresses"])
    assert 13*Q(1,3) < 5 and 2*3**5 < 1024
    assert Q(3072,6144**3) < Q(1,2) and 2+Q(6144,6144) == 3
    n_min = max(m, 4096, 8*(2*m+5), (2*eta.denominator+2)//3)
    assert Q(2,3*n_min) <= min(eta, Q(1,6144), radius)
    assert Q(2*(2*m+5), n_min) <= Q(1,4)

    return dict(K=remainder, exponent=degree+1, cutoff=eta, phase_floor=eps**2/64,
                short_ratio_bound=short_ratio, polynomial_abs_at_2m29=polynomial_abs,
                derivative_caps_rounded_up=derivative_enclosures(box, eps),
                phase_norm_at_R=phase_norm, matching_perturbation=perturbation,
                curvature_error=curvature_error, transfer_factor=transfer, taylor_factor=taylor,
                slope_factor=slope, critical_correction_factor=correction,
                witness_error_factor=transfer+taylor, witness_prefix_count_min=n_min)
