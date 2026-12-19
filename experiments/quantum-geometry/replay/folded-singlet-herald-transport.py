"""Exact replay of a finite two-register herald and its calibrated transport."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path


TABLE = run_path(str(Path(__file__).with_name("flat-product-fixed-herald-singlet.py")))["OCTONION_TABLE"]
BITS = (0, 1)
FLAGS = tuple(product(BITS, repeat=2))
ZERO = (0, 0)
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
ALICE_AXES = (Z, X)
BOB_AXES = ((Q(4, 5), 0, Q(3, 5)), (Q(-3, 5), 0, Q(4, 5)))


def multiply(a, b):
    """Multiply Gaussian numbers stored as real and imaginary parts."""
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def add_terms(terms):
    real = imag = 0
    for a, b in terms:
        real += a
        imag += b
    return real, imag


def kraus_entry(wing, flag, output, source, corrected):
    """Return twice an entry of the local decoded Kraus map."""
    first, middle, last = source // 4, (source // 2) % 2, source % 2
    measured_first, measured_last = flag
    if first != measured_first:
        return ZERO
    twice_dagger = (((1, -1), (-1, -1)), ((1, -1), (1, 1)))
    real, imag = twice_dagger[measured_last][last]
    sign = 1
    result_middle = middle
    if wing == "Bob":
        sign *= (-1)**(middle * last)
        result_middle = 1 - middle
    if corrected and measured_last:
        sign *= (-1)**result_middle
        result_middle = 1 - result_middle
    return (sign * real, sign * imag) if output == result_middle else ZERO


def check_herald():
    cells = tuple(product(range(5), repeat=2))
    columns = [TABLE[i][j] for i, j in cells]
    environment = Counter(map(abs, columns))
    assert sorted(environment.values(), reverse=True) == [5, 4, 4, 4, 2, 2, 2, 2]
    assert sum(count**2 for count in environment.values()) == 89
    for i in range(5):
        # The signs in each row or column are on distinct environment lines.
        assert len({abs(TABLE[i][k]) for k in range(5)}) == 5
        assert len({abs(TABLE[k][i]) for k in range(5)}) == 5

    expected_probabilities = [[64, 64, 16, 16], [64, 64, 16, 16],
                              [16, 16, 4, 4], [16, 16, 4, 4]]
    singlet, parallel = (0, 1, -1, 0), (1, 0, 0, 1)
    for corrected in (False, True):
        probabilities = []
        for alice in FLAGS:
            row = []
            for bob in FLAGS:
                amplitudes = []
                for a, b in FLAGS:
                    # The source and both decoders contribute denominator 20.
                    state = []
                    for label in range(1, 9):
                        state.append(add_terms(
                            multiply(multiply(kraus_entry("Alice", alice, a, i, corrected),
                                              kraus_entry("Bob", bob, b, j, corrected)),
                                     (1 if signed == label else -1, 0))
                            for (i, j), signed in zip(cells, columns, strict=True)
                            if abs(signed) == label
                        ))
                    amplitudes.append(state)
                density = [
                    [add_terms(multiply(left, (right[0], -right[1]))
                               for left, right in zip(x, y, strict=True))
                     for y in amplitudes]
                    for x in amplitudes
                ]
                row.append(sum(density[a][a][0] for a in range(4)))
                if alice[0] == bob[0] == 0:
                    expected = singlet if corrected or alice[1] == bob[1] else parallel
                    assert density == [[(32 * x * y, 0) for y in expected] for x in expected]
            probabilities.append(row)
        assert probabilities == expected_probabilities
    assert sum(map(sum, expected_probabilities)) == 400
    assert Q(sum(sum(row[:2]) for row in expected_probabilities[:2]), 400) == Q(16, 25)
    print("PASS purified source and sixteen exact flag probabilities, corrected success 16/25")
    return probabilities


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def quaternion_product(q, p):
    w, vector = q[0], q[1:]
    t, other = p[0], p[1:]
    return (w*t - dot(vector, other),) + tuple(
        w*a + t*b + c for a, b, c in zip(other, vector, cross(vector, other), strict=True)
    )


def conjugate(q):
    return (q[0],) + tuple(-x for x in q[1:])


def rotate(q, vector):
    result = quaternion_product(quaternion_product(q, (0,) + vector), conjugate(q))
    assert result[0] == 0
    return tuple(Q(x, dot(q, q)) for x in result[1:])


def score(q, alice=ALICE_AXES, bob=BOB_AXES):
    a0, a1 = alice
    r0, r1 = (rotate(q, axis) for axis in bob)
    return -dot(a0, r0) - dot(a0, r1) - dot(a1, r0) + dot(a1, r1)


def check_transport():
    for w, x, y, z in product(range(-2, 3), repeat=4):
        q = (w, x, y, z)
        norm = dot(q, q)
        if norm:
            assert score(q) == -Q(2*(7*(w*w - y*y) - 2*w*y), 5*norm)
    assert score((3, 0, 1, 0)) == -2
    assert score((4, 0, 1, 0)) == -Q(194, 85)
    assert score((1, 0, 0, 0)) == -Q(14, 5)

    def rotor(a, b):
        return (1 + dot(a, b),) + cross(a, b)

    for a, b, c in ((Y, Z, X), (Y, (Q(3, 5), Q(4, 5), 0), (0, Q(4, 5), Q(3, 5)))):
        assert all(dot(v, v) == 1 for v in (a, b, c))
        scalar = 1 + dot(a, b) + dot(b, c) + dot(c, a)
        determinant = dot(a, cross(b, c))
        predicted = (scalar,) + tuple(determinant * value for value in a)
        actual = quaternion_product(rotor(c, a), quaternion_product(rotor(b, c), rotor(a, b)))
        assert dot(predicted, predicted) > 0 and dot(actual, actual) > 0
        assert all(u*v2 == v*u2 for u, u2 in zip(predicted, actual, strict=True)
                   for v, v2 in zip(predicted, actual, strict=True))
    print("PASS rational CHSH comparisons and two shortest-rotor loop rays")


def check_schedule():
    padding = Q(1, 16)
    source = (-6, Q(1, 2))
    delivery_a, delivery_b = (Q(-9, 2), 0), (Q(-9, 2), 1)
    flag_a, flag_b = (-4, 0), (-4, 1)
    send, receive, seal = (Q(-15, 4), 0), (Q(-5, 2), 1), (Q(-9, 4), 1)
    return_send, return_receive = (-2, 1), (Q(-3, 4), 0)
    setting_a, setting_b = (0, 0), (0, 1)
    readout_a, readout_b = (Q(1, 8), 0), (Q(1, 8), 1)
    joint_record = (2, Q(1, 2))
    links = (
        (source, delivery_a), (source, delivery_b), (delivery_a, flag_a), (delivery_b, flag_b),
        (flag_a, send), (send, receive), (receive, seal), (flag_b, seal), (seal, setting_a),
        (seal, setting_b), (setting_a, readout_a), (setting_b, readout_b),
        (readout_a, joint_record), (readout_b, joint_record),
    )
    return_links = ((seal, return_send), (return_send, return_receive), (return_receive, setting_a))

    def timelike_slack(a, b):
        return b[0] - a[0] - abs(b[1] - a[1]) - padding

    assert min(timelike_slack(a, b) for a, b in links) == Q(1, 16)
    assert min(timelike_slack(a, b) for a, b in return_links) == Q(3, 16)
    assert min(abs(b[1] - a[1]) - abs(b[0] - a[0]) - padding
               for a, b in product((setting_a, readout_a), (setting_b, readout_b))) == Q(13, 16)
    print("PASS causal slack 1/16, return slack 3/16, and cross-wing spacelike slack 13/16")


def check_joint_tolerance():
    raw = (9, 0, 1, 0)
    folded = tuple(Q(entry, dot(raw, raw)) for entry in quaternion_product(raw, raw))
    assert folded == (Q(40, 41), 0, Q(9, 41), 0)
    cap = Q(1, 4)
    assert abs(folded[2] / folded[0]) <= cap
    nominal_floor = Q(2, 5) * (7*(1-cap**2) - 2*cap) / (1+cap**2)
    assert nominal_floor == Q(194, 85)

    rotations = ((50, 0, 1, 0), (50, 0, -1, 0), (50, 1, 0, 0), (50, 0, 0, 1))
    nominal = ALICE_AXES + BOB_AXES
    axes = tuple(rotate(rotor, axis) for rotor, axis in zip(rotations, nominal, strict=True))
    assert all(dot(axis, axis) == 1 for axis in axes)
    chord_squared = tuple(sum((x-y)**2 for x, y in zip(axis, original, strict=True))
                          for axis, original in zip(axes, nominal, strict=True))
    assert chord_squared == (Q(4, 2501), Q(4, 2501), Q(36, 62525), Q(36, 62525))
    chord_cap = Q(1, 25)
    assert all(0 < length <= chord_cap**2 for length in chord_squared)
    alice_sum = bob_sum = 2 * chord_cap
    analyzer_loss = Q(3, 2) * (alice_sum + bob_sum) + alice_sum * bob_sum
    assert Q(3, 2)**2 > 2 and analyzer_loss == Q(154, 625)

    source_scale = alice_scale = bob_scale = Q(1, 2)
    source_error = alice_error = bob_error = Q(1, 1000)
    local_loss = ((1+alice_error)*(1+bob_error)*source_error
                  + Q(4, 5)*(alice_error+bob_error) + alice_error*bob_error)
    trace_bound = source_scale * alice_scale * bob_scale * local_loss
    reference_mass = source_scale * alice_scale * bob_scale * Q(16, 25)
    assert 0 < trace_bound < reference_mass == Q(2, 25)
    guarantee = nominal_floor - analyzer_loss - 8 * trace_bound / reference_mass
    assert guarantee == Q(2724644983, 1360000000) > 2

    # Each local reset channel adds its own scaled success probability.
    eps_a, eps_b = alice_scale * alice_error, bob_scale * bob_error
    assert alice_scale + eps_a < 1 and bob_scale + eps_b < 1
    source_mass = (1-source_error) * source_scale
    good = (1-source_error) * reference_mass
    reset = source_mass * (Q(4, 5)*(alice_scale*eps_b + bob_scale*eps_a) + eps_a*eps_b)
    mass = good + reset
    assert mass == Q(640959399, 8000000000) > reference_mass - trace_bound
    alice_mass = source_mass * (Q(4, 5)*alice_scale + eps_a)
    assert alice_mass == Q(800199, 4000000) and mass / alice_mass == Q(801, 2000)
    reference_score = -score(folded, axes[:2], axes[2:])
    actual_score = good * reference_score / mass
    assert actual_score == Q(5284067713792000, 2248738080395427) > guarantee
    print(f"PASS joint herald and analyzer errors, accepted score >= {guarantee} > 2")


def check_distributed_herald(probabilities):
    # Clock ticks with c=1. Each triple is (site, first tip, last tip).
    source, join = (16, -60, -59), (16, 64, 65)
    deliveries = ((0, -42, -41), (32, -42, -41))
    flags = ((0, -3, -1), (32, -3, -1))
    commits = ((0, 0, 1), (32, 0, 1))
    gates = ((0, 2, 4), (32, 2, 4))
    bell = ((0, 8, 11), (32, 36, 39))

    for delivery, flag, commit, gate, draw in zip(deliveries, flags, commits, gates, bell, strict=True):
        route = (source, delivery, flag, commit, gate, draw, join)
        assert all(finish[1]-start[2]-abs(finish[0]-start[0]) >= 1
                   for start, finish in zip(route[:-1], route[1:], strict=True))

    # A 1+1 dimensional causal diamond is a rectangle in null coordinates.
    alice, bob = bell
    u_gap = (bob[1]+bob[0]) - (alice[2]+alice[0])
    v_gap = (alice[1]-alice[0]) - (bob[2]-bob[0])
    assert (u_gap, v_gap) == (57, 1)

    def holder_window(site, draws):
        start = max(last + abs(site-x) + 1 for x, _, last in commits)
        finish = min(first - abs(site-x) - 1 for x, first, _ in draws)
        return start, finish

    assert holder_window(32, (bob,)) == (34, 35)
    assert holder_window(32, bell) == (34, -25)
    # Even a freely chosen common computation cannot use both raw flags
    # before Alice draws. Earliest common arrival, with zero padding, is 15.
    raw_common_start = flags[0][2] + (flags[1][0] - flags[0][0]) // 2
    assert raw_common_start == 15 > alice[1]

    coarse = Counter()
    for i, flag_a in enumerate(FLAGS):
        for j, flag_b in enumerate(FLAGS):
            coarse[flag_a[0] == 0, flag_b[0] == 0] += Q(probabilities[i][j], 400)
    assert tuple(coarse[h] for h in product((False, True), repeat=2)) == (Q(1, 25), Q(4, 25),
                                                                         Q(4, 25), Q(16, 25))

    distributed = Counter()
    comparator = Counter()
    correlators = []
    for x, y in product(BITS, repeat=2):
        axes_dot = dot(ALICE_AXES[x], BOB_AXES[y])
        ideal_law = {(a, b): Q(1-a*b*axes_dot, 4)
                     for a, b in product((-1, 1), repeat=2)}
        for gates_open, mass in coarse.items():
            if all(gates_open):
                for outcome, chance in ideal_law.items():
                    distributed[x, y, outcome] += mass * chance / 4
            else:
                distributed[x, y, None] += mass / 4
        comparator[x, y, None] = Q(9, 100)
        for outcome, chance in ideal_law.items():
            comparator[x, y, outcome] = Q(4, 25) * chance
        accepted = sum(distributed[x, y, outcome] for outcome in ideal_law)
        correlators.append(sum(a*b*distributed[x, y, (a, b)] for a, b in ideal_law) / accepted)
    assert distributed == comparator and len(distributed) == 20
    assert sum(distributed.values()) == 1
    assert sum(correlators[:3]) - correlators[3] == -Q(14, 5)
    print("PASS distributed local gates, strict spacelike intervals and all 20 completed record atoms")



def check_common_decoder_region(probabilities):
    releases = ((-36, 0), (-36, 32))
    deadlines = ((2, 0), (30, 32))
    padding = 1
    starts = (max(t-x+padding for t, x in releases),
              max(t+x+padding for t, x in releases))
    stops = (min(t-x-padding for t, x in deadlines),
             min(t+x-padding for t, x in deadlines))
    assert (starts, stops) == ((-35, -3), (-3, 1))

    def centers(duration):
        start_u, start_v = starts
        stop_u, stop_v = stops
        if min(stop_u-start_u, stop_v-start_v) < duration:
            return None
        lower = max(3 + duration/2, (start_v-stop_u+duration)/2)
        upper = min(17 - duration/2, (stop_v-start_u-duration)/2)
        return (lower, upper) if lower <= upper else None

    assert centers(Q(4)) == (5, 15)
    assert centers(Q(65, 16)) is None
    all_slacks = []
    clearance = []
    for x, v, duration in product((5, 15), (Q(-11, 4), Q(-9, 4)), (2, 3)):
        start = v - x
        incoming = [start-t-abs(x-site)-padding for t, site in releases]
        outgoing = [t-start-duration-abs(x-site)-padding for t, site in deadlines]
        all_slacks.append(incoming + outgoing)
        clearance.append(min(x-Q(duration, 2)-3, 17-x-Q(duration, 2)))
    # Each slack is affine on this box, so its minimum is at a corner.
    assert list(map(min, zip(*all_slacks, strict=True))) == [
        Q(9, 4), Q(1, 4), Q(1, 4), Q(25, 4)]
    assert min(clearance) == Q(1, 2)

    source, join = (16, -97, -96), (16, 64, 65)
    delivery = ((0, -79, -78), (32, -79, -78))
    flags = ((0, -40, -38), (32, -40, -38))
    commitments = ((0, -37, -36), (32, -37, -36))
    decoder = (10, Q(-25, 2), Q(-19, 2))
    gates = ((0, 2, 4), (32, 30, 32))
    settings = ((0, 8, 11), (32, 36, 39))
    for values in zip(delivery, flags, commitments, gates, settings, strict=True):
        delivered, flag, commit, gate, setting = values
        route = (source, delivered, flag, commit, decoder, gate, setting, join)
        assert all(finish[1]-start[2]-abs(finish[0]-start[0]) >= padding
                   for start, finish in zip(route[:-1], route[1:], strict=True))
    alice, bob = settings
    assert ((bob[1]+bob[0])-(alice[2]+alice[0]),
            (alice[1]-alice[0])-(bob[2]-bob[0])) == (57, 1)
    q_accepted = sum(Q(probabilities[i][j], 400)
                     for i, a in enumerate(FLAGS) for j, b in enumerate(FLAGS)
                     if a[0] == b[0] == 0)
    assert q_accepted == Q(16, 25)
    assert score((1, 0, 0, 0)) == -Q(14, 5)
    print("PASS finite common decoder, strict padded slacks and four-tick capacity")
    return q_accepted


def check_coherent_route_readout(p):
    def edge(first, second):
        assert dot(first, first) == dot(second, second) == 1
        assert dot(first, second) > -1
        return (1 + dot(first, second),) + cross(first, second)

    marks = {"a":(0,0,1), "b":(1,0,0), "c":(0,Q(3,5),Q(4,5))}
    routes = {"ref":"aca", "plus":"abca", "minus":"acba"}
    raw = {}
    for label, route in routes.items():
        q = (1,0,0,0)
        norm = 1
        for l,r in zip(route,route[1:]):
            e = edge(marks[l],marks[r])
            norm *= dot(e,e)
            q = quaternion_product(e, q)
        assert dot(q,q)==norm
        raw[label]=q
        assert q[0]>0
    assert raw["ref"] == (Q(18,5),0,0,0)
    assert raw["plus"] == (Q(18,5),0,0,Q(6,5))
    assert raw["minus"] == (Q(18,5),0,0,-Q(6,5))
    # Each loop is a positive multiple of (3,0,0,+/-1).
    # Positive normalization gives U=(3I -/+ i Z)/sqrt(10).
    signs = (1,-1)
    pairs = tuple(product(signs, repeat=2))
    def eigen(label,z):
        q=raw[label]
        scale=q[0]/3
        assert scale>0 and q[1:3]==(0,0)
        return q[0]/scale,-z*q[3]/scale

    def tables(assignment, coherent):
        result=[]
        for basis in ("X","Y"):
            row=[]
            for z,o in pairs:
                u,v=(eigen(label,z) for label in assignment)
                assert dot(u,u)==dot(v,v)==10
                analyzer=(o,0) if basis=="X" else (0,-o)
                # Spin sector probability 1/2, two Hadamard factors squared
                # give 1/4, and the common loop norm square is 10.
                amplitude = add_terms((u, multiply(analyzer, v)))
                mass=dot(amplitude,amplitude) if coherent else dot(u,u)+dot(v,v)
                row.append(p*mass/80)
            result.append(tuple(row)+(1-p,))
        return tuple(result)

    coherent=tables(("plus","minus"),True)
    swapped=tables(("minus","plus"),True)
    mixture=tables(("plus","minus"),False)
    assert mixture==tables(("minus","plus"),False)
    expected=(((36,4,36,4,45),(32,8,8,32,45)),
              ((36,4,36,4,45),(8,32,32,8,45)),
              ((20,20,20,20,45),(20,20,20,20,45)))
    for rows, target in zip((coherent,swapped,mixture),expected,strict=True):
        assert all(sum(row)==1 and min(row)>=0 for row in rows)
        assert tuple(tuple(125*x for x in row) for row in rows)==target

    def moments(rows,z):
        # Both basis rows have the same occupied spin-sector mass p/2.
        offset=0 if z==1 else 2
        out=[]
        for row in rows:
            a,b=row[offset:offset+2]
            assert a+b==p/2
            out.append((a-b)/(a+b))
        return tuple(out)

    for s,t in ((1,coherent),(-1,swapped)):
        m={z:moments(t,z) for z in signs}
        assert m=={z:(Q(4,5),s*z*Q(3,5)) for z in signs}
        assert all(dot(v,v)==1 for v in m.values())
        assert multiply(m[-1],conjugate(m[1]))==(Q(7,25),-s*Q(24,25))
        for z in signs:
            order=("plus","minus") if s==1 else ("minus","plus")
            u,v=(eigen(label,z) for label in order)
            assert tuple(Q(x,10) for x in multiply(conjugate(u),v))==m[z]
    assert all(moments(mixture,z)==(0,0) for z in signs)

    def tv(a,b):
        return sum(abs(x-y) for x,y in zip(a,b,strict=True))/2

    def signed_score(rows):
        return sum(z*o*x for (z,o),x in zip(pairs,rows[1][:4],strict=True))/2

    for rows in (coherent,swapped):
        distances=tuple(tv(r,m) for r,m in zip(rows,mixture,strict=True))
        assert distances==(Q(32,125),Q(24,125)) and sum(distances)/2==Q(28,125)
        assert sum(rows[1][i] for i in (0,2))==p/2
    assert tv(coherent[1],swapped[1])==Q(48,125)
    assert tuple(signed_score(rows) for rows in (coherent,swapped,mixture))==(Q(24,125),-Q(24,125),0)
    # Unobserved orthogonal tags kill the cross block. Identity gates
    # with a spin-dependent unit overlap can imitate the coherent moments.
    def rows_from_overlap(relative, overlap):
        lower={z:multiply(relative[z],overlap[z]) for z in signs}
        return tuple(tuple(p*(1+o*lower[z][basis])/4 for z,o in pairs)+(1-p,)
                     for basis in (0,1))

    unit=dict.fromkeys(signs,(Q(1),Q(0)))
    orthogonal=dict.fromkeys(signs,(Q(0),Q(0)))
    for rows in (coherent,swapped):
        phase={z:moments(rows,z) for z in signs}
        assert rows_from_overlap(phase,unit)==rows
        assert rows_from_overlap(phase,orthogonal)==mixture
        assert rows_from_overlap(unit,phase)==rows
        half=dict.fromkeys(signs,(Q(1,2),Q(0)))
        partial=rows_from_overlap(phase,half)
        assert all(2*x==y+m for row,ideal,control in zip(partial,rows,mixture,strict=True)
                   for x,y,m in zip(row,ideal,control,strict=True))
    # A purely spin-odd phase can hide from both unconditioned path quadratures.
    odd={z:(0,z) for z in signs}
    odd_rows=rows_from_overlap(odd,unit)
    assert odd_rows!=mixture
    assert all(tuple(sum(row[i] for i in (o,o+2)) for o in (0,1))==(p/2,p/2)
               for row in odd_rows)
    print("PASS positive route lifts, amplitude-derived rows, conjugation, dephasing and scores")
    return coherent, swapped, mixture


def completed_quadrature_rows(p, sectors):
    """Return the two five-atom laws conditional on the scheduled basis.

    Each sector supplies two nonnegative survival amplitudes and the
    normalized complex overlap, in the order z=+1, z=-1.
    """
    assert 0 <= p <= 1
    assert len(sectors) == 2
    for a, b, overlap in sectors:
        assert 0 <= a <= 1 and 0 <= b <= 1
        assert dot(overlap, overlap) <= 1
    rows = []
    for basis in (0, 1):
        outcomes = tuple(
            Q(p, 8) * (a*a + b*b + 2*outcome*a*b*overlap[basis])
            for a, b, overlap in sectors for outcome in (1, -1)
        )
        rows.append(outcomes + (1 - sum(outcomes),))
    assert all(min(row) >= 0 and sum(row) == 1 for row in rows)
    assert rows[0][-1] == rows[1][-1]
    return tuple(rows)


def signed_quadratures(rows):
    # The fifth atom and the other spin sector both contribute zero.
    return tuple(tuple(row[index] - row[index + 1] for row in rows)
                 for index in (0, 2))


def quadrature_orientation(moments):
    (x_plus, y_plus), (x_minus, y_minus) = moments
    return y_plus*x_minus - x_plus*y_minus


def ideal_overlap(assignment, spin):
    return Q(4, 5), Q(3*assignment*spin, 5)


def check_phase_invariant_quadratures(p, pinned_rows):
    ideal_orientation = (p/2)**2 * Q(24, 25)
    assert ideal_orientation == Q(1536, 15625)
    for assignment, target in zip((1, -1), pinned_rows[:2], strict=True):
        sectors = tuple((1, 1, ideal_overlap(assignment, z)) for z in (1, -1))
        rows = completed_quadrature_rows(p, sectors)
        assert rows == target
        assert quadrature_orientation(signed_quadratures(rows)) == assignment*ideal_orientation
    diagonal = completed_quadrature_rows(p, ((1, 1, ZERO), (1, 1, ZERO)))
    assert diagonal == pinned_rows[2]
    assert quadrature_orientation(signed_quadratures(diagonal)) == 0
    print("PASS phase-invariant signed determinants +/-1536/15625 and diagonal control")

    fixtures = (
        (1, (Q(3, 5), Q(4, 5)), (Q(3, 4), Q(1, 2)), Q(9, 20), Q(576, 15625)),
        (-1, (Q(3, 10), -Q(2, 5)), (Q(1), Q(1, 2)), Q(13, 25), -Q(192, 15625)),
    )
    for assignment, gain, (a, b), retained, expected in fixtures:
        plus = multiply(gain, ideal_overlap(assignment, 1))
        minus = multiply(gain, ideal_overlap(assignment, -1))
        sectors = ((1, a, plus), (b, 1, minus))
        rows = completed_quadrature_rows(p, sectors)
        moments = signed_quadratures(rows)
        assert tuple(row[-1] for row in rows) == (1 - retained,)*2
        assert moments == ((p/2*a*plus[0], p/2*a*plus[1]),
                           (p/2*b*minus[0], p/2*b*minus[1]))
        assert quadrature_orientation(moments) == expected
        assert expected == assignment*ideal_orientation*a*b*dot(gain, gain)

        # Check a deterministic TV sign certificate on the completed laws.
        tv_cap = Q(1, 100)
        thinned = completed_quadrature_rows((1 - tv_cap)*p, sectors)
        for row, other in zip(rows, thinned, strict=True):
            tv = sum(abs(x - y) for x, y in zip(row, other, strict=True))/2
            assert tv == tv_cap*retained <= tv_cap
        coordinate_cap = 2*tv_cap
        error = coordinate_cap*sum(abs(x) for vector in moments for x in vector)
        error += 2*coordinate_cap**2
        actual_error = abs(quadrature_orientation(signed_quadratures(thinned)) - expected)
        assert actual_error <= error < abs(expected)
    print("PASS arbitrary common phase factor, unequal route erasures and TV sign certificate")

    # Reproduce the rational calibration bound using a sector-dependent error.
    gain_floor, epsilon = Q(4, 5), Q(1, 10)
    sector_bound = Q(24, 25)*gain_floor**2 - 2*gain_floor*epsilon - epsilon**2
    margin = (p/2)**2 * sector_bound/2
    assert margin == Q(8888, 390625)
    for assignment in (1, -1):
        plus = (Q(16, 25), assignment*(Q(12, 25) - epsilon))
        minus = (plus[0], -plus[1])
        rows = completed_quadrature_rows(p, ((1, 1, plus), (Q(1, 2), 1, minus)))
        assert rows[0][-1] == 1 - Q(13, 25)
        assert assignment*quadrature_orientation(signed_quadratures(rows)) >= margin
    print("PASS calibrated signed margin >= 8888/390625 per assignment")

    coherent_plus, coherent_minus = (ideal_overlap(1, z) for z in (1, -1))
    lost_arm = completed_quadrature_rows(p, ((0, 1, coherent_plus), (1, 1, coherent_minus)))
    assert lost_arm[0][-1] == 1 - Q(12, 25)
    assert quadrature_orientation(signed_quadratures(lost_arm)) == 0
    aligned = (Q(4, 5), 0)
    at_calibration_threshold = completed_quadrature_rows(p, ((1, 1, aligned),)*2)
    assert quadrature_orientation(signed_quadratures(at_calibration_threshold)) == 0

    assert pinned_rows[0][0] == pinned_rows[1][0]
    y_only = tuple(
        completed_quadrature_rows(p, tuple(
            (1, 1, multiply((0, 1), ideal_overlap(assignment, z))) for z in (1, -1)
        ))[1]
        for assignment in (1, -1)
    )
    assert y_only[0] == y_only[1]

    # Select after the outcome on the diagonal control. Even sector-resolved
    # retention is matched between bases, while the two signs are fabricated.
    for assignment in (1, -1):
        masks = ((True, False, True, False),
                 tuple(z*o == assignment for z, o in product((1, -1), repeat=2)))
        selected = []
        for row, mask in zip(diagonal, masks, strict=True):
            kept = tuple(mass if keep else 0 for mass, keep in zip(row[:4], mask, strict=True))
            selected.append(kept + (1 - sum(kept),))
        assert tuple(row[-1] for row in selected) == (1 - p/2,)*2
        assert all(sum(row[:2]) == sum(row[2:4]) == p/4 for row in selected)
        assert quadrature_orientation(signed_quadratures(selected)) == assignment*Q(32, 625)
    print("PASS loss and calibration boundaries, one-quadrature ambiguity and selective erasure spoof")


def check_relative_gain_calibration(p):
    radius = Q(24, 25)
    gain_plus = (Q(3, 5), Q(4, 5))
    survival_factor = (p/2)**2
    margin = survival_factor/2 * Q(9, 10)**2 * (radius - Q(1, 4))
    assert margin == Q(11502, 390625)
    for assignment in (1, -1):
        normal = (radius, Q(-7*assignment, 25))
        assert dot(normal, normal) == 1
        plus = multiply(ideal_overlap(assignment, 1), gain_plus)
        for distance in (Q(1, 4), radius, Q(49, 50), Q(1)):
            offset = tuple(-distance*part for part in normal)
            ratio = (1 + offset[0], offset[1])
            assert dot(offset, offset) == distance**2
            assert dot(ratio, ratio) <= 1
            gain_minus = multiply(gain_plus, ratio)
            minus = multiply(ideal_overlap(assignment, -1), gain_minus)
            rows = completed_quadrature_rows(p, ((1, 1, plus), (1, 1, minus)))
            orientation = quadrature_orientation(signed_quadratures(rows))
            assert assignment*orientation == survival_factor * (radius - distance)
            if distance == radius:
                assert ratio == (Q(49, 625), Q(168*assignment, 625))
                assert dot(ratio, ratio) == Q(7, 25)**2
    print("PASS relative gain disk, sharp radius 24/25 in both assignments and calibrated margin")


def check_fixed_sample_projection(p):
    # This model attains the signal mean floor at total retention 13/25.
    anchor = (Q(47, 50), Q(-4, 50))
    offset = (anchor[0] - 1, anchor[1])
    assert dot(offset, offset) == Q(1, 10)**2
    gain_minus = tuple(Q(9, 10)*part for part in anchor)
    plus = multiply(ideal_overlap(1, 1), anchor)
    minus = multiply(ideal_overlap(1, -1), gain_minus)
    edge_rows = completed_quadrature_rows(p, ((Q(1, 2), 1, plus), (1, 1, minus)))
    assert 1 - edge_rows[1][-1] == Q(13, 25)
    outcome_plus, outcome_minus = edge_rows[1][:2]
    occupancy = (outcome_plus + outcome_minus)/2
    mean = (outcome_plus - outcome_minus)/2
    assert occupancy == Q(1, 10) and mean == Q(1, 25)
    assert quadrature_orientation(signed_quadratures(edge_rows)) >= Q(11502, 390625)

    common_gain = (Q(4, 5), Q(-3, 5))
    plus = multiply(ideal_overlap(1, 1), common_gain)
    minus = multiply(ideal_overlap(1, -1), common_gain)
    rows = completed_quadrature_rows(p, ((1, 1, plus), (1, 1, minus)))
    moments = signed_quadratures(rows)
    assert moments[0][1] == 0
    assert quadrature_orientation(moments) == Q(1536, 15625)

    tilt = Q(9, 8)
    even = (tilt + 1/tilt)/2 - 1
    odd = (tilt - 1/tilt)/2
    occupancy_cap = p*2/8
    assert occupancy_cap == Q(4, 25)
    null_mgf = 1 + occupancy_cap*even
    signal_mgf = null_mgf - mean*odd
    assert (even, odd) == (Q(1, 144), Q(17, 144))
    assert (null_mgf, signal_mgf) == (Q(901, 900), Q(3587, 3600))
    attempts, cutoff = 3700, 74
    false_positive = null_mgf**attempts / tilt**cutoff
    false_negative = signal_mgf**attempts * tilt**cutoff
    assert false_positive < Q(9981, 1_000_000) < Q(1, 100)
    assert false_negative < Q(9379, 1_000_000) < Q(1, 100)
    print("PASS anchored Y projection, common phase obstruction and exact 3700-attempt bounds")
    return edge_rows


SPARSE_DESIGN = (1662, 132, 80)


def sparse_projection_score(basis, outcome):
    """Score a paid atom in the ordered assignment, with None for erasure."""
    if basis == "Y" and outcome is not None and outcome[0] == 1:
        return outcome[1]
    return 0


def capped_sparse_projection(records):
    """Replay the preregistered decision and return (positive, paid count)."""
    cap, needed, threshold = SPARSE_DESIGN
    records = iter(records)
    informative = positive = 0
    for paid in range(1, cap + 1):
        try:
            basis, outcome = next(records)
        except StopIteration:
            raise ValueError("missing paid record before the stopping rule") from None
        score = sparse_projection_score(basis, outcome)
        informative += abs(score)
        positive += score == 1
        if informative == needed:
            return positive >= threshold, paid
    return False, cap


def binomial_upper(n, k, probability):
    """Exact probability of at least k successes in n binomial trials."""
    if k <= 0:
        return Q(1)
    if k > n:
        return Q(0)
    a, d = probability.numerator, probability.denominator
    below = sum(comb(n, j) * a**j * (d - a)**(n - j) for j in range(k))
    return 1 - Q(below, d**n)


def check_capped_sparse_projection(p, edge_rows):
    cap, needed, threshold = SPARSE_DESIGN
    outcomes = (*product((1, -1), repeat=2), None)

    def score_law(rows):
        masses = dict.fromkeys((1, -1, 0), Q(0))
        for basis, row in zip(("X", "Y"), rows, strict=True):
            for outcome, mass in zip(outcomes, row, strict=True):
                masses[sparse_projection_score(basis, outcome)] += mass/2
        return masses[1], masses[-1], masses[0]

    diagonal = completed_quadrature_rows(p, ((1, 1, ZERO),)*2)
    assert score_law(diagonal) == (Q(2, 25), Q(2, 25), Q(21, 25))
    assert tuple(row[-1]/2 for row in edge_rows) == (Q(6, 25),)*2
    assert score_law(edge_rows) == (Q(7, 100), Q(3, 100), Q(9, 10))
    print("PASS sparse projection of ten raw atoms, including both erasures of mass 6/25")

    # Selective post-outcome loss on diagonal control spoofs the edge score.
    spoof = []
    for row, removed in zip(diagonal, ((3, 3), (1, 5)), strict=True):
        a, b = (Q(n, 50) for n in removed)  # Convert joint removals to basis rows.
        spoof.append((row[0] - a, row[1] - b, *row[2:4], row[4] + a + b))
    assert tuple(row[-1]/2 for row in spoof) == (Q(6, 25),)*2
    assert all(sum(row[:2]) == Q(1, 5) for row in spoof)
    assert score_law(spoof) == score_law(edge_rows)

    plus, minus = ("Y", (1, 1)), ("Y", (1, -1))
    zeroes = [("X", None), ("Y", None), ("X", (1, 1)), ("Y", (-1, 1))]
    padding = (zeroes * cap)[:cap - needed]
    borderline = [plus]*threshold + [minus]*(needed - threshold)
    assert capped_sparse_projection(padding + borderline + [minus]) == (True, cap)
    assert capped_sparse_projection(padding + borderline[1:] + [minus]) == (False, cap)
    assert capped_sparse_projection(padding + borderline[:-1] + [("Y", None)]) == (False, cap)
    assert capped_sparse_projection(borderline + [minus]) == (True, needed)

    fair_sign_tail = binomial_upper(needed, threshold, Q(1, 2))
    signal_sign_tail = binomial_upper(needed, threshold, Q(7, 10))
    alpha = binomial_upper(cap, needed, Q(4, 25)) * fair_sign_tail
    beta = 1 - binomial_upper(cap, needed, Q(1, 10)) * signal_sign_tail
    previous_beta = 1 - binomial_upper(cap - 1, needed, Q(1, 10)) * signal_sign_tail
    assert alpha < Q(9216, 10**6) < Q(1, 100)
    assert Q(9958220176, 10**12) < beta < Q(9958220177, 10**12) < Q(1, 100)
    assert Q(1, 100) < Q(10001953608, 10**12) < previous_beta < Q(10001953609, 10**12)
    assert needed/Q(1, 10) == 1320

    # Equal selected survivals 1/2 give q=2/25, w=3/4 at the anchor edge.
    direct_rate = Q(2, 25)
    direct_beta = 1 - binomial_upper(cap, needed, direct_rate)*binomial_upper(
        needed, threshold, Q(3, 4))
    assert direct_beta > Q(1, 100)
    assert 1 - binomial_upper(2082, needed, direct_rate)*signal_sign_tail < Q(9970, 10**6)

    # Budget for a generic calibration/transfer failure counted as a miss.
    remaining_budget = (Q(1, 100) - beta)/(1 - beta)
    assert Q(42, 10**6) < remaining_budget < Q(43, 10**6)
    print("PASS sparse cap 1662/132/80, exact errors, 1661 failure and E_signal[paid] <= 1320")
    print("PASS direct-only counterexample at 1662 and generic signal calibration budget (42,43) ppm")


def check_coherent_route_schedule():
    A=(0,0)
    a,b,c=(32,0),(Q(65,2),0),(32,Q(1,2))
    slots={
     "src":(-97,-96,(16,0)), "AND":(-Q(25,2),-Q(19,2),(10,0)),
     "launch":(Q(129,4),Q(259,8),a), "early_b":(Q(133,4),Q(267,8),b),
     "early_c":(Q(133,4),Q(267,8),c), "late_b":(Q(137,4),Q(275,8),b),
     "late_c":(Q(137,4),Q(275,8),c), "return":(Q(141,4),Q(283,8),a),
     "basis":(Q(285,8),Q(287,8),a), "readA":(8,11,A), "readB":(36,39,a),
     "match":(64,65,(16,0))}
    chains=[]
    for wing,site,gate in (("A",A,(2,4)),("B",a,(30,32))):
        delivery,flag,commit,g=("deliver"+wing,"flag"+wing,"commit"+wing,"gate"+wing)
        slots.update({delivery:(-79,-78,site),flag:(-40,-38,site),
                      commit:(-37,-36,site),g:(*gate,site)})
        chains.append(("src",delivery,flag,commit,"AND",g))
    triangles=(("launch","early_b","late_c","return"),
               ("launch","early_c","late_b","return"))
    route_chains=triangles+(("launch","late_c","return"),)
    chains.extend(route_chains)
    chains.extend((("gateA","readA","match"),("gateB","launch"),
                   ("return","basis","readB","match")))
    edges={leg for chain in chains for leg in zip(chain,chain[1:])}
    assert len(edges)==23

    def leg(l,r):
        _,end,x=slots[l]
        start,_,y=slots[r]
        return start-end,sum((u-v)**2 for u,v in zip(x,y,strict=True))

    for start,end,(x,y) in slots.values():
        half=Q(end-start,2)
        assert -100<start<end<68 and -2<x-half<=x+half<35 and -2<y-half<=y+half<2
    for l,r in edges:
        dt,d2=leg(l,r)
        assert dt>=Q(1,8) and (dt-Q(1,8))**2>=d2
    assert leg("basis","readB")==(Q(1,8),0)
    for route in triangles:
        gaps=[leg(l,r) for l,r in zip(route,route[1:])]
        assert all(dt==Q(7,8) for dt,d2 in gaps)
        assert min(dt*dt-d2 for dt,d2 in gaps)==Q(17,64)
    for l,r,distance in (("commitA","AND",10),("commitB","AND",22),
                         ("AND","gateA",10),("AND","gateB",22)):
        assert leg(l,r)[1]==distance**2
    assert tuple(leg(l,r)[0]-d-1 for l,r,d in (("commitA","AND",10),
     ("commitB","AND",22),("AND","gateA",10),("AND","gateB",22)))==(Q(25,2),Q(1,2),Q(1,2),Q(33,2))
    assert slots["readB"][0]+a[0]-slots["readA"][1]==57
    assert slots["readA"][0]-(slots["readB"][1]-a[0])==1
    for name in set().union(*map(set,route_chains),{"basis","readB"}):
        start,end,(x,y)=slots[name]
        assert end-x<=7 and start+x>11
    for route in route_chains:
        for l,r in zip(route,route[1:]):
            _,end,(x,_) = slots[l]
            start,_,(y,_) = slots[r]
            # Each endpoint lies within the open spacelike strip of Alice's
            # readout, which is convex and hence includes the connector.
            assert max(end-x,start-y)<8 and min(end+x,start+y)>11
    crossings=[]
    for l,r in (("early_b","late_c"),("early_c","late_b")):
        _,end,x=slots[l]
        start,_,y=slots[r]
        crossings.append((Q(end+start,2),)+tuple(Q(u+v,2) for u,v in zip(x,y,strict=True)))
    assert crossings==[(Q(541,16),Q(129,4),Q(1,4))]*2
    print("PASS 23 fixed causal links, 1/8 slack, 17/64 triangle margin, crossing, decoder and readout gaps")

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    probabilities = check_herald()
    check_transport()
    check_schedule()
    check_joint_tolerance()
    check_distributed_herald(probabilities)
    accepted = check_common_decoder_region(probabilities)
    folded_rows = check_coherent_route_readout(accepted)
    check_coherent_route_schedule()
    check_phase_invariant_quadratures(accepted, folded_rows)
    check_relative_gain_calibration(accepted)
    edge_rows = check_fixed_sample_projection(accepted)
    check_capped_sparse_projection(accepted, edge_rows)
