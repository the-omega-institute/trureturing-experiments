"""Reconstruct the native gate language and replay fixed rational witnesses."""
from collections import deque
from fractions import Fraction as Q
from itertools import product


N = range(4)
GRID = 10**1050
SEED = (2, 1, 1, -2)
CAP = Q(2799, 1000)


def mat(function):
    return tuple(tuple(function(i, j) for j in N) for i in N)


def trans(matrix):
    return tuple(zip(*matrix))


def dot(left, right):
    return sum(x*y for x, y in zip(left, right, strict=True))


def mm(left, right):
    columns = trans(right)
    return mat(lambda i, j: dot(left[i], columns[j]))


def rotate(frame, matrix):
    return mm(mm(frame, matrix), trans(frame))


def divide_exact(matrix, divisor):
    assert all(value % divisor == 0 for row in matrix for value in row)
    return mat(lambda i, j: matrix[i][j] // divisor)


IDENTITY = mat(lambda i, j: int(i == j))
DOUBLE_I = mat(lambda i, j: 2*IDENTITY[i][j])
KLEIN = ((1, 1, 1, 1), (1, -1, 1, -1),
         (1, -1, -1, 1), (1, 1, -1, -1))


def hamilton(left, right):
    answer = [0]*4
    for i, j in product(N, repeat=2):
        answer[i ^ j] += KLEIN[i][j]*left[i]*right[j]
    return tuple(answer)


def conjugate(value):
    return (value[0], *(-x for x in value[1:]))


def doubled_gate(left, right):
    cols = [hamilton(conjugate(hamilton(hamilton(left, b), conjugate(right))),
                     IDENTITY[1]) for b in IDENTITY]
    return divide_exact(trans(cols), 2)


QUBITS = tuple((1, *s) for s in product((-1, 1), repeat=3))
GATE = {(i, j): doubled_gate(a, b) for (i, a), (j, b) in
        product(enumerate(QUBITS), repeat=2)}


def pauli(flip, phase):
    return mat(lambda i, j: (-1)**((j & phase).bit_count()) if i == j ^ flip else 0)


ARM_L, ARM_R, ARM_A, ARM_B = pauli(2, 1), pauli(1, 2), pauli(0, 3), pauli(3, 0)
CENTER = mm(ARM_L, ARM_R)
BELL = mat(lambda i, j: ARM_L[i][j] + ARM_R[i][j] + ARM_A[i][j] - ARM_B[i][j])
ROWS = ((pauli(0, 1), pauli(0, 2), ARM_A),
        (pauli(2, 0), pauli(1, 0), ARM_B),
        (ARM_L, ARM_R, CENTER))


def retained(frame):
    hits = tuple(r for r, axes in enumerate(ROWS)
                 if all(all(a[i][j] == 0 for i, j in product(N, repeat=2) if i != j)
                        for a in (rotate(frame, axis) for axis in axes)))
    row, = hits
    for r, axes in enumerate(ROWS):
        if r != row:
            assert all(all(image[i][i] == 0 for i in N)
                       for image in (rotate(frame, axis) for axis in axes))
    return row


def compose(a, b):
    return divide_exact(mm(a, b), 2)


def bell_form(frame):
    pullback = divide_exact(rotate(trans(frame), BELL), 4)
    axes = ARM_L, ARM_R, ARM_A, ARM_B, CENTER
    coeff = [sum(dot(row, source) for row, source in zip(pullback, axis)) for axis in axes]
    assert all(value % 4 == 0 for value in coeff)
    left, right, a, b, z = (value//4 for value in coeff)
    return left + right, a, -b, z


def native_language(table):
    assert len(set(GATE.values())) == 64
    assert all(rotate(g, IDENTITY) == mat(lambda i, j: 4*IDENTITY[i][j]) for g in GATE.values())
    symbols, edges = {DOUBLE_I: retained(DOUBLE_I)}, {}
    pending = deque([DOUBLE_I])
    while pending:
        frame = pending.popleft()
        ends = (set(), set(), set())
        for gate in GATE.values():
            child = compose(gate, frame)
            if child not in symbols:
                symbols[child] = retained(child)
                pending.append(child)
            ends[symbols[child]].add(child)
        edges[frame] = ends
    assert len(symbols) == 576

    initial = frozenset({DOUBLE_I})
    labels = {initial: 0}
    pending = deque([initial])
    tag10_forms = set()
    while pending:
        endpoints = pending.popleft()
        label = labels[endpoints]
        if label == 10:
            tag10_forms.update(tuple(map(abs, bell_form(frame))) for frame in endpoints)
        for r, tag in enumerate(table[label]):
            target = frozenset().union(*(edges[frame][r] for frame in endpoints))
            assert target
            if target not in labels:
                labels[target] = tag
                pending.append(target)
            assert labels[target] == tag
    assert len(labels) == 24 and set(labels.values()) == set(range(16))
    assert tag10_forms == {(2, 1, 1, 0), (0, 1, 1, 0), (1, 0, 0, 1)}
    for address, signs, axis in (((0, 0), (-1, 1, -1, 1), ARM_A),
                                 ((0, 1), (1, 1, -1, -1), ARM_R),
                                 ((0, 1), (1, -1, 1, -1), ARM_L),
                                 ((1, 0), (1, -1, -1, 1), ARM_B)):
        assert divide_exact(rotate(trans(GATE[address]),
                                   mat(lambda i, j: signs[i] if i == j else 0)), 4) == axis
    return symbols, {"gates": len(GATE), "frames": len(symbols), "address_edges": len(symbols)*len(GATE),
                     "subsets": len(labels), "tag10_absolute_forms": sorted(tag10_forms)}


def ceil(n, d):
    return -((-n)//d)


def enclose(point):
    n, d = point.numerator*GRID, point.denominator
    return n//d, ceil(n, d)


def isum(values):
    low = high = 0
    for a, b in values:
        low += a
        high += b
    return low, high


def scale(interval, factor, divisor=1):
    a, b = sorted((factor*interval[0], factor*interval[1]))
    return a//divisor, ceil(b, divisor)


def multiply(a, b):
    corners = [x*y for x, y in product(a, b)]
    return min(corners)//GRID, ceil(max(corners), GRID)


def divide(a, b):
    assert b[0] > 0
    corners = [(GRID*x, y) for x, y in product(a, b)]
    return min(x//y for x, y in corners), max(ceil(x, y) for x, y in corners)


def export(interval, digits):
    unit = GRID//10**digits
    endpoints = interval[0]//unit, ceil(interval[1], unit)
    def decimal(value):
        sign = "-" if value < 0 else ""
        whole, part = divmod(abs(value), 10**digits)
        return f"{sign}{whole}.{part:0{digits}d}"
    return tuple(map(decimal, endpoints))


def witness(retention, gates):
    c = Q(retention)
    state = mat(lambda i, j: enclose(Q(SEED[i]*SEED[j], 10)))
    least = (GRID, GRID)
    minimum_beat = 0
    for beat, gate in enumerate(gates, 1):
        rotated = mat(lambda i, j: scale(isum(scale(state[a][b], gate[i][a]*gate[j][b])
                                              for a, b in product(N, repeat=2)), 1, 4))
        pinch = mat(lambda i, j: rotated[i][j] if i == j else
                    scale(rotated[i][j], c.numerator, c.denominator))
        squared = mat(lambda i, j: isum(multiply(pinch[i][k], pinch[k][j]) for k in N))
        trace = isum(squared[i][i] for i in N)
        assert trace[0] > 0
        if trace[0] < least[0]:
            least, minimum_beat = trace, beat
        state = mat(lambda i, j: divide(squared[i][j], trace))
        assert sum(state[i][i][0] for i in N) <= GRID <= sum(state[i][i][1] for i in N)
    margin = isum([scale(enclose(CAP), -1)] +
                  [scale(state[i][j], BELL[j][i]) for i, j in product(N, repeat=2)])
    return {"weights": [c.denominator, c.numerator], "margin": export(margin, 45),
            "min_trace": export(least, 45), "min_trace_beat": minimum_beat}


def strictness_example():
    c, s, y = Q("0.819203874918220000"), Q(21, 25), Q(2, 5)
    low, high = Q(1, 10), Q(11, 100)
    anisotropy = 1-y+c*c*y
    eta, q = c*c*y/anisotropy, 4*s/(1+s)**2*anisotropy
    def v(ratio):
        return (ratio+s*y/ratio)/(1+s)
    assert (low/high)**2 > s*y
    v_min, v_max = v(low/high), v(high/low)
    t_at_low = low*low*(1+s*y)/(1+s)
    t_at_high = high*high*(1+s*y)/(1+s)
    trace = (t_at_low**2 + q*low**4*eta)/(1+q)
    magnitude = t_at_high*high*high
    lower = magnitude*(v_min+q*eta/v_max)/(1+q)
    assert Q("0.00004262") < trace < Q("0.00004263")
    assert Q("0.00005959") < lower < Q("0.00005960")
    return {"trace": export(enclose(trace), 30), "magnitude": export(enclose(magnitude), 30),
            "necessary_trace_floor": export(enclose(lower), 30)}
