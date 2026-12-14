"""Certify the fixed rooted 122 witness with exact outward integer arithmetic."""
import argparse
from collections import deque
from fractions import Fraction
from functools import cache
import json
from pathlib import Path
from runpy import run_path

REPLAY = Path(__file__).resolve().parents[3]
prep, lang, pauli = (run_path(str(REPLAY / f"ch39-{name}.py")) for name in (
    "folded-pell-preparation", "folded-pell-native-language", "rational-chsh-cutoff",
))
N = range(4)
S = 10**1200
OUTPUT_DIGITS = 32
CAP = Fraction(2799, 1000)
HIGH = Fraction("0.819203874918221340")
LOW = Fraction("0.819203874918221339")


def matrix(function):
    return tuple(tuple(function(i, j) for j in N) for i in N)


def transpose(a):
    return tuple(zip(*a))


def multiply(a, b):
    return matrix(lambda i, j: sum(a[i][k]*b[k][j] for k in N))


def conjugate(a, gate):
    return multiply(multiply(gate, a), transpose(gate))


def scale(a, n):
    return matrix(lambda i, j: n*a[i][j])


def ceildiv(n, d):
    return -((-n)//d)


def linear_combination(weighted, denominator=1):
    lo = hi = 0
    for coefficient, (a, b) in weighted:
        if coefficient < 0:
            lo += coefficient*b
            hi += coefficient*a
        else:
            lo += coefficient*a
            hi += coefficient*b
    return lo//denominator, ceildiv(hi, denominator)


def congruence(a, gate, denominator=1):
    return matrix(lambda i, j: linear_combination(
        ((gate[i][k]*gate[j][l], a[k][l]) for k in N for l in N
         if gate[i][k] and gate[j][l]), denominator))


def interval_product(a, b):
    endpoints = tuple(x*y for x in a for y in b)
    return min(endpoints), max(endpoints)


def contraction(a, observable, denominator=1):
    return linear_combination(((observable[i][j], a[i][j]) for i in N for j in N
                               if observable[i][j]), denominator)


def normalize_square(a, grid=S):
    # These bounds for the square use scale grid^2. The quotient cancels it.
    def square_entry(i, j):
        products = [interval_product(a[i][k], a[k][j]) for k in N]
        return tuple(map(sum, zip(*products)))
    square = matrix(square_entry)
    trace_lo = sum(square[i][i][0] for i in N)
    trace_hi = sum(square[i][i][1] for i in N)
    assert 0 < trace_lo <= trace_hi
    def entry(i, j):
        lo, hi = square[i][j]
        lower = lo*grid//(trace_hi if lo >= 0 else trace_lo)
        upper = ceildiv(hi*grid, trace_lo if hi >= 0 else trace_hi)
        return lower, upper
    return matrix(entry)


def output_interval(bounds, scale=S, offset=Fraction(0)):
    lo, hi = bounds
    grid = 10**OUTPUT_DIGITS
    denominator = scale*offset.denominator
    return [
        grid*(lo*offset.denominator-offset.numerator*scale)//denominator,
        ceildiv(grid*(hi*offset.denominator-offset.numerator*scale), denominator),
    ]


def overlaps(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def make_model():
    unit = matrix(lambda i, j: int(i == j))
    p2 = ((1, 0), (0, 1))
    x, z, kron = (pauli[key] for key in ("X", "Z", "kron"))
    w = tuple(tuple(sum(x[i][k]*z[k][j] for k in range(2)) for j in range(2))
              for i in range(2))
    rows = ((kron(p2,z), kron(z,p2), kron(z,z)),
            (kron(x,p2), kron(p2,x), kron(x,x)),
            (kron(x,z), kron(z,x), scale(kron(w,w),-1)))
    bell = pauli["chsh"](z,x,z,x)
    controls, recipes = prep["folded_controls"]()
    sites = sorted({u for u, _ in controls})
    addresses = tuple((i, j) for i in range(len(sites)) for j in range(len(sites)))
    gates = tuple(controls[sites[i],sites[j]] for i, j in addresses)
    assert len(gates) == len(set(gates)) == 64
    xx = kron(x,x)
    assert tuple(prep["pullback"](controls[u,v], signs) for u,v,signs in recipes) == (
        rows[0][2], rows[2][1], rows[2][0], xx)
    assert bell == matrix(lambda i,j: rows[0][2][i][j]+rows[2][1][i][j]+rows[2][0][i][j]-xx[i][j])

    identity = scale(unit, 2)
    frames = [identity]
    frame_ids = {identity: 0}
    edges = []
    # Breadth-first closure in fixed address order, including every address edge.
    cursor = 0
    while cursor < len(frames):
        frame = frames[cursor]
        endpoints = []
        for gate in gates:
            product = multiply(gate, frame)
            assert all(value % 2 == 0 for line in product for value in line)
            end = matrix(lambda i, j: product[i][j]//2)
            if end not in frame_ids:
                frame_ids[end] = len(frames)
                frames.append(end)
            endpoints.append(frame_ids[end])
        edges.append(tuple(endpoints))
        cursor += 1
    assert len(frames) == 576

    for row in rows:
        axes = (unit, *row)
        assert all(axis == transpose(axis) for axis in axes)
        for i, axis in enumerate(axes):
            assert multiply(axis, axis) == unit
            for j, other in enumerate(axes):
                assert sum(multiply(axis,other)[k][k] for k in N) == 4*(i == j)
    symbols, pullbacks = [], []
    for frame in frames:
        assert multiply(frame, transpose(frame)) == scale(unit,4)
        matched = []
        for row_num, row in enumerate(rows, 1):
            images = [conjugate(axis, frame) for axis in row]
            if all(image[i][j] == 0 for image in images for i in N for j in N if i != j):
                matched.append(row_num)
        assert len(matched) == 1
        symbols.append(matched[0])
        pullbacks.append(conjugate(bell,transpose(frame)))
    return unit, rows, bell, addresses, gates, frames, edges, symbols, pullbacks


def lift(word, edges, symbols, pullbacks, bell):
    histories = [{0: (None, None)}]
    for row in word:
        endpoints = {}
        for frame in histories[-1]:
            for address, end in enumerate(edges[frame]):
                if symbols[end] == row:
                    endpoints.setdefault(end, (frame, address))
        assert endpoints
        histories.append(endpoints)
    positive = [f for f in histories[-1] if pullbacks[f] == scale(bell,4)]
    assert positive
    end = min(positive)
    path = deque()
    for level in reversed(histories[1:]):
        previous, address = level[end]
        path.appendleft((address, end))
        end = previous
    assert end == 0
    return tuple(path), tuple(sorted(level) for level in histories)


def laboratory_step(state, gate, b, a):
    # Doubled gates contribute a common factor of 4 before squaring.
    rotated = congruence(state, gate)
    pinched = matrix(lambda i, j: linear_combination(
        [((b if i == j else a), rotated[i][j])]))
    return normalize_square(pinched)


def pullback_step(state, axes, b, a):
    # The span of the four axes is the entire pulled-back diagonal algebra.
    traces = tuple(contraction(state, axis) for axis in axes)
    pinched = matrix(lambda i, j: linear_combination(
        [(4*a, state[i][j])] + [((b-a)*axis[i][j], trace)
                               for axis, trace in zip(axes, traces, strict=True)], 4))
    return normalize_square(pinched)


def evaluate(word, c, dump_all):
    unit, rows, bell, addresses, gates, frames, edges, symbols, pullbacks = make_model()
    path, reachable = lift(word, edges, symbols, pullbacks, bell)
    seed = (2, 1, 1, -2)
    assert seed == lang["SEED"] and S % 10 == 0
    def seed_entry(i, j):
        value = seed[i]*seed[j]*S//10
        return value, value
    native = pulled = matrix(seed_entry)
    b, a = c.denominator, c.numerator
    assert 0 < a < b
    tag = 0
    tags = [tag]
    frames_report = []
    for beat, (row, (address, frame), endpoints) in enumerate(
            zip(word, path, reachable[1:], strict=True), 1):
        tag = lang["TRANSITIONS"][tag][row-1]
        tags.append(tag)
        assert frame in endpoints and symbols[frame] == row
        native = laboratory_step(native, gates[address], b, a)
        pulled = pullback_step(pulled, (unit, *rows[row-1]), b, a)
        predicted = congruence(pulled, frames[frame],4)
        assert all(overlaps(native[i][j],predicted[i][j]) for i in N for j in N)
        if dump_all:
            frames_report.append({
                "beat": beat, "row": row, "tag": tag, "active_sheet": beat % 2,
                "selected_address": addresses[address], "selected_frame": frame,
                "selected_lab_density": matrix(lambda i,j: output_interval(native[i][j])),
                "common_pulled_back_density": matrix(lambda i,j: output_interval(pulled[i][j])),
                "all_native_frame_scores": [[f, *output_interval(contraction(
                    pulled,pullbacks[f],4))] for f in endpoints],
            })
    assert tags[-4:] == [0, 1, 5, 10]
    lab_score = contraction(native, bell)
    chart_free_score = contraction(pulled, bell)
    assert overlaps(lab_score, chart_free_score)
    cap_scaled = CAP*S
    assert cap_scaled.denominator == 1
    terminal = {f: contraction(pulled,pullbacks[f],4) for f in reachable[-1]}
    # With the lower endpoint, this compares the absolute score of every lift.
    if c == LOW:
        assert all(max(abs(lo),abs(hi)) < cap_scaled for lo,hi in terminal.values())
    if c == HIGH:
        assert lab_score[0] > cap_scaled and chart_free_score[0] > cap_scaled
    abs_terminal_max = (max(max(0,lo,-hi) for lo,hi in terminal.values()),
                        max(max(abs(lo),abs(hi)) for lo,hi in terminal.values()))
    assert overlaps(abs_terminal_max,lab_score)
    result = {
        "c": str(c),
        "weights": [b, a],
        "score_minus_cap": output_interval(lab_score, offset=CAP),
        "pulled_back_score_minus_cap": output_interval(chart_free_score, offset=CAP),
        "all_lifts_max_abs_score_minus_cap": output_interval(abs_terminal_max, offset=CAP),
        "terminal_score_classes": [
            {"pullback_times_four": pb,
             "frame_ids": [f for f in terminal if pullbacks[f] == pb],
             "score": output_interval(next(terminal[f] for f in terminal if pullbacks[f]==pb))}
            for pb in sorted({pullbacks[f] for f in terminal})],
        "quotient_tags": tags,
        "addresses": [addresses[address] for address, _ in path],
        "terminal_frame": path[-1][1],
        "native_frame_counts_including_seed": list(map(len, reachable)),
        "final_lab_density": matrix(lambda i,j: output_interval(native[i][j])),
    }
    if dump_all:
        result["native_frames_times_two"] = frames
        result["beats"] = frames_report
    return result


def main():
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path)
    parser.add_argument("--summary", action="store_true")
    args = parser.parse_args()
    prefix = args.prefix.read_text().strip()
    assert lang["follow"](prefix) == 0
    word = tuple(map(int,prefix+"122"))
    print(json.dumps({
        "seed": [2, 1, 1, -2], "prefix": prefix, "prefix_length": len(prefix),
        "suffix": "122", "suffix_tags": [0, 1, 5, 10], "cap": str(CAP),
        "internal_interval_denominator": "10^1200",
        "output_interval_denominator": f"10^{OUTPUT_DIGITS}",
        "higher_retention": evaluate(word, HIGH, not args.summary),
        "lower_retention": evaluate(word, LOW, False),
    }, separators=(",", ":")))


if __name__ == "__main__":
    main()
