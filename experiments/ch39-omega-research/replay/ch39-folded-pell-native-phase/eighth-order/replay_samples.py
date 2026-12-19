"""Replay the twelve R588 Decimal samples and the full laboratory fold."""
import json
from decimal import Decimal as D, getcontext
from functools import cache
from hashlib import sha256

from pathlib import Path
from runpy import run_path

exact = run_path(str(Path(__file__).with_name("check_exact.py")))
A, F, TAIL, MEDIUM, FINE = (exact[key] for key in ("A", "F", "TAIL", "MEDIUM", "FINE"))
TAIL_ROWS = tuple(map(int, exact["TAIL_ROWS"]))
addresses, pair_rows = exact["addresses"], exact["pair_rows"]
native = exact["NATIVE"]
JOIN, SPLIT, CLUSTER = (native[key] for key in ("JOIN", "SPLIT", "cluster"))
multiply, conjugate, transpose = (native[key] for key in ("multiply", "conjugate", "transpose"))

getcontext().prec = 108
HALF = D("0.5")
LOG_RATIO = (D(4)/3).ln()
POLYNOMIAL = tuple(exact["p7"].coefficient(i).evaluate() for i in range(8)) + (
    exact["Q"](1436639, 4194304),
)


def adjacent_bracket(low, high, value, rising):
    while high-low > 1:
        mid = (low+high)//2
        if (value(mid) >= 0) != rising:
            low = mid
        else:
            high = mid
    return low, high


def decimal_matrix(matrix):
    return tuple(tuple(D(x.numerator)/x.denominator for x in row) for row in matrix)


def lab_fold(gates, word, eta, reader, end_product):
    seed = (2, 1, 1, -2)
    state = tuple(tuple(D(x*y)/10 for y in seed) for x in seed)
    for address in word:
        gated = conjugate(gates[address], state)
        pinched = tuple(tuple(x if i == j else (1-eta)*x for j, x in enumerate(row))
                        for i, row in enumerate(gated))
        squared = multiply(pinched, pinched)
        trace = sum(squared[i][i] for i in range(4))
        state = tuple(tuple(x/trace for x in row) for row in squared)
    score = sum(state[i][j]*reader[j][i] for i in range(4) for j in range(4))
    pulled = conjugate(transpose(decimal_matrix(end_product)), state)
    u = pulled[0][1] + pulled[0][2] - pulled[3][1] - pulled[3][2]
    v = (pulled[0][0] + pulled[3][3] - 2*pulled[0][3]
         - pulled[1][1] - pulled[2][2] - 2*pulled[1][2])/2
    assert score > 0 and u > 0 and v > 0
    assert abs(score - 2*(u+v)) < D("1e-90")
    return (v/u).ln(), score, 1-score/(2*D(2).sqrt())


def parameters(q, theta):
    ell = LOG_RATIO/(q+theta)
    r = ell.exp()
    eta = (r-1)/(r-HALF)
    d = 2*ell+(1-eta).ln()
    return eta, (4+theta)*ell/d


def phases(q):
    offset = D("1e-14")
    yield "reset", D(0)
    yield "near_one", 1-offset
    lower_x, upper_x = parameters(q, D(0))[1], parameters(q, D(1))[1]
    switch = int(lower_x)+1
    switch += (q-switch) % 2
    assert lower_x < switch < upper_x
    lower, upper = D(0), D(1)
    for _ in range(120):
        center = (lower+upper)/2
        if parameters(q, center)[1] < switch:
            lower = center
        else:
            upper = center
    assert offset < lower < upper < 1-offset
    assert int(parameters(q, lower-offset)[1]) == switch-1
    assert int(parameters(q, upper+offset)[1]) == switch
    yield "before_count_switch", lower-offset
    yield "after_count_switch", upper+offset


def pullback(rows, eta):
    p, q, u, v, t = D(1), D(0), D("0.8"), D("0.6"), D(0)
    c, half_eta = 1-eta, eta/2
    a = 1-half_eta
    for row in rows:
        if row == 2:
            v, t = c*v, c*t
        else:
            kick = half_eta if row == 0 else -half_eta
            p, q = c*p+half_eta, c*q+half_eta
            u, v, t = c*u, a*v+kick*t, a*t+kick*v
        plus = (p*p+u*u+v*v)/2
        minus = (q*q+t*t)/2
        inv = 1/(plus+minus)
        u, v, t = p*u*inv, p*v*inv, q*t*inv
        p, q = plus*inv, minus*inv
    return (v/u).ln()


def experiment(q, label, theta, advance_prefix, decimal_gates, reader):
    eta, x = parameters(q, theta)
    m = int(x) + (1-q-int(x)) % 2
    k, n = q-4, q-4+3*m
    assert n % 2 and abs(m-x) <= 1
    cluster_sizes = (m-7,) if (m-7) % 2 else (1, m-8)
    assert sum(cluster_sizes) == m-7 and min(cluster_sizes) > 0
    cluster_rows = sum(((2,)*size+(0,) for size in cluster_sizes), ())
    cluster_word = sum((CLUSTER(size) for size in cluster_sizes), ())
    sides = n-m
    N, K = int(5/(8*eta)), int(2/(136*eta))
    free = sides-22-len(cluster_sizes)-8*N-136*K
    assert free > 0 and free % 2 == 0
    h = free//2
    target = (D(3)/16+D(15)*eta/64)*eta**3
    medium_rows = tuple(map(pair_rows, MEDIUM))
    fine_rows = tuple(map(pair_rows, FINE))
    join_rows, split_rows = (2, 2, 0, 0), (2, 0, 2, 0)

    def assemble(j, g, medium, fine, prefix, gadget_pair, pairs, reserve1, reserve2, tail):
        a, f = pairs
        join, split = gadget_pair
        v, u = reserve1
        vf, uf = reserve2
        return (prefix + (a+join)*g + (a+split)*(3-g) + a
                + a*(h-j) + f*j + u*medium + v*(N-medium)
                + uf*fine + vf*(K-fine) + tail)

    def make_rows(j, g, medium=0, fine=0):
        return assemble(j, g, medium, fine, cluster_rows, (join_rows, split_rows),
                        ((0, 0), (1, 0)), medium_rows, fine_rows, TAIL_ROWS)

    @cache
    def residual(j, g, medium=0, fine=0):
        return pullback(make_rows(j, g, medium, fine), eta)-target

    def coarse(index):
        return residual(index//4, 3-index%4)

    assert coarse(0) > 0 > coarse(4*h+3)
    coarse_above, coarse_below = adjacent_bracket(0, 4*h+3, coarse, False)
    j, g = coarse_below//4, 3-coarse_below%4
    assert coarse(coarse_above) > 0 > coarse(coarse_below)
    assert residual(j, g, N) > 0
    medium_below, medium_above = adjacent_bracket(0, N, lambda i: residual(j, g, i), True)
    assert residual(j, g, medium_below) < 0 < residual(j, g, medium_above)
    assert residual(j, g, medium_below, K) > 0
    fine_below, fine_above = adjacent_bracket(0, K, lambda i: residual(j, g, medium_below, i), True)
    left, right = (residual(j, g, medium_below, i) for i in (fine_below, fine_above))
    assert left < 0 < right
    rows = make_rows(j, g, medium_below, fine_above)
    word = assemble(j, g, medium_below, fine_above, cluster_word, (JOIN, SPLIT),
                    (A, F), tuple(map(addresses, MEDIUM)), tuple(map(addresses, FINE)), TAIL)
    assert len(rows) == len(word) == n and rows.count(2) == m and rows[-7:] == TAIL_ROWS[-7:]
    initial_rows = make_rows(j, g)
    correlation = native["correlation"](initial_rows, 1)
    assert correlation == 2*h-4*j+g+7+8*K
    product = native["IDENTITY"]
    for address, row in zip(word, rows):
        product, actual_row = advance_prefix(product, address)
        assert actual_row == row
    assert native["conjugate"](native["transpose"](product), reader) == reader
    y, score, loss = lab_fold(decimal_gates, word, eta, reader, product)
    assert abs(y-target-right) < D("1e-90")
    expected = sum(D(coef.numerator)/coef.denominator*eta**i
                   for i, coef in enumerate(POLYNOMIAL) if coef)
    return {
        "q": q, "phase": label, "theta": str(theta), "eta": str(eta),
        "m_minus_x": str(m-x), "k": k, "centers": m, "addresses": n,
        "cluster_sizes": cluster_sizes, "side_pairs": h, "medium_blocks": N, "fine_blocks": K,
        "gadget_joins": g, "coarse_F": j, "medium_swaps": medium_below, "fine_swaps": fine_above,
        "word_byte_sha256": sha256(bytes(word)).hexdigest(), "row_suffix": "0101021",
        "initial_correlation": correlation,
        "coarse_step_over_eta3": str((coarse(coarse_above)-coarse(coarse_below))/eta**3),
        "medium_step_over_eta4": str((residual(j, g, medium_above)
                                      -residual(j, g, medium_below))/eta**4),
        "fine_bracket_over_eta5": [str(left/eta**5), str(right/eta**5)],
        "phase_error_over_eta5": str((y-target)/eta**5), "reader_score": str(score),
        "loss": str(loss), "loss_error_over_eta9": str((loss-expected)/eta**9),
    }


def main():
    assert __debug__
    gates, keys, reader, digest = native["read_model"]()
    assert digest == exact["MODEL_SHA256"]
    decimal_gates = tuple(map(decimal_matrix, gates))

    @cache
    def advance_prefix(prefix, address):
        prefix = native["multiply"](gates[address], prefix)
        return prefix, keys[native["frame_key"](prefix)]

    results = []
    for q in (64, 129, 256):
        cases = [experiment(q, label, theta, advance_prefix, decimal_gates, reader)
                 for label, theta in phases(q)]
        assert cases[3]["centers"] == cases[2]["centers"]+2
        results.extend(cases)
    print(json.dumps({"decimal_precision": getcontext().prec, "cases": results}, indent=2))


if __name__ == "__main__":
    main()
