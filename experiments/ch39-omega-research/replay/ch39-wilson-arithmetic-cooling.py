"""Certify the sharp uniform errors of the unit-clock Wilson cooling curves."""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_series, ctx


def certify():
    ctx.prec, ctx.cap = 256, 3
    xi = run_path(str(Path(__file__).with_name("ch39-six-of-seven-arrival-times.py")))["xi"]
    s = arb_series([arb(1) / 2, 1], prec=3)
    centre = xi(s)
    normalization = centre[2] / centre[0]
    first = acb.zeta_zero(1).imag
    b, deficit, q = {}, {}, {}
    for j in range(1, 65):
        value = xi(s + j)
        target = value[1] / (2 * j * normalization * value[0])
        deficit[j] = 1 - target
        b[j] = j**2 / (first**2 + j**2)
        q[j] = deficit[j] / b[j]
        assert 0 < q[j] < 1 and (j == 1 or q[j - 1] < q[j])

    def pair(i, j):
        return (q[j] - q[i]) / (1 / b[i] + 1 / b[j])

    seven = pair(4, 7)
    weight = (deficit[4] + deficit[7]) / (b[4] + b[7])
    assert arb(".0005903118464091792") < seven < arb(".0005903118464091794")
    assert arb(".3350641642487465") < weight < arb(".3350641642487467")
    assert all(pair(i, j) < seven for i, j in combinations(range(1, 8), 2) if (i, j) != (4, 7))
    assert all(abs(deficit[j] - b[j] * weight) < seven for j in (1, 2, 3, 5, 6))
    print("first seven, contacts (4,7), error and weight", seven.str(20), weight.str(20))

    scores = {j: b[j] * (1 - q[j]) / (1 + b[j]) for j in b}
    error = scores[25]
    assert all(value < error for j, value in scores.items() if j != 25)
    tail = (1 - q[64]) / 2
    assert tail < arb(".186232") < error
    assert arb(".23673596307108297020") < error < arb(".23673596307108297022")
    assert arb(".76326403692891702978") < 1 - error < arb(".76326403692891702980")
    print("all fixed coordinates, contacts 25 and infinity, error and weight",
          error.str(21), (1 - error).str(21))
    print("upper bound for omitted scores", tail.str(18))


if __name__ == "__main__":
    certify()
