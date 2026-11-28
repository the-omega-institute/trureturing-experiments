"""逐环恢复原钟相位，计算九个零点的面权改选阈值。"""
from collections import Counter, defaultdict
from functools import reduce
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

static = run_path(str(Path(__file__).with_name("ch39-static-face-color-preparation.py")))
mixed = static["mixed"]


def fourier_means(length):
    paths = Counter((u, v, clock[724], clock[804])
                    for u, v, clock in static["cycle_products"](length))
    total = paths.total()
    assert total == {3: 529, 4: 5025}[length]
    sums = defaultdict(lambda: [acb(0) for _ in range(12)])
    for (u, v, i, j), count in paths.items():
        phase = acb(u, arb(3).sqrt()*v)/arb(u*u+3*v*v).sqrt()
        for k in range(12):
            sums[i,j][k] += phase**k*count/total
    return sums


def scores(cosines, rows):
    return [2*cosines[3]+cosines[6]+sum(mixed["colored"](cosines, 1, k) for k in r)
            for r in rows]


def verify():
    ctx.prec = 320
    sharp = mixed["sharp"]
    rows, vertices = sharp["admissible_vertices"]()
    oriented = rows+[tuple(-k for k in r) for r in rows]
    corners = []
    for vi, v in enumerate(vertices):
        active = [(i, w) for i, w in enumerate(v) if w]
        for signs in product((0, 8), repeat=len(active)):
            corners.append((vi, tuple(i+c for (i, _), c in zip(active, signs)),
                            tuple(w for _, w in active)))
    base = next(c for c in corners if c[0] == 3 and max(c[1]) < 8)
    def score(c, values):
        return sum(arb(w)*values[i] for i, w in zip(c[1], c[2]))

    thresholds = []
    for length in (3, 4):
        coeffs = fourier_means(length)
        pure = scores([z.real for z in coeffs[0,0]], oriented)
        gaps = [(c, score(base, pure)-score(c, pure)) for c in corners if c != base]
        assert all(gap > 0 for c, gap in gaps)
        for n in sorted(n+shift for n in sharp["adjacent"]["three"]["NUMBERS"] for shift in (-1,0,1)):
            phases = static["shell"]["geo"]["phases"](acb.zeta_zero(n).imag)
            cosines = [arb(0) for _ in range(12)]
            for (i,j), coeff in coeffs.items():
                z = phases[724]**i*phases[804]**j
                for k in range(12):
                    cosines[k] += (coeff[k]*z**k).real
            full = scores(cosines, oriented)
            old = score(base, full)
            changes = []
            for c, gap in gaps:
                delta = score(c, full)-old
                assert not delta.contains(0)
                if delta > 0:
                    changes.append((gap/(gap+delta), c))
            if changes:
                threshold = reduce(arb.min, (v for v, _ in changes))
                tied = [c for v, c in changes if threshold.overlaps(v)]
                assert threshold.rad() < arb("1e-16")
                thresholds.append((threshold, length, n, tied))
                print("环长、零点与首次改选权", length, n, threshold.str(12))
            else:
                assert n == 2346292
                print("环长、零点及等权时仍唯一", length, n)
    value, length, n, tied = min(thresholds, key=lambda entry: entry[0].mid())
    assert (length, n) == (3, 2346313) and len(tied) == 1
    rival = tied[0]
    assert rival[0] == base[0] and rival[1] == (0, 2, 11, 4, 5, 7)
    assert arb(".000707230614309075") < value < arb(".000707230614309077")
    assert all(value < x for x, m, i, _ in thresholds if (m, i) != (length, n))
    print("九个零点共同的首次改选", value.str(15), length, n,
          "并列竞争者的无向顶点及带方向的谱型列", rival[:2])


if __name__ == "__main__":
    verify()
