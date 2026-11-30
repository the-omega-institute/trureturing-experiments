"""在闭高度窗和认证零点目录上求三倍钟角的最短异支距离。"""

from bisect import bisect_left, bisect_right
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
SCALE = 2**80
HEIGHT = 56000


def nearest(value):
    return int((value + arb(1)/2).floor().unique_fmpz())


def possible_windings(A, B, tau, cutoff):
    # 若两坐标残差均小于 cutoff，整数 l 距 kB/A 至多此量。
    radius = (1 + B/A) * cutoff / tau
    assert radius < arb(1)/2
    end = int(((A*HEIGHT + cutoff)/tau).floor().unique_fmpz())
    assert end == 11018
    candidates = []
    for k in range(end + 1):
        l = nearest(k*B/A)
        gap = tau * abs(B*k - A*l) / (A+B)
        if gap > cutoff:
            continue
        assert gap < cutoff
        when = tau*(k+l)/(A+B)
        assert 0 <= when < HEIGHT
        candidates.append((k, l, when, gap))
    return candidates


def continuous(A, B, tau):
    candidates = possible_windings(A, B, tau, arb(".001"))
    assert len(candidates) == 9 and candidates[0][:2] == (0, 0)
    different = [row for row in candidates if row[0] % 3 or row[1] % 3]
    different.sort(key=lambda row: row[3].mid())
    assert len(different) == 8 and all(x[3] < y[3] for x, y in zip(different, different[1:]))
    for k, l, when, gap in different[:2]:
        print("连续窗绕数、高差、两读数距离、单读数临界半径",
              (k, l), when.str(22), gap.str(22), (gap/2).str(22))
    k, l, when, gap = different[0]
    assert (k, l) == (6521, 7402) and (k % 3, l % 3) == (2, 1)
    assert 0 < abs(A*when - tau*k) and abs(A*when - tau*k).overlaps(gap)
    assert (A*when - tau*k).overlaps(-(B*when - tau*l))
    assert different[1][3] > arb(".00035")
    return candidates


def read_catalog():
    data = (ROOT / "ch39-prime-two-zero-heights.u96be").read_bytes()
    assert sha256(data).hexdigest() == "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
    codes = [int.from_bytes(data[i:i+12], "big") for i in range(0, len(data), 12)]
    assert len(codes) == 72152 and 0 < codes[0] < codes[-1] < HEIGHT*SCALE
    assert min(y-x for x, y in zip(codes, codes[1:])) > SCALE//40 + 1
    return codes


def catalog_global(A, B, tau, continuous_candidates, codes):
    cutoff = arb(".0001")
    pairs = []
    for k, l, _, gap in continuous_candidates:
        if gap > cutoff:
            continue
        assert gap < cutoff
        low = ((tau*k-cutoff)/A).max((tau*l-cutoff)/B)
        high = ((tau*k+cutoff)/A).min((tau*l+cutoff)/B)
        if k == l == 0:
            assert high < arb(1)/40
            continue
        assert (k, l) == (6521, 7402)
        # 两行各有半个整数码宽的舍入误差，正高度差总误差至多一个码宽。
        lower = int((low*SCALE).lower().floor().unique_fmpz()) - 1
        upper = int((high*SCALE).upper().ceil().unique_fmpz()) + 1
        for i, base in enumerate(codes):
            lo = bisect_left(codes, base+lower, i+1)
            hi = bisect_right(codes, base+upper, lo)
            for j in range(lo, hi):
                delta = arb(codes[j]-base, 1)/SCALE
                distance = abs(A*delta-tau*k).max(abs(B*delta-tau*l))
                assert distance < cutoff
                pairs.append((i+1, j+1, delta, distance))
    assert len(pairs) == 1 and pairs[0][:2] == (21102, 66463)
    i, j, delta, distance = pairs[0]
    print("目录全部不同零点的唯一最近对、高差、两读数距离、误差半径",
          (i, j), delta.str(21), distance.str(21), (distance/2).str(21))


def individual(A, B, tau, codes, target, competitor, cutoff):
    hits = []
    for j, code in enumerate(codes, 1):
        if j == target:
            continue
        delta = arb(code-codes[target-1], 1)/SCALE
        k, l = nearest(A*delta/tau), nearest(B*delta/tau)
        distance = abs(A*delta-tau*k).max(abs(B*delta-tau*l))
        if distance > cutoff:
            continue
        assert distance < cutoff and (k % 3 or l % 3)
        hits.append((j, k, l, distance))
    assert len(hits) == 1 and hits[0][0] == competitor
    j, k, l, distance = hits[0]
    print("已知有根零点、目录最近对手、有符号绕数、两读数距离、误差半径",
          target, j, (k, l), distance.str(21), (distance/2).str(21))


def gauge_exclusions(model, codes):
    source = run_path(str(ROOT / "ch39-joint-gauge-chiral-index-area.py"))
    rectangles = [(a, b, width) for width, origins in source["BOXES"].items()
                  for i, j in origins for a, b in ((i, j), ((-i-width) % 256, (-j-width) % 256))]
    for n in (5907, 42249, 21102, 66463):
        height = arb(2*codes[n-1], 1)/(2*SCALE)
        phases = model["phases"](height)
        cell = []
        for key in (724, 804):
            value = 256 * phases[key].arg() / (2*arb.pi())
            index = int(value.floor().unique_fmpz())
            assert index < value < index + 1
            cell.append(index % 256)
        x, y = cell
        assert all(not (a <= x < a+w and b <= y < b+w) for a, b, w in rectangles)
        print("无原规范闭窗根的零点、原相位 256 格", n, cell)


def main():
    model = run_path(str(ROOT / "ch39-arc-relative-determinant.py"))
    ctx.prec = 192
    A, B, tau = 3*model["a"], 3*model["b"], 2*arb.pi()
    assert 0 < A < B
    continuous_candidates = continuous(A, B, tau)
    codes = read_catalog()
    catalog_global(A, B, tau, continuous_candidates, codes)
    individual(A, B, tau, codes, 48067, 5907, arb(".012"))
    individual(A, B, tau, codes, 48068, 42249, arb(".008"))
    gauge_exclusions(model, codes)


if __name__ == "__main__":
    main()
