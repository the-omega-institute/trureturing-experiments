"""复算绝对高度格的事后最少误判数和原模型方向通量的正下界。"""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from hashlib import sha256
from importlib import import_module
from itertools import groupby
import json
from pathlib import Path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
SCALE = 2**80
WIDTHS = tuple(Fraction(w) for w in ("4", "2", "1", "1/2", "1/4", "1/8", "1/16", "1/128"))
HEIGHT_FILE = "ch39-prime-two-zero-heights.u96be"


def verified(name, digest):
    data = (ROOT / name).read_bytes()
    assert sha256(data).hexdigest() == digest, name
    return data


def old_catalog():
    raw = verified(HEIGHT_FILE, "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef")
    codes = [int.from_bytes(raw[i:i+12], "big") for i in range(0, len(raw), 12)]
    result = json.loads(verified("ch39-full-catalog-gauge-yukawa-results.json",
                                 "1a8ae1ae6f820789bd73a23a3373c5f9b240f6e90a83bff7420cfd62d93d5e8c"))
    assert result["complete_subset"] and len(codes) == result["height_catalog_size"] == 72152
    assert result["summary"]["counts"] == {"pass": 515, "fail": 47, "unresolved": 0}
    labels = [0] * len(codes)
    for row in result["rows"]:
        i = row["index"]-1
        assert labels[i] == 0 and row["gauge_roots"] == 1 and int(row["height_code"]) == codes[i]
        lo, hi = row["J"]
        cut = 491960000000000
        assert (lo > cut) == (row["classification"] == "pass")
        assert (hi < cut) == (row["classification"] == "fail")
        labels[i] = 2 if lo > cut else 1
    assert labels.count(1) == 47 and labels.count(2) == 515
    return 1, codes, labels


def fifth_batch():
    raw = verified("ch39-prime-square-fifth-thousand-verification.md",
                   "62170098bcbd536744c1543ddaf8d8dbd115af6448fa52d0eee07d1b153d54de")
    first, last = 76153, 77152
    routes = [json.loads(v[7:]) for v in raw.decode().splitlines() if v.startswith("RESULT ")]
    assert len(routes) == 2
    original = import_module("ch39-prospective-joint-second-thousand-verification")
    original.FIRST, original.LAST = first, last
    codes, header = original.heights(False)
    assert header == routes[0]["heights"] == routes[1]["heights"]
    actual = routes[0]["classifications"]["actual"]
    assert actual == routes[1]["classifications"]["actual"]
    gauge, joint = set(actual["gauge"]), set(actual["joint"])
    assert joint == gauge and len(joint) == 6
    return first, codes, [int(i in gauge)+int(i in joint) for i in range(first, last+1)]


@cache
def zero_count(t):
    value = (arb(t.numerator) / t.denominator).zeta_nzeros().unique_fmpz()
    assert value is not None
    return int(value)


def cells(first, codes, labels, width, audit):
    assert all(a < b for a, b in zip(codes, codes[1:]))
    denominator = 2 * SCALE * width.numerator
    def cell_id(i):
        # 整个半码闭包位于同一有理格的严格内部。
        lo = (2*codes[i]-1) * width.denominator
        hi = (2*codes[i]+1) * width.denominator
        j = lo // denominator
        assert j * denominator < lo <= hi < (j+1)*denominator
        return j

    for j, group in groupby(range(len(codes)), cell_id):
        counts = [0, 0, 0]
        for i in group:
            counts[labels[i]] += 1
        if audit and counts[1]+counts[2] > 0:
            lower = max(zero_count(j*width), first-1)
            upper = min(zero_count((j+1)*width), first+len(codes)-1)
            assert upper-lower == sum(counts)
            assert counts == [labels[lower-first+1:upper-first+1].count(k) for k in range(3)]
        yield j, counts


def summarize(name, data, width, args):
    first, codes, labels = data
    occupied = 0
    errors = [0, 0, 0]
    mixed = [0, 0, 0]
    digest = sha256()
    for j, (n0, n1, n2) in cells(first, codes, labels, width, args.audit_counts):
        occupied += 1
        total = n0+n1+n2
        cell_loss = (min(n0, n1+n2), min(n0+n1, n2), total-max(n0, n1, n2))
        for i, loss in enumerate(cell_loss):
            errors[i] += loss
            mixed[i] += loss > 0
        line = f"{name}\t{width}\t{j}\t{n0}\t{n1}\t{n2}\n"
        digest.update(line.encode("ascii"))
        if args.rows:
            print(line, end="")
    assert max(errors[:2]) <= errors[2] <= sum(errors[:2])
    return {"sample": name, "width": str(width), "N": len(codes), "occupied": occupied,
            "errors": errors, "mixed": mixed, "rows_sha256": digest.hexdigest()}


def flux():
    old = import_module("ch39-label-flux-at-real-zeros")
    raw = verified(HEIGHT_FILE, old.CATALOG_SHA256)
    ctx.prec = 192
    t0, t1 = (old.certify_height(raw, n) for n in (48067, 48068))
    assert t0 < t1
    a, b = (old.theta(n) - old.theta(244) for n in (724, 804))
    tau = 2*arb.pi()
    r = arb(3)/500
    points = [(a*t - 2561*tau, b*t - 2907*tau) for t in (t0, t1)]
    assert all(abs(v)+r < arb.pi() for p in points for v in p)
    normal = a*points[0][1]-b*points[0][0]
    half_width = r*(a+b)
    assert -2*(normal+half_width) > arb(".00924")
    lower = 8*half_width/tau**2
    scale = 10**14
    def floor_bound(x):
        return int((x.lower().fmpq()*scale).floor())
    assert lower/4 > arb(".000267455275")
    return {"flux_lower_1e14": floor_bound(lower), "coefficient_lower_1e14": floor_bound(lower/4)}


def stripe_check():
    # 单位圆三个半开色带。两层分别看到两次跳跃，整对能看到三次。
    q = Fraction
    edges = (q(0), q(1, 4), q(1, 2), q(1))
    width = q(1, 8)
    starts = sorted({q(0), q(1)} | {b % 1 for b in edges} | {(b-width) % 1 for b in edges})
    def lengths(x):
        return [sum(max(0, min(x+width, b+k)-max(x, a+k)) for k in (0, 1))
                for a, b in zip(edges, edges[1:])]
    def class_lengths(x, kind):
        a, b, c = lengths(x)
        return ((a, b+c), (a+b, c), (a, b, c))[kind]
    integrals = []
    for kind in range(3):
        area = q(0)
        for a, b in zip(starts, starts[1:]):
            u, v = class_lengths(a, kind), class_lengths(b, kind)
            cuts = {a, b}
            # 各类占时在此段为仿射函数，把多数类平票处也分开。
            for i in range(len(u)):
                for j in range(i):
                    low, high = u[i]-u[j], v[i]-v[j]
                    if low*high < 0:
                        cuts.add(a+(b-a)*low/(low-high))
            cuts = sorted(cuts)
            for l, r in zip(cuts, cuts[1:]):
                area += (r-l)*(1-max(class_lengths((l+r)/2, kind))/width)
        integrals.append(area)
    assert integrals == [width/2, width/2, 3*width/4]
    return [str(v) for v in integrals]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--width", nargs="+", type=Fraction, default=WIDTHS)
    parser.add_argument("--audit-counts", action="store_true", help="用有理端点零点计数复核所有含规范阳性的格")
    parser.add_argument("--rows", action="store_true", help="另列出所有占用格及三类零点数的制表符行")
    args = parser.parse_args()
    if not all(w > 0 for w in args.width):
        parser.error("格宽须为正有理数")
    for name, data in (("catalog", old_catalog()), ("fifth", fifth_batch())):
        for width in args.width:
            row = summarize(name, data, width, args)
            print("SAMPLE", json.dumps(row, separators=(",", ":")))
    print("FLUX", json.dumps(flux(), separators=(",", ":")))
    print("STRIPES", json.dumps(stripe_check(), separators=(",", ":")))


if __name__ == "__main__":
    main()
