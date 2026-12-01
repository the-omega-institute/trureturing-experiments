"""复算两座可动塔的规范流正域、异标盒面积和目标角格的有限误判数。"""

from collections import defaultdict
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
import re

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent


def verified(name, expected):
    data = (ROOT / name).read_bytes()
    assert sha256(data).hexdigest() == expected, name
    return data


def flow_certificate():
    source = verified("ch39-all-phase-light-tower-floor.md",
                      "111dc7ea7c365442cfa56cd67d76864e4978007c68456bdcd7fcb25b5d67f094")
    raw_rows = [re.findall(r"\(([0-9.]+), [0-9.]+\)", row) for row in source.decode().splitlines()
                if re.match(r"^\| [1-9] \|", row)]
    assert len(raw_rows) == 9 and all(len(row) == 5 for row in raw_rows)
    verified("ch39-global-gauge-yukawa-natural-density.py",
             "40698cda4b032d95ae58db8cd8d16211c8d82b53ca4addf1da075cc9d51a6ae2")
    model = import_module("ch39-global-gauge-yukawa-natural-density")
    ctx.prec = 288
    floors = [[arb(e) for e in column] for column in zip(*raw_rows)]
    log_floors = [[v.log()/2-arb(32).log() for v in levels] for levels in floors]
    # 把单份参考和十二份目标都提早至各自荷与秩的共同最低阈值。
    schedule = model.worst_schedule(floors, log_floors)
    beta, matrix = model.coefficients()
    assert all(b+sum(x.max(arb(0)) for x in row) < 2 for b, row in zip(beta, matrix))
    assert all(t >= 0 for bs, _ in model.flow["species"] for t in bs)
    assert all(t >= 0 for _, rows in model.flow["species"] for row in rows for t in row)
    assert all(x < 58 for x in model.flow["source"]) and 13*arb(10).log() < 30
    for i, row in enumerate(matrix):
        lo = beta[i]+sum(x.min(arb(0)) for x in row)/3
        hi = beta[i]+sum(x.max(arb(0)) for x in row)/3
        assert hi < 0 if i == 0 else lo > 0
    edges = [model.taylor["advance"](model.flow["source"][:], z*arb(10).log()-8,
                                      beta, matrix, 64) for z in (12, 13)]
    values = [a.min(b).lower() for a, b in zip(*edges)]
    last = 0
    for tick, counts in schedule+[(8*2**24, [0]*5)]:
        values = model.lower_advance(values, arb(tick-last)/2**24, beta, matrix)
        for i, count in enumerate(counts):
            b, B = model.flow["species"][i]
            for j in range(3):
                beta[j] -= count*b[j]/(2*model.pi)
                for k in range(3):
                    matrix[j][k] -= count*B[j][k]/(8*model.pi**2)
        last = tick
    lower = [int((v.lower().fmpq()*10**6).floor()) for v in values]
    assert lower == [3659622, 5071652, 3000481]
    return {"schedule_ticks": len(schedule), "endpoint_lower_1e6": lower}


def finite_grid(source):
    section = source.split("## 实际零点前缀")[1].split("## ")[0]
    labels = {}
    for name in ("规范有根", "联合阳性"):
        match = re.search(r"^\| "+name+r" \| ([0-9、]+) \| ([0-9、]+) \|$", section, re.M)
        assert match and match[1] == match[2]
        labels[name] = {int(n) for n in match[1].split("、")}
    assert labels["规范有根"] == labels["联合阳性"] == {18, 118}
    data = verified("ch39-prime-two-zero-heights.u96be",
                    "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef")
    rates = [((1-arb(j)/1734).acos()-(1-arb(244)/1734).acos())/(2*arb.pi())
             for j in (724, 804)]
    points = []
    for n in range(1, 257):
        code = int.from_bytes(data[12*(2*n-1):12*(2*n)], "big")
        height = arb(2*code, 1)/2**81
        points.append([w*height for w in rates])
    rows = []
    for m in (1, 2, 4, 8, 16, 32, 64, 128):
        cells = defaultdict(lambda: [0, 0])
        for n, point in enumerate(points, 1):
            coords = [(m*v).floor().unique_fmpz() for v in point]
            assert all(v is not None for v in coords)
            cell = tuple(int(v) % m for v in coords)
            cells[cell][int(n in labels["规范有根"])] += 1
        rows.append([m, len(cells), sum(min(s) for s in cells.values())])
    return rows


def main():
    if not __debug__:
        raise RuntimeError("请启用区间断言")
    ctx.prec = 256
    verified("ch39-dilated-zero-phase-independence.md",
             "0ce557a438eed6721e33bbbd47111fbff5c41fc5a6c737174e93345657d45bd2")
    box_source = verified("ch39-indexed-reference-two-tower.md",
                          "fe89a5f97500d6e87477e168820c80b1245094b18b136c5f499a3730695e1963").decode()
    radius = arb(1)/10**7
    volume = (radius/arb.pi())**4
    assert volume > arb("1.02e-30")
    ticks = [int((volume.lower().fmpq()*10**42).floor()),
             int((volume.upper().fmpq()*10**42).ceil())]
    print("VOLUME_1e42", json.dumps(ticks, separators=(",", ":")))
    print("FLOW", json.dumps(flow_certificate(), separators=(",", ":")))
    print("PREFIX_256", json.dumps(finite_grid(box_source), separators=(",", ":")))


if __name__ == "__main__":
    main()
