"""用两张已公布的计数网格预报第76153–77152枚的规范与联合标签。"""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
import re
from unittest.mock import patch

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
FIRST, LAST = 76153, 77152
SCALE, T, ROWS = 2**80, 32768, 1310720
NAMES = ("base", "square")
CUT = 491960000000000
TABLES = {
    "base": ("ch39-rational-prime-grid-height-block.md",
             "af62ef130a210ecfdef2fb753e341a4244dda6e5154cfbfa761bacc10a329484",
             "0f5400462e8074164cda669ed14789766413843ccf13eb8c0eefa653e24cc311"),
    "square": ("ch39-prime-square-count-grid.md",
               "826a7d4eb4c5c27a120f7afbcc7e4bb2bf84e93ed1d318a47ccc5e0151e6a356",
               "8e359a6d38872e26c39fa327d7f18777dbf1a56050366cf6cb5a715193c02dfc"),
}


def published_heights():
    grid = import_module("ch39-rational-prime-grid-height-block")
    read = import_module("ch39-catalog-smooth-gauge-comparison-count")
    codes, certificates = {}, {}
    for name, (filename, report_sha, table_sha) in TABLES.items():
        assert sha256((ROOT/filename).read_bytes()).hexdigest() == report_sha
        cert = read.manifest(filename)["grid"]
        hist = grid.unpack(cert)
        assert cert["descents"] == 0 and sum(hist) == ROWS
        h = sha256()
        for k, count in enumerate(hist, cert["min_count"]):
            h.update((str(k).encode()+b"\n")*count)
        assert h.hexdigest() == cert["integer_count_ascii_sha256"] == table_sha
        points = grid.rows_from_histogram(T, cert["min_count"], hist, FIRST, LAST)
        assert all((16*p).denominator == 1 for p in points)
        codes[name] = [int(p*SCALE) for p in points]
        certificates[name] = {"count_ascii_sha256": table_sha, "report_sha256": report_sha,
                              "histogram_sha256": cert["histogram_sha256"],
                              "endpoint_ticks_1_over_16": [int(16*points[i]) for i in (0, -1)],
                              "rounding_half_ties": cert["rational_half_ties"]}
    steps = Counter((b-a)//(SCALE//16) for a, b in zip(codes["base"], codes["square"], strict=True))
    return codes, {"T": T, "grid_rows": ROWS, "height_code_bits": 80, "tables": certificates,
                   "square_minus_base_grid_steps": [[k, steps[k]] for k in sorted(steps)]}


def rebuild():
    """用224位区间逐格重算两种计数。两个层次取整都向上处理半整数。"""
    ctx.prec = 224
    pi = arb.pi()
    log_pi = pi.log()
    weights = [(arb(p).log(), 1/arb(p).sqrt()) for p in (2, 3, 5)]
    log_four = arb(4).log()
    scale = 2**20
    hashes = {name: sha256() for name in NAMES}
    hists = {name: Counter() for name in NAMES}
    ties = dict.fromkeys(NAMES, 0)
    for j in range(ROWS):
        t = arb(16*(T//2)+j)/16
        theta = acb(arb(1)/4, t/2).lgamma().imag - t*log_pi/2
        prime = sum((t*lp).sin()*w for lp, w in weights)
        for name, poly in zip(NAMES, (prime, prime+(t*log_four).sin()/4)):
            v = scale*(1+(theta-poly)/pi)
            q = (v+arb(1)/2).floor().unique_fmpz()
            assert q is not None and abs(v-q) < arb(1)/2
            q = int(q)
            ties[name] += q % scale == scale//2
            count = (q+scale//2)//scale
            hashes[name].update(str(count).encode()+b"\n")
            hists[name][count] += 1
    codes, certificate = published_heights()
    for name in NAMES:
        assert hashes[name].hexdigest() == TABLES[name][2]
        assert ties[name] == certificate["tables"][name]["rounding_half_ties"]
        hist = hists[name]
        k = sum(c for value,c in hist.items() if value < FIRST)
        for n, code in enumerate(codes[name], FIRST):
            assert (16*(T//2)+k)*(SCALE//16) == code
            k += hist[n]
    return {name: hashes[name].hexdigest() for name in NAMES}


def bitmap(indices):
    assert indices == sorted(set(indices))
    data = bytearray(125)
    for n in indices:
        assert FIRST <= n <= LAST
        byte, bit = divmod(n-FIRST, 8)
        data[byte] |= 1 << (7-bit)
    return {"hex": data.hex(), "sha256": sha256(data).hexdigest()}


def check(result):
    assert result["indices"] == [FIRST, LAST] and result["reference"] == 35
    assert result["threshold"] == [CUT, 10**15] and tuple(result["columns"]) == NAMES
    cert = result["height_certificate"]
    assert cert["T"] == T and cert["grid_rows"] == ROWS and cert["height_code_bits"] == 80
    assert sum(freq for step,freq in cert["square_minus_base_grid_steps"]) == LAST-FIRST+1
    assert result["actual_api_calls"][0] > 0 and result["actual_api_calls"][1:] == [0, 0, 0]
    for name, entry in result["columns"].items():
        assert cert["tables"][name]["count_ascii_sha256"] == TABLES[name][2]
        assert len(bytes.fromhex(entry["height_codes_sha256"])) == 32
        assert bitmap(entry["gauge_hits"]) == entry["gauge_bitmap"]
        assert bitmap(entry["joint_hits"]) == entry["joint_bitmap"]
        assert [r["n"] for r in entry["strengths"]] == entry["gauge_hits"]
        joint = []
        for r in entry["strengths"]:
            lo, hi = r["J"]
            assert r["arb_scan"] and 0 <= lo <= hi and (hi < CUT or lo > CUT)
            if lo > CUT:
                joint.append(r["n"])
        assert joint == entry["joint_hits"]


def predict():
    codes, certificate = published_heights()
    def heights(secant):
        secant.init_heights()
        return codes, certificate
    prior = import_module("ch39-prime-sum-third-thousand-forecast")
    with patch.multiple(prior, FIRST=FIRST, LAST=LAST, NAMES=NAMES, estimate=heights, check=check):
        return prior.predict()


def main():
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--audit", action="store_true", help="由公开直方图复核高度、四张位图和强度")
    mode.add_argument("--rebuild-grid", action="store_true", help="以224位Arb独立重算两张完整整数表")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("需要启用断言")
    if args.rebuild_grid:
        print("GRID", json.dumps(rebuild(), separators=(",", ":")))
    elif args.audit:
        body = Path(__file__).with_suffix(".md").read_text()
        assert sha256(Path(__file__).read_bytes()).hexdigest() in body
        block, = re.findall(r"^FORECAST (.+)$", body, re.MULTILINE)
        result = json.loads(block)
        check(result)
        codes, certificate = published_heights()
        assert certificate == result["height_certificate"]
        for name, values in codes.items():
            h = sha256(b"".join(c.to_bytes(16, "big", signed=True) for c in values))
            assert h.hexdigest() == result["columns"][name]["height_codes_sha256"]
        print("两份整数表、两千个高度码、四张预测位图和所有规范阳性的强度均通过")
    else:
        print("FORECAST", json.dumps(predict(), separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
