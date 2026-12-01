"""冻结第75153–76152枚的有理网格、三素数单步和平滑中点预测。"""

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
FIRST, LAST = 75153, 76152
NAMES = ("grid", "prime", "smooth")
GRID_SHA = "0f5400462e8074164cda669ed14789766413843ccf13eb8c0eefa653e24cc311"
PRIOR = "ch39-prime-sum-third-thousand-forecast"
CUT = 491960000000000
T, SCALE = 32768, 2**80


def grid_heights():
    """按原样点顺序构造整张表。桶的严格前缀数给出绝对编号反演。"""
    ctx.prec = 224
    B = T.bit_length()
    a, b = T // 2, 3*T
    m = (b-a)*B
    assert (B, m) == (16, 1310720) and 2**1000 > T
    weights = [(arb(p).log(), 1/arb(p).sqrt()) for p in (2, 3, 5)]
    pi = arb.pi()
    log_pi = pi.log()
    q_scale = 2**20
    table_hash = sha256()
    hist = Counter()
    ties = 0
    for j in range(m):
        t = arb(a*B+j)/B
        theta = acb(arb(1)/4, t/2).lgamma().imag - t*log_pi/2
        correction = sum((t*lp).sin()*w for lp, w in weights)
        value = 1 + (theta-correction)/pi
        q = (value*q_scale + arb(1)/2).floor().unique_fmpz()
        assert q is not None and abs(value*q_scale - q) < arb(1)/2, j
        q = int(q)
        ties += q % q_scale == q_scale//2
        count = (q + q_scale//2)//q_scale
        hist[count] += 1
        table_hash.update(str(count).encode("ascii") + b"\n")
    assert table_hash.hexdigest() == GRID_SHA and sum(hist.values()) == m
    below = sum(freq for k, freq in hist.items() if k < FIRST)
    offsets, codes = [], []
    for n in range(FIRST, LAST+1):
        assert 0 < below < m
        offsets.append(below)
        codes.append((a*B+below)*(SCALE//B))
        below += hist[n]
    certificate = {"T": T, "bit_length": B, "a": a, "b": b, "count_rows": m,
                   "primes": [2, 3, 5], "input_bits": 224, "q_scale": q_scale,
                   "rounded_half_ties": ties, "count_ascii_sha256": table_hash.hexdigest(),
                   "strict_prefix_endpoints": [offsets[0], offsets[-1]],
                   "min_max_count": [min(hist), max(hist)], "grid_denominator": B}
    return codes, certificate


def heights(secant):
    grid, cert = grid_heights()
    secant.init_heights()
    assert ctx.prec == 256 and secant.SCALE == SCALE
    log_t = arb(T).log()
    cutoff = (log_t/log_t.log()**2).exp()
    assert 6 < cutoff < 7
    weights = [secant.weight(p) for p in (2, 3, 5)]
    smooth, prime = [], []
    for n in range(FIRST, LAST+1):
        g = secant.midpoint(n)
        assert T < g < 2*T
        derivative = (acb(arb(1)/4, g/2).digamma().real - secant.LOG_PI)/2
        assert derivative > 0
        local = g + sum((g*lp).sin()*w for lp, w in weights)/derivative
        assert max(g.rad(), local.rad()) < arb(2)**-160
        smooth.append(secant.rounded(g))
        prime.append(secant.rounded(local))
    cert.update(local_working_bits=256, local_radius_pow2=-160, height_code_bits=80)
    return {"grid": grid, "prime": prime, "smooth": smooth}, cert


def bitmap(indices):
    data = bytearray(125)
    assert indices == sorted(set(indices))
    for n in indices:
        assert FIRST <= n <= LAST
        byte, bit = divmod(n-FIRST, 8)
        data[byte] |= 1 << (7-bit)
    return {"hex": data.hex(), "sha256": sha256(data).hexdigest()}


def check(result):
    assert result["indices"] == [FIRST, LAST] and result["reference"] == 35
    assert result["threshold"] == [CUT, 10**15] and list(result["columns"]) == list(NAMES)
    cert = result["height_certificate"]
    assert cert["count_ascii_sha256"] == GRID_SHA and cert["count_rows"] == 1310720
    assert (cert["T"], cert["a"], cert["b"], cert["grid_denominator"]) == (32768, 16384, 98304, 16)
    assert cert["primes"] == [2, 3, 5] and cert["height_code_bits"] == 80
    assert result["actual_api_calls"][0] > 0 and result["actual_api_calls"][1:] == [0, 0, 0]
    for entry in result["columns"].values():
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
    # 沿用既有真实数据守卫、参考塔、全窗与逐动量物质入口。仅换编号及高度提供者。
    prior = import_module(PRIOR)
    with patch.multiple(prior, FIRST=FIRST, LAST=LAST, NAMES=NAMES, estimate=heights, check=check):
        return prior.predict()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true", help="核对报告中的整数表、六份位图与证书")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("需要启用断言")
    if args.audit:
        body = Path(__file__).with_suffix(".md").read_text()
        block, = re.findall(r"^FORECAST (.+)$", body, re.MULTILINE)
        record = json.loads(block)
        check(record)
        assert sha256(Path(__file__).read_bytes()).hexdigest() in body
        # 旧块已经公布全局、无实高的格点直方图和原顺序无下降证书。
        old = import_module("ch39-rational-prime-grid-height-block")
        reader = import_module("ch39-catalog-smooth-gauge-comparison-count")
        prior = reader.manifest(old.REPORT)["grid"]
        hist = old.unpack(prior)
        assert prior["descents"] == 0 and sum(hist) == 1310720
        assert prior["rational_half_ties"] == record["height_certificate"]["rounded_half_ties"]
        h = sha256()
        for k, number in enumerate(hist, prior["min_count"]):
            h.update((str(k).encode("ascii")+b"\n")*number)
        assert h.hexdigest() == prior["integer_count_ascii_sha256"] == GRID_SHA
        values = old.rows_from_histogram(T, prior["min_count"], hist, FIRST, LAST)
        assert all((v*SCALE).denominator == 1 for v in values)
        h = sha256(b"".join(int(v*SCALE).to_bytes(16, "big", signed=True) for v in values))
        assert h.hexdigest() == record["columns"]["grid"]["height_codes_sha256"]
        print("旧表1310720项与新段1000枚反演码、六张位图、所有规范阳性的强度区间通过")
        return
    print("FORECAST", json.dumps(predict(), separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
