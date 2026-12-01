"""第74153–75152枚的事前预测。真实零点接口只接受第35枚参考塔。"""

from argparse import ArgumentParser
from contextlib import ExitStack
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
import re
import sys
from unittest.mock import patch

from flint import acb, arb, ctx, fmpz


ROOT = Path(__file__).resolve().parent
FIRST, LAST = 74153, 75152
NAMES = ("prime", "smooth", "secant")
CUT = 491960000000000
UNIT = 10**15
REPORT = Path(__file__).with_suffix(".md")


def bitmap(indices):
    data = bytearray((LAST - FIRST + 1) // 8)
    assert list(indices) == sorted(set(indices))
    for n in indices:
        assert FIRST <= n <= LAST
        byte, bit = divmod(n - FIRST, 8)
        data[byte] |= 1 << (7 - bit)
    return {"hex": data.hex(), "sha256": sha256(data).hexdigest()}


def endpoints(value, unit):
    return [int((value.lower() * unit).floor().unique_fmpz()),
            int((value.upper() * unit).ceil().unique_fmpz())]


def estimate(secant):
    secant.init_heights()
    assert ctx.prec == 256 and secant.SCALE == 2**80
    # 沿用原主和、原步长、原一次割线。三列定点码都严格舍入。
    smooth, raw, _ = map(list, zip(*secant.height_rows((FIRST, LAST + 1))))
    prime = []
    dyadic = 32768
    log_t = arb(dyadic).log()
    scale = (log_t / log_t.log()**2).exp()
    assert 6 < scale < 7
    last_integer = int(scale.floor().unique_fmpz())
    primes = [p for p in range(2, last_integer + 1) if fmpz(p).is_prime()]
    assert primes == [2, 3, 5]
    weights = [secant.weight(p) for p in primes]
    stats = {"g": [], "theta_prime": [], "prime_shift": []}
    radius_limit = arb(2)**-160
    for i, n in enumerate(range(FIRST, LAST + 1)):
        g = secant.midpoint(n)
        assert dyadic < g < 2 * dyadic and secant.rounded(g) == smooth[i]
        theta_prime = (acb(arb(1)/4, g/2).digamma().real - secant.LOG_PI)/2
        assert theta_prime > 0
        prime_sum = sum((g * log_p).sin() * inverse_sqrt for log_p, inverse_sqrt in weights)
        shift = prime_sum / theta_prime
        height = g + shift
        assert g.rad() < radius_limit and height.rad() < radius_limit
        prime.append(secant.rounded(height))
        for name, val in zip(stats, (g, theta_prime, shift)):
            stats[name].append(endpoints(val, 10**6))
    cert = {name: [min(v[0] for v in rows), max(v[1] for v in rows)]
            for name, rows in stats.items()}
    cert.update(dyadic_T=dyadic, Y_1e15=endpoints(scale, UNIT), primes=primes,
                all_g_and_H_radius_below_pow2=-160, working_bits=256, height_code_bits=80)
    return dict(zip(NAMES, (prime, smooth, raw))), cert


def check(result):
    assert result["indices"] == [FIRST, LAST] and result["reference"] == 35
    assert result["threshold"] == [CUT, UNIT]
    cert = result["height_certificate"]
    assert cert["primes"] == [2, 3, 5] and cert["dyadic_T"] == 32768
    assert 6*UNIT < cert["Y_1e15"][0] <= cert["Y_1e15"][1] < 7*UNIT
    assert 32768*10**6 < cert["g"][0] < cert["g"][1] < 65536*10**6
    assert cert["theta_prime"][0] > 0 and cert["all_g_and_H_radius_below_pow2"] == -160
    assert cert["height_code_bits"] == 80 and cert["working_bits"] == 256
    assert result["actual_api_calls"][0] > 0 and result["actual_api_calls"][1:] == [0, 0, 0]
    assert set(result["columns"]) == set(NAMES)
    for name in NAMES:
        row = result["columns"][name]
        assert row["gauge_bitmap"] == bitmap(row["gauge_hits"])
        assert row["joint_bitmap"] == bitmap(row["joint_hits"])
        assert [v["n"] for v in row["strengths"]] == row["gauge_hits"]
        joint = []
        for v in row["strengths"]:
            lo, hi = v["J"]
            assert v["arb_scan"] and 0 <= lo <= hi and (hi < CUT or lo > CUT)
            if lo > CUT:
                joint.append(v["n"])
        assert joint == row["joint_hits"]
        assert len(bytes.fromhex(row["height_codes_sha256"])) == 32


def predict():
    previous = import_module("ch39-next-thousand-secant-forecast")
    calls = [0, 0, 0, 0]
    original = acb.zeta_zero
    sources = {Path(__file__).resolve(), Path(previous.__file__).resolve()}

    def reference(n):
        calls[0 if n == 35 else 1] += 1
        if n != 35:
            raise RuntimeError(f"真实零点 {n} 不在参考塔读取范围")
        return original(n)

    def forbidden(index):
        def reject(*args, **kwargs):
            calls[index] += 1
            raise RuntimeError("批量真实高度与零点计数接口已禁用")
        return reject

    def guard(event, args):
        previous.source_only(event, args)
        if event in ("socket.connect", "subprocess.Popen", "os.system"):
            raise RuntimeError("预测期间仅使用本地计算")
        if event == "exec":
            name = args[0].co_filename
            if name.endswith(".py"):
                path = Path(name).resolve()
                if path.is_relative_to(ROOT):
                    sources.add(path)

    with ExitStack() as stack:
        stack.enter_context(patch.object(acb, "zeta_zero", staticmethod(reference)))
        stack.enter_context(patch.object(acb, "zeta_zeros", staticmethod(forbidden(2))))
        stack.enter_context(patch.object(arb, "zeta_nzeros", forbidden(3)))
        sys.addaudithook(guard)
        secant = import_module("ch39-catalog-prime-secant-gauge-count")
        solver = import_module("ch39-decoded-catalog-gauge-first-hit-census")
        codes, cert = estimate(secant)
        previous.initialize_gauge(secant, solver)
        distinct = sorted(set().union(*codes.values()))
        inside = secant.base.allowed(distinct, solver)
        positive = set()
        for i in sorted(inside):
            _, hit = solver.precise_case((i, distinct[i - 1]))
            if hit:
                positive.add(distinct[i - 1])
        material = import_module("ch39-full-catalog-gauge-yukawa-replay")
        assert material.PLACES == 15 and material.THRESHOLD == ".49196"
        columns = {}
        for name, values in codes.items():
            hits = [(n, h) for n, h in enumerate(values, FIRST) if h in positive]
            strengths = []
            for n, h in hits:
                raw = material.score((n, h, True))
                assert raw["classification"] in ("pass", "fail") and raw["independent_arb_scan"], raw
                strengths.append({"n": n, "code": str(h), "J": raw["J"],
                                  "higgs": list(raw["higgs_rep"]), "fermion": list(raw["fermion_rep"]),
                                  "arb_scan": True})
            gauge = [n for n, _ in hits]
            joint = [r["n"] for r in strengths if r["J"][0] > CUT]
            columns[name] = {"height_codes_sha256": secant.digest_codes(values, 16, signed=True),
                             "gauge_hits": gauge, "gauge_bitmap": bitmap(gauge),
                             "joint_hits": joint, "joint_bitmap": bitmap(joint), "strengths": strengths}
        digest = sha256()
        for path in sorted(sources):
            digest.update(path.relative_to(ROOT).as_posix().encode() + b"\0")
            digest.update(sha256(path.read_bytes()).digest())
        result = {"indices": [FIRST, LAST], "reference": 35, "threshold": [CUT, UNIT],
                  "height_certificate": cert, "distinct_heights": len(distinct),
                  "direct_gauge_cases": len(inside), "actual_api_calls": calls,
                  "executed_python_sources": len(sources), "source_set_sha256": digest.hexdigest(),
                  "columns": columns}
    check(result)
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true", help="检查已登记的位图、强度区间及预测脚本摘要")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("区间证书要求启用断言")
    if args.audit:
        body = REPORT.read_text()
        block, = re.findall(r"^FORECAST (.+)$", body, re.MULTILINE)
        result = json.loads(block)
        check(result)
        assert sha256(Path(__file__).read_bytes()).hexdigest() in body
        print("三列六份125字节位图、全部规范阳性强度区间、严格截断与脚本摘要通过")
    else:
        print("FORECAST", json.dumps(predict(), separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
