"""只读取第35枚真实参考零点，预测第72153–73152枚的两个规范窗标签。"""

from argparse import ArgumentParser
from collections import Counter
from contextlib import ExitStack
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
import sys
from unittest.mock import patch

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
FIRST, LAST = 72153, 73152
REPORT = "ch39-next-thousand-secant-forecast.md"


def packed(hits):
    out = bytearray((LAST-FIRST+8)//8)
    for n in hits:
        assert FIRST <= n <= LAST
        i = n-FIRST
        out[i//8] |= 1 << (7-i%8)
    return sha256(out).hexdigest()


def source_only(event, args):
    if event == "open" and isinstance(args[0], (str, bytes)):
        path = Path(args[0].decode() if isinstance(args[0], bytes) else args[0]).resolve()
        if path.is_relative_to(ROOT) and path.suffix not in {".py", ".pyc"}:
            raise RuntimeError(f"预测只读取 replay 内的程序源码或字节码，收到 {path}")


def initialize_gauge(secant, solver):
    # 原 shell() 的第三个返回值会额外读取第36枚。此处只需第一个返回值的几何。
    decade = secant.definition["control"]["decade"]
    charged = decade["charged"]
    native = charged["equal"]["shell"].__globals__["native"]
    ctx.prec = 384
    native["refresh_geometry"]()
    model = native["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
    solver.NATIVE = decade, model, charged["spectra"](model, 35)


def predict():
    api = Counter()
    original = acb.zeta_zero
    def reference(n):
        if n != 35:
            raise RuntimeError(f"预测程序请求了真实零点 {n}")
        api["acb.zeta_zero(35)"] += 1
        return original(n)
    def forbidden(*args):
        raise RuntimeError("预测不使用批量零点或真实零点计数")

    with ExitStack() as stack:
        stack.enter_context(patch.object(acb, "zeta_zero", staticmethod(reference)))
        stack.enter_context(patch.object(acb, "zeta_zeros", staticmethod(forbidden)))
        stack.enter_context(patch.object(arb, "zeta_nzeros", forbidden))
        sys.addaudithook(source_only)
        secant = import_module("ch39-catalog-prime-secant-gauge-count")
        solver = import_module("ch39-decoded-catalog-gauge-first-hit-census")
        secant.init_heights()
        rows = secant.height_rows((FIRST, LAST+1))
        assert len(rows) == LAST-FIRST+1
        initialize_gauge(secant, solver)
        output = {}
        for column, name in enumerate(("smooth", "secant")):
            codes = [row[column] for row in rows]
            angles = secant.base.allowed(codes, solver)
            hits = []
            for i in sorted(angles):
                n, yes = solver.precise_case((FIRST+i-1, codes[i-1]))
                if yes:
                    hits.append(n)
            output[name] = {"hits": hits, "bitmap_sha256": packed(hits),
                            "full_window_cases": len(angles),
                            "heights_i128be_sha256": secant.digest_codes(codes, 16, signed=True)}
            print(name, output[name], flush=True)
        assert api["acb.zeta_zero(35)"] > 0
        output["flint_actual_calls"] = {"acb.zeta_zero(35)": api["acb.zeta_zero(35)"],
                                        "acb.zeta_zero(other)": 0, "acb.zeta_zeros": 0,
                                        "arb.zeta_nzeros": 0}
        return output


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true", help="只核对冻结清单和位图")
    args = parser.parse_args()
    if args.audit:
        base = import_module("ch39-catalog-smooth-gauge-comparison-count")
        report = base.manifest(REPORT)
        assert report["inclusive_indices"] == [FIRST, LAST]
        for name, digest in report["files_sha256"].items():
            assert sha256((ROOT / name).read_bytes()).hexdigest() == digest
        for name in ("smooth", "secant"):
            entry = report["forecast"][name]
            assert entry["hits"] == sorted(set(entry["hits"]))
            assert packed(entry["hits"]) == entry["bitmap_sha256"]
        print("两列已封存的逐号预测及来源摘要通过")
        return
    print("FORECAST", json.dumps(predict(), sort_keys=True, separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()

