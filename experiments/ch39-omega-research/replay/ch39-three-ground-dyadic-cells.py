"""Verify the finite phase names for all three equal-prefix clock hits."""
import json
from pathlib import Path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent


def cells():
    ctx.prec, ctx.threads = 160, 1
    cases = json.loads((HERE / "ch39-equal-prefix-common-input-census.json").read_bytes())
    results = []
    for row in cases["observations"]:
        if row["sign"] != -1 or set(row["weights"].values()) != {1}:
            raise ValueError("negative angle and equal prime weights required")
        n = row["ordinal"]
        g = acb.zeta_zero(n).imag
        integers = []
        primes = sorted(map(int,row["weights"]))
        for p in primes:
            z = acb(0,g*arb(p).log()).exp()
            pair = []
            for x in (z.real,z.imag):
                scaled = x*2**24
                k = scaled.floor().unique_fmpz()
                if k is None or not int(k) < scaled < int(k)+1:
                    raise ArithmeticError("dyadic cell boundary")
                pair.append(int(k))
            integers.append(pair)
        results.append(dict(ordinal=n,primes=primes,bits=24,cells=integers))
    return results


if __name__ == "__main__":
    print(json.dumps(cells(),indent=2))
