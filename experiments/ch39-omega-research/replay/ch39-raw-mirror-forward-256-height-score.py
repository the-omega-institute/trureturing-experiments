"""Verify the 256 revealed heights and score the three committed predictions."""

from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


ROOT = Path(__file__).resolve().parent
PREFIX = "ch39-raw-mirror-forward-256"
FORECAST_HASH = "e12cfc131fed7c84af043fc57d483af2db9971bf6b663bc461ebf2d07383cafc"
SCORER_HASH = "50a8b5b2ab39aea6d2bcc065f0e60ade6ec3f18d0dc173a56d829cd6c08f05b7"


def hardy_sign(height):
    argument = acb(arb(1) / 2, height)
    theta = acb(arb(1) / 4, height / 2).lgamma().imag - height * arb.pi().log() / 2
    value = argument.zeta() * acb(0, theta).exp()
    assert value.imag.contains(0) and not value.real.contains(0)
    return 1 if value.real > 0 else -1


def verify_word(index, zero, word):
    assert zero.real == arb(1) / 2
    height = zero.imag
    floor_tick = int((height * 2**24).floor().unique_fmpz())
    left, right = (arb(k) / 2**24 for k in (floor_tick, floor_tick + 1))
    assert left < height < right
    assert left.zeta_nzeros().unique_fmpz() == index - 1
    assert right.zeta_nzeros().unique_fmpz() == index
    assert hardy_sign(left) * hardy_sign(right) == -1
    assert (height * 2**40 + arb(1) / 2).floor().unique_fmpz() == word


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ctx.prec, ctx.threads = 160, 1
    forecast = ROOT / f"{PREFIX}-forecast.json"
    scorer = ROOT / f"{PREFIX}-forecast.py"
    assert sha256(forecast.read_bytes()).hexdigest() == FORECAST_HASH
    assert sha256(scorer.read_bytes()).hexdigest() == SCORER_HASH
    frozen = run_path(str(scorer))
    truth = ROOT / f"{PREFIX}-height-truth.json"
    _, rows = frozen["load_rows"](truth, "truth", 4)
    for offset in range(0, len(rows), 32):
        batch = rows[offset:offset + 32]
        zeros = acb.zeta_zeros(batch[0][0], len(batch))
        for (index, word, gauge, joint), zero in zip(batch, zeros, strict=True):
            assert gauge is None and joint is None
            verify_word(index, zero, word)
    print(json.dumps(frozen["score"](forecast, truth, None), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
