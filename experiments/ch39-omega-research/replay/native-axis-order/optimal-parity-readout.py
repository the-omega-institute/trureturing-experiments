# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.8.0"]
# ///
"""Check the optimum clock radius and separation of all candidate count readings."""
from math import prod

from flint import arb, ctx


def main():
    ctx.prec = 160
    logs = [arb(p).log() for p in (2, 3, 5, 7, 11, 13)]
    log7 = logs[3]
    optimum = arb.pi()/(8*log7)
    positive = [arb(1)/4 - value/(8*log7) for value in logs]
    negative = [arb(1)/4 - value/(4*log7) if i < 3 else arb(0)
                for i, value in enumerate(logs)]
    separation = prod(a-b for a, b in zip(positive, negative, strict=True))
    total = prod(a+b for a, b in zip(positive, negative, strict=True))
    minus = (total-separation)/2
    closed = prod((*logs[:4], 2*log7-logs[4], 2*log7-logs[5]))/(8*log7)**6
    assert separation.overlaps(closed)
    assert arb("0.20180740713509764428") < optimum < arb("0.20180740713509764430")
    assert arb("0.00000033216034927650163935") < separation < arb("0.00000033216034927650163936")
    assert minus/separation > 30 and 13**3 < 7**4
    left = 4 - sum(logp/(2*log7-logp) for logp in logs[4:])
    right = left-2
    assert right < 0 < left
    assert 7**2 > 2**5 and 7**2 > 3**3 and 7**6 > 5**7
    predictions = [(n, k, n*minus+k*separation) for n in range(17) for k in range(n+1)]
    for (n, _, previous), (next_n, _, current) in zip(predictions, predictions[1:]):
        gap = current-previous
        if n == next_n:
            assert gap.overlaps(separation)
        else:
            assert gap > separation
    assert len(predictions)==153
    print("Optimal radius", optimum)
    print("Maximum separation", separation, "strict noise threshold", separation/2)
    print("Base parity mass divided by separation", minus/separation)
    print("Count pairs in the bounding grid", len(predictions))


if __name__ == "__main__":
    main()
