"""Powers of 3 with a fixed base-64 prefix realize every relative error u.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/single-endpoint-sharpness.py

For q = 3^s everything needed is a closed form in s, so q is never written
out.  For several sentinel prefixes h and targets u the program builds s as
in the note, checks the prefix, checks that every admissible V selects
j = k, and evaluates the ratio of the true excess to delta.
"""

import sys

from flint import arb, ctx

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label)
    if not condition:
        sys.exit(1)


def frac(y):
    return y - y.floor()


def main():
    ctx.prec = 64
    c = arb.const_euler().exp()
    big_h = 64 * c / 63
    check("W/B tends to 1/(4H) = 63/(256 e^gamma) < 1", 1 / (4 * big_h) < 1)
    prefixes = [1, 64 + 5]
    for h in prefixes:
        d = h.bit_length() // 6
        assert 64**d <= h < 2 * 64**d
        for u in (0, arb(1) / 2, 1):
            errors = []
            for k in (10, 40, 160, 640, 2560):
                ctx.prec = 6 * k + 600
                c = arb.const_euler().exp()
                alpha = arb(3).log() / arb(64).log()
                big_h = 64 * c / 63
                beta = 3 * alpha / (2 * big_h)
                log2_3 = arb(3).log() / arb(2).log()
                lo = arb(h).log() / arb(64).log() - d
                hi = arb(h + 1).log() / arb(64).log() - d
                s0 = (64**k / beta - (1 - u) * k / alpha - 3 / beta).floor()
                s = int(s0.unique_fmpz())
                back = 0
                while True:
                    f = frac(s * alpha)
                    if f > lo and f < hi:
                        break
                    if not (f < lo or f > hi):
                        raise AssertionError("unresolved prefix test")
                    s -= 1
                    back += 1
                x = s * alpha
                bits_real = s * log2_3
                if bits_real.floor().unique_fmpz() is None:
                    raise AssertionError("bit length unresolved")
                bits = int(bits_real.floor().unique_fmpz()) + 1
                # W = beta s (1 - 3^(-s-1)); here s > 10^18 and 3^(-s-1) < 2^(-10^6),
                # which is kept as an error ball.
                assert s > 10**6
                w = beta * s + arb(0, 1) * beta * s * arb(2)**(-10**6)
                v_low, v_high = w, w * (1 + arb(1) / bits)
                ok_j = v_low > arb(64)**(k - 1) and v_high < arb(64)**k
                n_k = w / (x * arb(64)**k)
                p_k = (1 / (x + k)).log1p()
                diff = n_k - p_k
                excess = c * diff if diff > 0 else arb(0)
                if not (diff > 0 or diff < 0):
                    raise AssertionError("sign of the excess unresolved")
                delta = c * (k + arb(1) / 2) / (x * (x + k + arb(1) / 2))
                ratio = excess / delta
                errors.append((k, back, ok_j, ratio))
            label = f"h={h}, u={float(u.mid()) if isinstance(u, arb) else u}"
            check(label + ": every admissible V selects j=k for k=10,40,160,640,2560",
                  all(ok for _, _, ok, _ in errors))
            check(label + ": at k=2560, |ratio - u| < 0.12",
                  abs(errors[-1][3] - u) < arb("0.12"))
            # note, section 4: (k + 1/2) |ratio - u| <= 1/2 + 2H + alpha (r + 1) + o(1)
            check(label + ": (k+1/2)|ratio-u| <= 0.51 + 2H + alpha(r+1), r = steps searched back",
                  all(abs(r - u) * (k + arb(1) / 2) < arb("0.51") + 2 * big_h + alpha * (b + 1)
                      for k, b, _, r in errors))
            print("     ratios:", ", ".join(f"k={k}: {r.str(5)} (r={b})" for k, b, _, r in errors))
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
