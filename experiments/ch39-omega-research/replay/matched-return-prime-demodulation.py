"""Certify finite prime-weighted averages of actual two-beat gate rows."""

from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

odd_trace_row = run_path(str(Path(__file__).with_name("matched-return-odd-zero.py")))["odd_trace_row"]


def main():
    ctx.prec = 160
    logs = [arb(p).log() for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)]
    totals = [[arb(0) for _ in range(3)] for _ in range(3)]
    bounds = {5: arb("0.1231"), 142: arb("0.04484"), 512: arb("0.06335")}
    for count, zero in enumerate(acb.zeta_zeros(1, max(bounds)), 1):
        row = [arb(int(value)) / 2 for value in odd_trace_row(zero, logs)]
        tag = [(zero.imag * value).cos() for value in logs[:3]]
        for j in range(3):
            for k in range(3):
                totals[j][k] += tag[j] * row[k]
        if count in bounds:
            matrix = arb_mat([[x / count for x in line] for line in totals])
            gram = matrix.transpose() * matrix
            lower = bounds[count]
            for j in range(3):
                gram[j, j] -= lower**2
            # Sylvester's criterion for the symmetric Gram minus lower^2 I.
            for degree in range(1, 4):
                assert arb_mat([[gram[j, k] for k in range(degree)] for j in range(degree)]).det() > 0
            print(f"{count} zeros: smallest singular value > {float(lower)}")


if __name__ == "__main__":
    main()
