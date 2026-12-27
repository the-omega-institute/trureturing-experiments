"""Certify zero-prefix-words.txt: two gate words for each of the first 32768 zeta zeros.

Needs python-flint (tested with 0.9.0).  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/zero-prefix-words.py          compare with the stored file
    python3 experiments/quantum-geometry/ch38-s18-notes/zero-prefix-words.py --write  write the file
For the ordinate g the first word has bit j set if cos(g log p_j) < 0, the second one if cos(2 g log p_j) < 0,
p_j = 2, 3, 5, 7, 11, 13.  Each word is one character of ALPHABET.  All signs are decided by 64-bit intervals.
The zeros are computed in blocks on all processors. About ten minutes of processor time.
"""

import sys
from multiprocessing import Pool
from pathlib import Path

from flint import acb, arb, ctx

from notes_common import check, finish

ALPHABET = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz-_"
COUNT = 32768
FILE = Path(__file__).with_name("zero-prefix-words.txt")

BLOCK = 256


def block(first):
    """Ends of the ordinates of one block, and its words (None if some sign is undecided)."""
    ctx.prec = 64
    g = [z.imag for z in acb.zeta_zeros(first, min(BLOCK, COUNT + 2 - first))]
    logs = [arb(p).log() for p in (2, 3, 5, 7, 11, 13)]
    decided, out = True, []
    for x in g:
        for beat in (1, 2):
            n = 0
            for j, lp in enumerate(logs):
                c = (beat*x*lp).cos()
                decided = decided and bool(c < 0 or c > 0)
                n |= (1 << j) if c < 0 else 0
            out.append(ALPHABET[n])
    ordered = all(a.upper() < b.lower() for a, b in zip(g, g[1:]))
    # exact dyadic numbers (mantissa, exponent) are passed between the processes
    ends = [tuple(int(v) for v in e.man_exp()) for e in (g[0].lower(), g[0].upper(), g[-1].lower(), g[-1].upper())]
    return ordered, decided, ends, "".join(out)


def number(e):
    return arb(e[0])*arb(2)**e[1]


if __name__ == "__main__":
    ctx.prec = 64
    with Pool() as pool:
        parts = pool.map(block, range(1, COUNT + 2, BLOCK), chunksize=1)
    check("ordinates separated and increasing", all(p[0] for p in parts)
          and all(number(p[2][3]) < number(q[2][0]) for p, q in zip(parts, parts[1:])))
    # COUNT + 1 ordinates were computed; the last block holds only the last one.
    below, above = parts[-2][2][3], parts[-1][2][0]
    cut = (number(below) + number(above))/2
    check("counting function: no zero below the first ordinate, %d below the cut" % COUNT,
          (number(parts[0][2][0])/2).zeta_nzeros().unique_fmpz() == 0
          and number(below) < cut and cut < number(above) and cut.zeta_nzeros().unique_fmpz() == COUNT)
    check("all %d cosine signs decided" % (12*COUNT), all(p[1] for p in parts))
    words = "".join(p[3] for p in parts)[:2*COUNT]
    text = "".join(words[i:i + 128] + "\n" for i in range(0, 2*COUNT, 128))
    if "--write" in sys.argv[1:]:
        FILE.write_text(text, encoding="ascii")
    check("stored file agrees", FILE.read_text(encoding="ascii") == text)
    finish()
