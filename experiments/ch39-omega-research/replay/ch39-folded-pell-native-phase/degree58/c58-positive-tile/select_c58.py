"""Select a positive native degree-58 witness from a real defect enclosure."""

from fractions import Fraction as Q
from itertools import count, product
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
PRIOR = HERE / "inputs/sshx-r656-forward-models.3kzpVUKf"
POSITIVE = PRIOR / "c57-positive"
AUDIT = PRIOR / "c57-uniform-audit"
SEPARATING = HERE / "inputs/sshx-r657-portable-boundaries.oDCY95ku/c58-separating-jet"
sys.path.insert(0, str(POSITIVE))
from select_c57 import ATTACHMENT, I2, Interval, native_model, phase_enclosure, polynomial


JET = json.loads((SEPARATING / "c58-certificate.json").read_bytes())
SUFFIX = JET["strict_reference"]
PHASE_JET = tuple(map(Q, JET["Y30_low_to_high"][:30]))
DURATION = Q(153, 5)
CAP = Q(92, 3)


def select(enclose_eta, native=None, phase_jet=PHASE_JET):
    """Return chronological addresses for a sufficiently small positive defect.

    enclose_eta(bits) supplies nested rational bounds of width at most 2**-bits.
    The finite search uses the existence bound proved in PROOF.md.
    """
    if native is None:
        native = native_model()
    for bits in count(16, 16):
        lower, upper = enclose_eta(bits)
        if 0 < lower <= upper < 1 and DURATION * upper / lower < CAP:
            break

    maximum_length = DURATION // lower
    tolerance = lower**30 / 2
    best = None
    for size in range(maximum_length - len(ATTACHMENT) + 1):
        for prefix in product(range(64), repeat=size):
            if native.trace(prefix)[0] != I2:
                continue
            word = bytes(prefix) + ATTACHMENT
            frame, rows = native.trace(word)
            assert frame in native.positive and rows.endswith(SUFFIX)
            for precision in count(bits, 16):
                eta = Interval(*enclose_eta(precision))
                phase = phase_enclosure(rows, eta, precision)
                if phase is not None:
                    error = phase - polynomial(phase_jet, eta)
                    if error.upper - error.lower <= tolerance:
                        break
            score = max(abs(error.lower), abs(error.upper))
            if best is None or score < best[0]:
                best = score, word

    if best is None:
        raise ValueError("No attachment fits the duration bound at this defect")
    return best[1]


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(f"usage: {sys.argv[0]} POSITIVE_RATIONAL_ETA")
    eta = Q(sys.argv[1])
    if not 0 < eta < 1:
        sys.exit("eta must be strictly between zero and one")
    print(json.dumps(list(select(lambda _: (eta, eta)))))
