"""Interval-name selector for the strict degree-57 native witness."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import count, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
RANKING = HERE / "inputs/c57-ranking"
PINNED = RANKING / "inputs/c56-uniform/inputs/pinned.lean"
PINNED_HASH = "5f36daf71d2d4159c4a7863e8293ce9ccf014599f52e733def01335cb22fc2f7"
sys.path.insert(0, str(RANKING / "inputs/c56-positive"))
from select_c56 import I2, Interval, Native, phase_enclosure, polynomial

ATTACHMENT = bytes([0, 10] + [0] * 3 + [8] * 54 + [1, 37])
SUFFIX = "10" * 27 + "21"
PHASE_JET = tuple(map(Q, json.loads((RANKING / "certificate.json").read_bytes())
                     ["suffix_ranking"]["Y28_low_to_high"]))


def native_model():
    source = PINNED.read_bytes()
    if sha256(source).hexdigest() != PINNED_HASH:
        raise ValueError("Pinned model hash mismatch")
    return Native(source.decode())


def select(enclose_eta, native=None, phase_jet=PHASE_JET):
    """Return addresses for a sufficiently small positive defect.

    enclose_eta(bits) supplies nested rational bounds of width at most
    2**-bits. The finite search has a proof of existence in PROOF.md.
    """
    if native is None:
        native = native_model()
    for bits in count(16, 16):
        lower, upper = enclose_eta(bits)
        if 0 < lower <= upper < 1 and Q(153, 5) * upper / lower < Q(92, 3):
            break

    cap = Q(153, 5) // lower
    unit = lower**29
    best = None
    for size in range(cap - len(ATTACHMENT) + 1):
        for prefix in product(range(64), repeat=size):
            if native.trace(prefix)[0] != I2:
                continue
            word = bytes(prefix) + ATTACHMENT
            end, rows = native.trace(word)
            assert end in native.positive and rows.endswith("0" + SUFFIX)
            for precision in count(bits, 16):
                eta = Interval(*enclose_eta(precision))
                phase = phase_enclosure(rows, eta, precision)
                if phase is not None:
                    deficit = polynomial(phase_jet, eta) - phase
                    if deficit.upper - deficit.lower <= unit / 2:
                        break
            if deficit.lower >= unit / 2 and (best is None or deficit.upper < best[0]):
                best = deficit.upper, word

    if best is None:
        raise ValueError("No qualifying word at the supplied defect")
    return best[1]
