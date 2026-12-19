"""Recompute the closed lower continuation panel and its exact receipt."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

source = Path(__file__).resolve().parent
sys.path.insert(0, str(source))
from frontier import c, cover
from verify_frontier import replay_closed


def replay():
    c.verify_moments()
    c.verify_atom_moments()
    c.verify_mixed_weights()
    with TemporaryDirectory(prefix="chapter39-lower-panel-") as temp:
        path = Path(temp) / "panel.json"
        with redirect_stdout(sys.stderr):
            cover(Q(48437, 200000), Q(24219, 100000), Q(65441, 200000), 32, path)
        raw = path.read_bytes()
        receipt = json.loads(raw)
        replay_closed(receipt)
    digest = sha256(raw).hexdigest()
    assert digest == "b220233cd7cfe14a561e25126d92de9f6ab15deb66ffe39f166acd98f8f6505a"
    summary = receipt["summary"]
    return {
        "closed_y": summary["closed_y"],
        "marked_square": summary["mark"],
        "terminal_leaves": summary["terminal_leaves"],
        "phase_digest": summary["phase_sha256"],
        "receipt_sha256": digest,
    }


if __name__ == "__main__":
    print(json.dumps(replay(), sort_keys=True, separators=(",", ":"), allow_nan=False))
