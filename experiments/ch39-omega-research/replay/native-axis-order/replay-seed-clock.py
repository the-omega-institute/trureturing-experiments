"""Cold-build and replay the two-tick seed obstruction using the shared pinned-source driver."""
import argparse
from pathlib import Path
from runpy import run_path
import tempfile


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("trureturing", type=Path, help="checkout containing the pinned trureturing sources")
    args = p.parse_args()
    rebuild = run_path(str(Path(__file__).with_name("replay-native-axis-triples.py")))["rebuild"]
    with tempfile.TemporaryDirectory(prefix="omega-seed-clock-") as directory:
        rebuild(args.trureturing.resolve(), Path(directory).resolve(),
                extra=("OmegaClockParity", "OmegaClockRayReadout", "OmegaSeedClock"), roots=("OmegaSeedClock",),
                entrypoint="ReplaySeedClock.lean",
                expected="4 roots and 310 transitive declarations in fresh kernel, zero axioms")
