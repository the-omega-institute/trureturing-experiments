"""Cold-build and replay the paired native ray readout using the shared pinned-source driver."""
import argparse
from pathlib import Path
from runpy import run_path
import tempfile


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("trureturing", type=Path, help="checkout containing the pinned trureturing sources")
    args = p.parse_args()
    rebuild = run_path(str(Path(__file__).with_name("replay-native-axis-triples.py")))["rebuild"]
    with tempfile.TemporaryDirectory(prefix="omega-clock-ray-readout-") as directory:
        rebuild(args.trureturing.resolve(), Path(directory).resolve(),
                extra=("OmegaClockParity", "OmegaClockRayReadout"), roots=("OmegaClockRayReadout",),
                entrypoint="ReplayClockRayReadout.lean",
                expected="5 roots and 325 transitive declarations in fresh kernel, zero axioms")
