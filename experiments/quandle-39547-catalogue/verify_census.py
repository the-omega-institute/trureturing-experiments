"""Cross-check all per-order counts and signatures using a second orbit routine."""

from pathlib import Path
import subprocess
import zipfile

from probe import ARCHIVE, COUNTS, zip_member


def run():
    with zipfile.ZipFile(ARCHIVE) as catalogue:
        for order in COUNTS:
            member_args = [str(value) for value in zip_member(catalogue, order)]
            data = subprocess.check_output(
                ["./orbit_census", str(order), str(ARCHIVE), *member_args], text=True
            )
            reference = Path(f"order-{order}.txt").read_text().splitlines()
            expected = [line for line in reference if not line.startswith("witness ")]
            if data.splitlines() != expected:
                raise ValueError(f"orbit census differs at order {order}")
            print(data.splitlines()[0], flush=True)


if __name__ == "__main__":
    run()
