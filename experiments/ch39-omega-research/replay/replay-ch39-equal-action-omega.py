"""Rebuild the pinned Omega import closure and check the standalone experiment."""
import os
from pathlib import Path
import subprocess
import sys

LEAN = ["lean", "+leanprover/lean4:v4.35.0"]


def replay(source_root: Path, output_root: Path, certificate: Path) -> None:
    environment = dict(os.environ, LEAN_SRC_PATH=str(source_root), LEAN_PATH=str(output_root))
    compiled = set()

    def build(source: Path) -> None:
        if source in compiled:
            return
        dependencies = subprocess.check_output(
            [*LEAN, "--src-deps", str(source)], cwd=source_root, env=environment, text=True
        )
        for entry in dependencies.splitlines():
            dependency = Path(entry)
            if dependency.is_relative_to(source_root):
                build(dependency)

        if source == certificate:
            subprocess.run([*LEAN, "-j1", "-DwarningAsError=true", str(source)], cwd=source_root,
                           env=environment, check=True)
            return
        output = output_root / source.relative_to(source_root).with_suffix(".olean")
        output.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run([*LEAN, "-j1", "-o", str(output), str(source)], cwd=source_root,
                       env=environment, check=True)
        compiled.add(source)

    build(certificate)
    print(f"Rebuilt {len(compiled)} Omega modules from source.")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: python3 replay-ch39-equal-action-omega.py OMEGA_SOURCE OLEAN_DIR")
    package = Path(sys.argv[1]).resolve()
    artifacts = Path(sys.argv[2]).resolve()
    artifacts.mkdir(parents=True, exist_ok=False)
    replay(package / "src", artifacts, Path(__file__).resolve().with_name("Ch39EqualActionOmega.lean"))
