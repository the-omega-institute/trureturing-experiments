"""Rebuild the native-axis proofs from their pinned trureturing sources and replay the five roots."""
import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile

PIN = "3c2b40898227cb21e1bb59aaa3060dec83c488d8"
PROOF = Path(__file__).resolve().parent
IMPORT = re.compile(r"^\s*(?:(?:public|private|meta)\s+)*import\s+(?:all\s+)?([\w.]+)", re.M)
CONFIG = """name = "trureturing"
[[lean_lib]]
name = "OmegaChecks.InitCompiler"
[[lean_lib]]
name = "OmegaInit"
plugins = ["OmegaChecks.InitCompiler:shared"]
needs = ["OmegaChecks.InitCompiler:shared"]
[[lean_lib]]
name = "OmegaMath"
[[lean_lib]]
name = "OmegaNativeAxisTriples"
"""


def rebuild(repo, temp, *, extra=(), roots=("OmegaNativeAxisTriples", "OmegaMath.Ternion.Heap.Core"),
            entrypoint="ReplayNativeAxisTriples.lean",
            expected="5 roots and 286 transitive declarations in fresh kernel, zero axioms"):
    def blob(file):
        return subprocess.check_output(["git", "-C", str(repo), "show", PIN + ":" + file])

    def source_path(module):
        return Path(*module.split(".")).with_suffix(".lean")

    def write(path, data):
        dest = temp / path
        dest.parent.mkdir(exist_ok=True, parents=True)
        dest.write_bytes(data)

    def run(*args, **kwargs):
        return subprocess.run(args, cwd=temp, env=env, check=True, **kwargs)

    env = os.environ.copy()
    env.pop("LEAN_PATH", None)
    write("lean-toolchain", blob("lean-toolchain"))
    config = CONFIG + "".join(f'[[lean_lib]]\nname = "{name}"\n' for name in extra)
    write("lakefile.toml", config.encode())
    print("Pin", PIN, flush=True)
    run("lean", "--version")
    for path in subprocess.check_output(
        ["git", "-C", str(repo), "ls-tree", "-r", "--name-only", PIN, "--",
         "src/OmegaChecks/InitCompiler", "src/OmegaChecks/InitCompiler.lean"], text=True
    ).splitlines():
        if path.endswith(".lean"):
            write(path.removeprefix("src/"), blob(path))

    local = {"OmegaNativeAxisTriples", *extra}
    modules = set()

    def visit(name):
        if name in modules:
            return
        modules.add(name)
        path = source_path(name)
        if name in local:
            data = (PROOF / path).read_bytes()
        else:
            if not name.startswith(("OmegaInit.", "OmegaMath.")):
                raise ValueError(f"unexpected mathematical import {name}")
            source_dir = "strict" if name.startswith("OmegaInit.") else "src"
            data = blob(f"{source_dir}/{path.as_posix()}")
        write(path, data)
        for imported in IMPORT.findall(data.decode()):
            visit(imported)

    for name in roots:
        visit(name)
    run("lake", "build", *("+" + name + ":olean" for name in roots))
    lib = temp / ".lake/build/lib/lean"
    utility = Path("OmegaChecks/InitPort/StrictReplay.lean")
    write(utility, blob("src/" + utility.as_posix()))
    host = temp / "host"
    utility_out = (host / utility).with_suffix(".olean")
    utility_out.parent.mkdir(parents=True)
    run("lean", "-o", str(utility_out), str(utility))
    env["LEAN_PATH"] = str(host)
    result = run("lean", "--run", str(PROOF / entrypoint), str(lib),
                 stdout=subprocess.PIPE, text=True).stdout
    print(result, end="")
    first, *observed = result.splitlines()
    if first != expected or set(observed) != modules:
        raise RuntimeError("the observed strict closure differs from the certificate")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trureturing", type=Path, help="local Git repository containing the pinned revision")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="omega-native-axis-") as directory:
        rebuild(args.trureturing.resolve(), Path(directory).resolve())
