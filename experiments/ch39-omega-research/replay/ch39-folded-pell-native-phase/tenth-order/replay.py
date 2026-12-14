"""Validate the original archive and reproduce its passing replay outputs."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path, PurePosixPath
from runpy import run_path
import subprocess
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unpack(output, check_sources):
    pins = json.loads((HERE / "inputs.json").read_bytes())
    for name, entry in pins["runtime"].items():
        actual = (HERE.parent / name).read_bytes()
        require(sha256(actual).hexdigest() == entry["sha256"], name)
        if check_sources:
            require(actual == Path(entry["source"]).read_bytes(), entry["source"])

    original = output / "originals"
    members = pins["originals"]
    with ZipFile(HERE / "originals.zip") as archive:
        require(archive.namelist() == sorted(members), "Original ZIP member list differs")
        for member in archive.infolist():
            name = member.filename
            parts = PurePosixPath(name).parts
            require(not name.startswith("/") and "\\" not in name and ".." not in parts
                    and PurePosixPath(name).as_posix() == name, name)
            require(member.date_time == (1980, 1, 1, 0, 0, 0)
                    and member.create_system == 3 and member.external_attr == 0o100644 << 16,
                    f"Original ZIP metadata differs: {name}")
            entry = members[name]
            raw = archive.read(member)
            require(len(raw) == entry["bytes"] and sha256(raw).hexdigest() == entry["sha256"], name)
            if check_sources:
                require(raw == Path(entry["source"]).read_bytes(), entry["source"])
            destination = original / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(raw)

    for display, archived in (("PROOF.md", "R591/PROOF.md"),
                              ("REVIEW-lower.md", "R592-lower/REVIEW.md"),
                              ("REVIEW-upper.md", "R592-upper/REVIEW.md")):
        require((HERE / display).read_bytes() == (original / archived).read_bytes(), display)
    return {"original_members": len(members), "inherited_files": len(pins["runtime"])}


def run_original(script, args):
    script = Path(script).resolve()
    sys.argv = [str(script), *args]
    sys.path.insert(0, str(script.parent))
    module = run_path(str(script))
    if script.name in ("find_tail.py", "verify_finite.py"):
        maintained = run_path(str(HERE.parent / "seventh-order/check_native.py"))
        gates, keys, reader, _ = maintained["read_model"]()
        native = (module["native"] if script.name == "find_tail.py"
                  else module["prior"].native)
        native["read_model"] = lambda: (gates, keys, reader)
    module["main"]()


class Replay:
    def __init__(self, output, python, upper_python, jobs):
        self.output = output
        self.original = output / "originals"
        self.commands = {}
        self.python = python
        self.upper_python = upper_python
        self.jobs = jobs

    def capture(self, name, cwd, command, expected=None, sympy=False):
        env = {"LC_ALL": "C", "PATH": os.defpath, "TMPDIR": str(self.output)}
        if sympy and "PYTHONPATH" in os.environ:
            env["PYTHONPATH"] = os.environ["PYTHONPATH"]
        prefix = self.output / name

        def following(extension):
            return prefix.with_suffix(f".{extension}")

        following("argv.json").write_text(json.dumps(
            {"cwd": str(cwd), "argv": command, "environment": env}, indent=2
        ) + "\n")
        with following("stdout").open("wb") as stdout, following("stderr").open("wb") as stderr:
            status = subprocess.run(command, cwd=cwd, env=env, stdout=stdout, stderr=stderr).returncode
        following("exit").write_text(f"{status}\n")
        require(status == 0, f"{name} exited {status}. See {following('stderr')}.")
        require(following("stderr").read_bytes() == b"", f"Unexpected stderr: {name}")
        result = {"exit": status}
        if expected is not None:
            for extension in ("stdout", "stderr", "exit"):
                raw = expected.with_suffix(f".{extension}").read_bytes()
                require(following(extension).read_bytes() == raw, f"{name} {extension} differs")
            result["raw_receipt_match"] = True
        self.commands[name] = result
        return following("stdout")

    def run(self):
        legacy = self.original / "R591"
        lower = self.original / "R592-lower"
        upper = self.original / "R592-upper"
        historical = self.original / "R591-ninth-portable"

        self.capture("toolchain", self.output, [self.python, "-B", "-c",
                     "import platform, sympy; print(platform.python_version()); print(sympy.__version__)"],
                     legacy / "replay/toolchain", sympy=True)
        self.capture("upper-toolchain", self.output, [self.upper_python, "-B", "--version"])
        for location, names in ((legacy, ("inputs", "outputs")), (upper, ("inputs", "outputs"))):
            for name in names:
                self.capture(f"{location.name}-{name}", location, ["sha256sum", "-c", f"{name}.sha256"])

        for name, directory, script in (
            ("seventh-order-native", "seventh-order", "check_native.py"),
            ("seventh-order-radial", "seventh-order", "check_radial.py"),
            ("eighth-order-exact", "eighth-order", "check_exact.py"),
            ("finite-samples", "eighth-order", "replay_samples.py"),
            ("ninth-order-exact", "ninth-order", "check_exact.py"),
        ):
            self.capture(name, HERE.parent / directory, [self.python, "-IBS", script], historical / name)

        driver = [self.python, "-B", str(Path(__file__).resolve()), "_original"]
        for name, script in (("tenth", "verify_tenth.py"), ("tail", "find_tail.py"),
                             ("finite", "verify_finite.py")):
            self.capture(name, legacy, [*driver, script, str(self.output)],
                         legacy / "replay" / name, sympy=True)
        legacy_words = self.compare_words(self.output, legacy / "replay", "word-*.bin")

        self.capture("independent-lower", lower, [self.python, "-B", "audit_lower.py"],
                     lower / "replay/independent", sympy=True)
        # The review's table checker uses these paths. Keep the extracted archive intact.
        lower_check = self.output / "lower-table-check"
        lower_check.mkdir()
        (lower_check / "replay").mkdir()
        (lower_check / "originals").symlink_to(lower / "originals", target_is_directory=True)
        (lower_check / "compare.py").write_bytes((lower / "compare.py").read_bytes())
        (lower_check / "replay/independent.stdout").symlink_to(self.output / "independent-lower.stdout")
        for named, prefix in (("r589", lower / "replay/r589-original"), ("r591", self.output / "tenth")):
            for extension in ("stdout", "stderr", "exit"):
                (lower_check / f"replay/{named}-original.{extension}").symlink_to(
                    prefix.with_suffix(f".{extension}")
                )
        self.capture("independent-lower-tables", lower_check,
                     [self.python, "-B", "compare.py"], lower / "replay/tables")

        for name in ("native", "jets"):
            self.capture(f"independent-upper-{name}", upper, [self.upper_python, "-B", f"{name}.py"],
                         upper / f"runs/{name}")
        # Reuse the historical relative word paths so stdout remains byte-identical.
        upper_check = self.output / "upper-finite-check"
        upper_check.mkdir()
        (upper_check / "runs").mkdir()
        for name in ("finite-parallel.py", "finite.py", "finite-inputs.json", "jets.py", "native.py"):
            (upper_check / name).write_bytes((upper / name).read_bytes())
        (upper_check / "originals").symlink_to(upper / "originals", target_is_directory=True)
        self.capture("independent-upper-finite", upper_check,
                     [self.upper_python, "-B", "finite-parallel.py", "finite-inputs.json",
                      "runs/words-parallel", str(self.jobs)], upper / "runs/finite-parallel")
        upper_words = self.compare_words(upper_check / "runs/words-parallel",
                                         upper / "runs/words-parallel", "*.bin")
        self.capture("independent-upper-summary", upper, [self.upper_python, "-B", "summarize.py"],
                     upper / "runs/summary")
        return {"commands": self.commands, "raw_binary_word_matches": legacy_words + upper_words,
                "tenth_order_coefficient": str(Fraction(
                    json.loads((self.output / "tenth.stdout").read_bytes())["minimum_tenth_coefficient"]
                ))}

    @staticmethod
    def compare_words(actual, expected, pattern):
        names = {path.name for path in expected.glob(pattern)}
        require(names and {path.name for path in actual.glob(pattern)} == names, f"Word set: {actual}")
        for name in sorted(names):
            require((actual / name).read_bytes() == (expected / name).read_bytes(), name)
        return len(names)


def main():
    if len(sys.argv) >= 3 and sys.argv[1] == "_original":
        run_original(sys.argv[2], sys.argv[3:])
        return

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for receipts and words")
    parser.add_argument("--python", default=sys.executable, help="path to Python with SymPy 1.14.0")
    parser.add_argument("--upper-python", default=sys.executable, help="path to Python for the upper audit")
    parser.add_argument("--jobs", type=int, default=8, help="workers for the upper audit's finite fold")
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--check-sources", action="store_true", help="also match local source paths")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir()
    result = unpack(output, args.check_sources)
    if not args.archive_only:
        result.update(Replay(output, args.python, args.upper_python, args.jobs).run())
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
