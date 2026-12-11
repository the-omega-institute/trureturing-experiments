"""Interrupt the second GPU chunk and the first control, then read the persisted evidence."""
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import ModuleType, SimpleNamespace


def load(path):
    spec = importlib.util.spec_from_file_location(path.name.split(".")[0], path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def verify(library, grid, writer, paper):
    operator = load(library)
    publisher = load(writer)
    previous = json.loads(paper.read_text().split("```json\n")[1].split("\n```")[0])
    arb = ModuleType("certified_fixture")
    arb.certify = lambda *_: (previous["rational_intervals_a_b_d"], previous["input_certification"])

    class Comparison:
        def __init__(self):
            self.count = 0

        def record(self, *args):
            self.count += 1

        def summary(self):
            return {"compared_count": self.count}

    for failure, covered in ((1, 0), (3, 2), (200, 4)):
        class InterruptedMps:
            def __init__(self, intervals):
                pass

            def chunk(self, first, last):
                if first == failure:
                    raise RuntimeError("controlled GPU interruption")
                count = last - first + 1
                return {method: ([[0, 0, 0]] * count, [0] * count, [0] * count, [0] * count)
                        for method in ("naive", "centered")}

            def summary(self):
                return {"executed": True}

        backend = SimpleNamespace(MpsCandidates=InterruptedMps, Comparison=Comparison)
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "existing.md"
            out.write_text("previous evidence\n")
            runtime = root / "run.json"
            settings = dict(first=1, last=4, chunk=2, precision=256, digits=40, mode="mps")
            report = dict(status="incomplete", settings=settings, runtime_record=str(runtime))
            assert operator.execute(report, settings, arb, backend, publisher, grid, root, runtime, out) == 1
            saved = json.loads(runtime.read_bytes())
            assert "controlled GPU interruption" in saved["error"]
            assert saved["status"] == saved["mathematical_status"] == "incomplete"
            assert saved["coverage"]["completed_intervals"] == ([[1, covered]] if covered else [])
            assert saved["coverage"]["unresolved_ranges"] == ([[covered + 1, 4]] if covered < 4 else [])
            assert saved["coverage"]["requested_interval"] == [1, 4]
            assert saved["coverage"]["attempted_count"] == saved["coverage"]["classified_count"] == covered
            assert saved["coverage"]["expected_count"] == 4 and saved["coverage"]["unresolved_count"] == 4 - covered
            assert saved["schur_reconstruction_identity_checked_count"] == covered
            assert sum(saved["exact_counts"]["entrywise"].values()) == covered
            assert saved["gpu_comparisons"]["naive"]["compared_count"] == covered
            rows = "".join(f"{m},{m},{m},{-m},singular,singular\n" for m in range(1, covered + 1))
            assert saved["classification_sha256"] == hashlib.sha256(rows.encode()).hexdigest()
            assert not saved["digest_complete_for_requested_interval"]
            assert not saved["all_positive_integer_resolutions_classified"]
            assert out.read_text() == "previous evidence\n"
    print("Interrupted MPS preserved 0, 2 and 4 certified rows", flush=True)


if __name__ == "__main__":
    verify(*(Path(arg).resolve() for arg in sys.argv[1:]))
