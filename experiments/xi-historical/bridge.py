"""Expose the historical author's methods via the current native component interface."""
from pathlib import Path
import sys


def reference():
    # The loader registers __file__ after module initialization.
    path = Path(module.__file__).resolve().parent
    return load(path)


def load(distribution):
    imports = str(distribution/"author.pyz") + "/reference/tools/scripts/agent"
    sys.path.insert(0, imports)
    try:
        import xi_quantization as author
        return author
    finally:
        sys.path.remove(imports)


if role == "arb":
    def certify(precision, digits):
        if not 128 <= precision <= 2048 or not 18 <= digits <= 100:
            raise ValueError("unsupported precision/digits")
        return reference().generate_inputs(precision, digits)
    module.certify = certify

elif role == "mps":
    def candidates(intervals):
        return reference().MpsCandidates(intervals)

    class Comparison:
        def __init__(self):
            self.author = reference()
            self.state = self.author.comparison_summary()

        def record(self, m, bins, direct, schur, compared):
            self.author.compare_candidate(self.state, m, list(bins), direct, schur, compared)

        def summary(self):
            return self.state

    module.MpsCandidates = candidates
    module.Comparison = Comparison

elif role == "publication":
    def publish(report, root, destination):
        author = reference()
        # The author's writer derives the host root from the old script location.
        # Execute that exact function with the current mathematical host as its scope.
        from types import FunctionType
        original = author.publish_report
        globals_ = dict(original.__globals__, __file__=str(Path(root)/"tools/scripts/agent/xi_quantization.py"))
        FunctionType(original.__code__, globals_)(destination, report)

    def finish(report, runtime, root, destination):
        author = reference()
        if report["mathematical_status"] == "complete":
            report["status"] = "publication_unconfirmed"
        try:
            author.state_store.atomic_json(runtime, report)
            if report["mathematical_status"] == "complete":
                try:
                    publish(report, root, destination)
                except (Exception, KeyboardInterrupt) as error:
                    report.update(status="publication_failed", error=f"{type(error).__name__}: {error}")
                else:
                    report["status"] = "complete"
                author.state_store.atomic_json(runtime, report)
        except (Exception, KeyboardInterrupt) as error:
            report["runtime_record_error"] = f"{type(error).__name__}: {error}"
            if report["status"] != "publication_failed":
                report["status"] = "recording_failed"

    module.publish = publish
    module.finish = finish
