"""Run the archived audit with package-local paths."""
from pathlib import Path


HERE = Path(__file__).resolve().parent
POSITIVE = HERE / "c58-positive-tile"
AUDIT = HERE / "c58-uniform-audit" / "audit_c58.py"
ARCHIVE = Path("/tmp/ch39-8453-evidence")
PRIOR_LABEL = ARCHIVE / "sshx-r656-forward-models.3kzpVUKf"
JET_LABEL = ARCHIVE / "sshx-r657-portable-boundaries.oDCY95ku/c58-separating-jet"
prior = POSITIVE / "inputs" / PRIOR_LABEL.name
jet = POSITIVE / "inputs" / JET_LABEL.relative_to(ARCHIVE)

source = AUDIT.read_text(encoding="utf-8")
for original, local in (
    (f'SOURCE = Path("{JET_LABEL}")', f"SOURCE = Path({str(jet)!r})"),
    (f'PRIOR = Path("{PRIOR_LABEL / "c57-uniform-audit"}")',
     f'PRIOR = Path({str(prior / "c57-uniform-audit")!r})'),
    ("sha256(Path(path).read_bytes())",
     "sha256((LOCAL_PRIOR / Path(path).relative_to(ARCHIVED_PRIOR)).read_bytes())"),
):
    if source.count(original) != 1:
        raise ValueError(f"Expected one archived path binding for {original}")
    source = source.replace(original, local, 1)

namespace = {
    "__file__": str(AUDIT),
    "__name__": "__main__",
    "LOCAL_PRIOR": prior,
    "ARCHIVED_PRIOR": PRIOR_LABEL,
}
exec(compile(source, str(AUDIT), "exec"), namespace)
