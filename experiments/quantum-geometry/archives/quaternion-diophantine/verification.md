# Cycle 17 Phase 1 verification

The bundle supports §23.5 of *The Geometry of Quantum Computation*. The mathematical arguments are in `analysis.md`. [Claim Issue #1158](https://github.com/the-omega-institute/trureturing-books/issues/1158)

## Reproduce the certificate

Run `bash run.sh` with Python providing python-flint 0.9.0, FLINT 3.6.0, SymPy 1.14.0 and mpmath 1.3.0. `PYTHON_BIN` defaults to `/tmp/burnol-cycle8/venv/bin/python`. `LEAN_BIN` defaults to `$HOME/.elan/bin/lean`. The runner pins Lean v4.35.0, commit `eb6cafb7290e8bd5f2937522d8d804f58f02bafc`, and sets each Arb run to one FLINT thread.

Each suite computes its records independently at 256 and 320 bits. Exact data use deterministic JSON encodings of integers, reduced fractions and symbolic identities. The CSV interval endpoints are exact dyadic rationals recovered from the Arb midpoint and radius. At working precision $p$ each saved ball extends the original enclosure on both sides by at least $2^{20-p}\max(1,|\mathrm{lo}|,|\mathrm{hi}|)$. This outward guard leaves room for strict containment even when an input is exactly representable. `verify_agreement.py` uses exact rational comparisons of endpoints and requires every 320-bit interval to lie strictly inside its 256-bit counterpart. The Arb text column is for inspection.

The Lean source uses implicit `Init` and no explicit imports. Its finite Boolean checks cover signed norm-sphere enumeration through 12, the Hurwitz unit trace histogram, the sum of four odd squares mod 8 across all 256 odd residue quadruples, the full Hilbert tables and products for 13 quaternion presentations, matrix generator relations and norm zeros for the three split presentations, and exact traces and valuations for all 36 pole witnesses. The runner requires a successful `by decide +kernel` check and the exact one-line axiom audit. The written arguments cover the universal statements. The class-number-one entries come from Voight's Table 25.4.4, and the suite independently checks the explicit norm-one unit groups and mass arithmetic. [Voight](https://api.crossref.org/works/10.1007/978-3-030-56694-4)

From the bundle directory, the following replays only the sources and compares every generated output byte for byte.

```bash
set -euo pipefail
bundle=$PWD
replay=$(mktemp -d)
python3 - "$replay" <<'PY'
import json
from pathlib import Path
from shutil import copy2
import sys

manifest = json.loads(Path("summary_manifest.json").read_text())
for filename in manifest["source_files"]:
    copy2(filename, Path(sys.argv[1]) / filename)
PY
bash "$replay/run.sh"
python3 - <<'PY' | while IFS= read -r filename; do
    cmp "$bundle/$filename" "$replay/$filename"
done
import json
from pathlib import Path

manifest = json.loads(Path("summary_manifest.json").read_text())
print(*manifest["generated_files"], sep="\n")
PY
(cd "$replay" && shasum -a 256 -c SHA256SUMS)
```

## Live bibliography verification

Each of the eight requested Crossref and arXiv URLs returned HTTP 200. Publisher records supply book pagination and Graduate Texts in Mathematics series volume numbers, as well as the Annals volume and issue.

- Jean-Pierre Serre. *A Course in Arithmetic*. Springer-Verlag New York, Graduate Texts in Mathematics 7, first edition, IX + 119 pp. (1973). [Crossref](https://api.crossref.org/works/10.1007/978-1-4684-9884-4) · [Springer](https://link.springer.com/book/10.1007/978-1-4684-9884-4)
- John Voight. *Quaternion Algebras*. Springer Cham, Graduate Texts in Mathematics 288, first edition, XXIII + 885 pp. (2021). [Crossref](https://api.crossref.org/works/10.1007/978-3-030-56694-4) · [Springer](https://link.springer.com/book/10.1007/978-3-030-56694-4)
- John H. Conway and Derek A. Smith. *On Quaternions and Octonions: Their Geometry, Arithmetic, and Symmetry*. A K Peters/CRC Press, first edition, 172 pp. (2003). [Crossref](https://api.crossref.org/works/10.1201/9781439864180) · [Taylor & Francis](https://www.taylorfrancis.com/books/mono/10.1201/9781439864180/quaternions-octonions-john-conway-derek-smith)
- Bjorn Poonen. *Characterizing integers among rational numbers with a universal-existential formula*. American Journal of Mathematics 131(3), 675–682 (2009). [Crossref](https://api.crossref.org/works/10.1353/ajm.0.0057)
- Jochen Koenigsmann. *Defining ℤ in ℚ*. Annals of Mathematics 183(1), 73–93 (2016). The arXiv record confirms the title and author and dates the initial preprint to 15 November 2010. [Crossref](https://api.crossref.org/works/10.4007/annals.2016.183.1.2) · [arXiv](https://arxiv.org/abs/1011.3424) · [Annals](https://annals.math.princeton.edu/2016/183-1/p02)
- Nicolas Daans. *Universally defining ℤ in ℚ with 10 quantifiers*. Journal of the London Mathematical Society 109(2), e12864 (2024). The arXiv record confirms the title, author and DOI and dates the initial preprint to 5 January 2023. [Crossref](https://api.crossref.org/works/10.1112/jlms.12864) · [arXiv](https://arxiv.org/abs/2301.02107)
