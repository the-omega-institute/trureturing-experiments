# Cycle 16 Phase 1 verification

This archive accompanies §32.8 of *The Geometry of Quantum Computation*. The scope covers the signed spinor lift, quadratic extensions, norm-5 Hecke operators, and D-finite jets. [Claim issue #1126](https://github.com/the-omega-institute/trureturing-books/issues/1126)

## Replay

Run `bash run.sh` in the bundle directory. `PYTHON_BIN` defaults to `/tmp/burnol-cycle8/venv/bin/python` and `LEAN_BIN` to `$HOME/.elan/bin/lean`. The runner checks python-flint 0.9.0, FLINT 3.6.0, SymPy 1.14.0, mpmath 1.3.0 and Lean v4.35.0 from commit `eb6cafb7290e8bd5f2937522d8d804f58f02bafc`. Python uses one FLINT thread at each of 256 and 320 bits.

CSV keys are unique and sorted. Exact values use canonical JSON encodings of rational, integer, or algebraic data. For a ball, the two stored endpoints are exact dyadic rationals obtained from the Arb midpoint and radius. The source computation first verifies the applicable inequalities on its Arb enclosures. The CSV intervals then add an outward precision-scaled guard of $2^{20-p}\max(1,|\mathrm{lo}|,|\mathrm{hi}|)$ at precision $p$. This preserves the enclosure and gives room for strict nesting even for exactly representable inputs. The exact stored endpoints determine both the overlap and strict containment checks. The printable Arb column is for inspection.

The Lean checker uses implicit `Init`, normalized `Int` and `Nat` rational arithmetic, and `by decide +kernel`. It checks the finite Gram determinants via fraction-free elimination, the primitive signed orbit and finite fidelity identities, the quadratic identities, the degree-one Hecke average, the degree-eight jet identities, and the Machin tangent chain. The runner checks for explicit imports and requires the exact one-line axiom audit. The written arguments in `analysis.md` establish the universal statements. The rational and Arb spectra are produced by the Python suite.

To replay from source files alone and compare the outputs, run the following from the published bundle directory.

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

## Verified bibliography

Each linked metadata endpoint returned HTTP 200.

- A. Lubotzky, R. Phillips and P. Sarnak. *Hecke operators and distributing points on the sphere I*. Communications on Pure and Applied Mathematics 39 (S1), S149–S186 (1986). [Crossref](https://api.crossref.org/works/10.1002/cpa.3160390710)
- A. Lubotzky, R. Phillips and P. Sarnak. *Hecke operators and distributing points on S². II*. Communications on Pure and Applied Mathematics 40 (4), 401–420 (1987). [Crossref](https://api.crossref.org/works/10.1002/cpa.3160400402)
- A. Lubotzky, R. Phillips and P. Sarnak. *Ramanujan graphs*. Combinatorica 8 (3), 261–277 (1988). [Crossref](https://api.crossref.org/works/10.1007/BF02126799)
- Ori Parzanchevski and Peter Sarnak. *Super-Golden-Gates for PU(2)*. Advances in Mathematics 327, 869–901 (2018). Crossref supplies volume and pagination with the issue field absent. The arXiv record dates the preprint to 7 April 2017 and confirms the title, authors, and DOI. [Crossref](https://api.crossref.org/works/10.1016/j.aim.2017.06.022) · [arXiv](https://arxiv.org/abs/1704.02106)
- R. P. Stanley. *Differentiably Finite Power Series*. European Journal of Combinatorics 1 (2), 175–188 (1980). [Crossref](https://api.crossref.org/works/10.1016/S0195-6698(80)80051-5)
- Giuliana Davidoff, Peter Sarnak and Alain Valette. *Elementary Number Theory, Group Theory and Ramanujan Graphs*. Cambridge University Press, London Mathematical Society Student Texts 55, first edition, 156 pp. (2003 print, 2009 online). This edition is a monograph. Cambridge lists January 2003 as the print publication date and 18 December 2009 as the online publication date. Crossref reports 2001 in its print date field and agrees on the online date. [Crossref](https://api.crossref.org/works/10.1017/CBO9780511615825) · [Cambridge](https://www.cambridge.org/core/books/elementary-number-theory-group-theory-and-ramanujan-graphs/7932F64548F1B38B95AA2593E0B986B2)
