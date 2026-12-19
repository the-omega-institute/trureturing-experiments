# Archived verification bundles

Each directory holds one verification bundle cited by the book [Geometric Intuition for Quantum Computing](https://github.com/the-omega-institute/trureturing-books). A bundle contains the replay scripts, the interval certificates and, where listed below, one Lean file of finite checks.

The files are byte-for-byte the bundles as first published. Each `SHA256SUMS` therefore still applies, and so do the checksums quoted in the book. To check a bundle, run this from inside its directory:

```sh
sha256sum -c SHA256SUMS
```

| Directory | Book section | Lean check | First published |
| --- | --- | --- | --- |
| `bell-tetrahedron-pt-rank` | 13.2, Bell states | `bell_tetrahedron_pt_rank_check.lean` | 2026-11-25 |
| `omega-prime-sieve` | 22.3, finite prime sieves | `omega_prime_sieve_check.lean` | 2026-11-23 |
| `quaternion-diophantine` | 23.5, quaternion norm spheres | `quaternion_diophantine_check.lean` | 2026-11-24 |
| `golden-self-reference` | 24.3, golden self-reference | `golden_self_reference_check.lean` | 2026-11-24 |
| `dottie-taylor-octahedral` | 24.4, cosine and spherical fixed points | `dottie_taylor_octahedral_check.lean` | 2026-11-24 |
| `eth-horizon-cone-tseitin` | 26.3, exponential time hypothesis and horizons | `eth_horizon_cone_tseitin_check.lean` | 2026-11-24 |
| `critical-line-half-density` | 31.1.2, half density on the critical line | none | 2026-11-23 |
| `arithmetic-pivot-resonant-tunneling` | 31.2, arithmetic pivots | none | 2026-11-23 |
| `riemann-spectral-polishing` | 31.6, spectral polishing | none | 2026-11-23 |
| `math-omega-finite-rational` | 32.7, finite rational mathematics | `math_omega_finite_rational_check.lean` | 2026-11-24 |
| `omega-math-extensions` | 32.8, OmegaMath extensions | `omega_math_extensions_check.lean` | 2026-11-23 |
| `klein64-one-cell-nine-twentieths` | Appendix J.5.23, one cell in the second share | none | 2026-12-19 |
| `klein64-retention-three-eighths` | Appendix J.5.24, retention up to 3/8 | none | 2026-12-19 |
| `klein64-one-cell-high-619-800` | Appendix J.5.25, one cell in the second share up to 619/800 | none | 2026-12-19 |
| `klein64-one-cell-high-39-40` | Appendix J.5.25, one cell in the second share from 619/800 to 39/40 | none | 2026-12-19 |
| `nyman-beurling-gram-solver` | Appendix N, Nyman-Beurling Gram solver | none | 2026-11-22 |
| `paley-wiener-gram-certificates` | Appendix N, Paley-Wiener Gram certificates | none | 2026-11-22 |
| `open-mps-quotient-witness` | not cited by the book; open-boundary matrix product states at five sites | `open_mps_quotient_witness_check.lean` | 2026-11-25 |

Section numbers follow the book at the time of archiving. The book links to the exact commit of this repository that it uses.

## Two incomplete checksum lists

In `nyman-beurling-gram-solver` and `paley-wiener-gram-certificates`, `SHA256SUMS` also lists run logs and helper files that were never part of the published bundle. `sha256sum -c` reports those entries as missing. Every file that is present matches its entry.

In `klein64-one-cell-high-619-800`, the bundle-level `SHA256SUMS` is complete. The inner file `impl-1/SHA256SUMS` is the list written at run time; it also names the compiled program and seven numerical scripts that are not in the bundle, so `sha256sum -c` run inside `impl-1/` reports eight entries as missing.

## The Lean files

Each Lean file imports nothing beyond `Init` and proves one combined finite check by kernel evaluation. Lean 4.35.0 reports that each of these theorems depends on no axioms. Check one with:

```sh
lean experiments/quantum-geometry/archives/golden-self-reference/golden_self_reference_check.lean
```

These are finite instances that accompany the numerical certificates. The general theorems that the book cites are in [trureturing](https://github.com/the-omega-institute/trureturing).

## Running a bundle

The archived runs used CPython 3.12, python-flint 0.9.0 with FLINT 3.6.0, SymPy 1.14.0, mpmath 1.3.0 and Lean 4.35.0. Each bundle's `verification.md`, `RESULTS.md`, `summary_tables.md` or `MANIFEST.json` describes its run and the expected output.

Several runner scripts (`run.sh`, `replay.sh`) default to the interpreter paths of the original run. Where a script reads an environment variable such as `PYTHON_BIN` or `PYTHON`, set it to your own interpreter. Otherwise run the Python and Lean steps listed in the bundle's notes by hand. In `paley-wiener-gram-certificates`, `verify_cycle10.py` reads a baseline log from a fixed path that is not part of the bundle.
