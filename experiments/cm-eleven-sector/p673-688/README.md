# Complete eleven-sector CM certificates for carriers 673–688

These sources and compact receipts support the bilingual Omega Unification appendix. They are manual integer certificates, not Lean verification and not an independent full audit. All sixteen complete squared-row bounds required the rounded fourth-power refinement; all sixteen fourth-power receipts passed with empty stderr. The weakest matching endpoint is the interior carrier p=675:

- matching endpoint: 21175899023751/2048000000000
- one-debit mixed floor: 265237876873771/43008000000000 > 6
- signed prefix through |p|=688: 7738368 dimensions, still controlled by the inherited p=3 endpoint and >17/20 after one debit

Use Python 3.12 with NumPy and a C++17 compiler. The producers use one BLAS thread, exact rational interval endpoints, signed integer products, ordered endpoint products, both finite endpoints, all 322 signed arithmetic terms, the three primitive corrections, and one complete crossing debit. Reproducible coefficient arrays, rounded matrices and native binaries are excluded; the compact receipts retain hashes and sampled entries.

The complete continuous tail, other 1013 phase sectors, the remaining 149311 positive blocks p=689,...,149999, the finite-rank-corrected 17/2 Schur gap, general Dedekind/Hecke/Artin GRH, zero simplicity and an independent human proof remain open.

Publication scope: https://github.com/the-omega-institute/trureturing-books/issues/5917

Reproduce with `python3 r222-fixed-thresholds.py`, `python3 r222-independent-Gamma.py`, then compile `r222-block-square.cpp` and `r222-fourth-power.cpp` with `c++ -O3 -std=c++17` to their extensionless names. Use a complete installed SDK on macOS. Run `python3 r222-compute-run.py`, then `python3 r222-acceptance.py`. The run wrapper constrains BLAS threads and waits for all native children. The exact acceptance command requires the regenerated coefficient NPZ; large rounded matrices are hash-checked and removed by the current producer.
