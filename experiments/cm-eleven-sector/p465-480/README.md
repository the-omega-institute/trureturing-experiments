# Complete eleven-sector CM certificates, p=465,...,480

These original numerical sources and receipts support the manual CM argument in
Omega Unification (trureturing-books issue #5917). They are not Lean verification
or an independent full audit. The complete signed new band has floor
>15640923189019/2688000000000>23/4, attained by this certificate at p=475.
The signed prefix 2<=|p|<=480 retains >7312209438161/8601600000000>17/20.
149519 positive low blocks, 1013 phase sectors and continuous suppliers remain open.

## Reproduction

Use Python 3 with NumPy and a C++17 compiler. In a separate writable copy of
this directory, run the commands below. New output overwrites original receipts.

```sh
c++ -O3 -std=c++17 r196-block-square.cpp -o r196-block-square
c++ -O3 -std=c++17 r196-fourth-power.cpp -o r196-fourth-power
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B r196-coefficients.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B r196-square-check.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B r196-fourth-check.py
python3 -B r196-independent-Gamma.py
```

The fourth-power driver admits at most two native computations and removes each
rounded matrix after hashing and independent entry checks. Remove generated
coefficient archives and binaries after reproduction. The r85 interval module
is a direct producer dependency.

r196-computation-result.json records the actual original exits and durations.
The complete square and fourth-power receipts retain ordered products, both
finite endpoints, integer-width admission and matrix hashes. Independent selected
entries supplement the complete enumeration, without auditing every entry.
r196-arithmetic-guard.json fixes all sixteen accepted endpoints and source hashes.
Original guard and orchestration sources also reference the persistent lane
workspace, inherited data and removed generated files; retain them as provenance,
not standalone replay commands. The book-check driver is likewise provenance.

This archive does not rerun the numerical jobs or establish their analytic
suppliers. The book retains full Gamma bounds, one complete signed crossing debit,
the exact weighted form domain and all earlier endpoint obligations.
