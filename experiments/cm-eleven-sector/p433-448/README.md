# Complete eleven-sector CM certificates, p=433,...,448

These original numerical sources and receipts support the manual argument in the
Omega unification book's CM appendix (trureturing-books issue #5917). They are
not a Lean proof or an independent full audit. The complete new signed band has
floor >120920657138717/21504000000000>11/2; the minimum occurs at p=440.
The full prefix through |p|=448 retains >7312209438161/8601600000000>17/20.
149551 positive low blocks, the other phase sectors and continuous suppliers remain open.

## Reproduction

Use Python 3 with NumPy and a C++17 compiler. Work in a separate writable copy
of this directory so new output does not overwrite the archived original receipts.
Run the following commands from that directory:

```sh
c++ -O3 -std=c++17 r192-block-square.cpp -o r192-block-square
c++ -O3 -std=c++17 r192-fourth-power.cpp -o r192-fourth-power
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B r192-coefficients.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B r192-square-check.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B r192-fourth-check.py
python3 -B r192-independent-Gamma.py
```

The fourth-power driver uses at most two native computations and removes each
temporary rounded matrix after hashing and independent entry checks. Remove
the generated coefficient archive and binaries when reproduction ends.

The original producer exits and durations appear in r192-computation-result.json;
the original compile receipts are platform-specific provenance. Complete square
and fourth-power receipts retain ordered endpoint corrections, integer-width
admission, original matrix hashes and selected independent direct products.
r192-arithmetic-guard.json records exact accepted endpoints and hashes; its
original guard source also refers to inherited lane data and removed native
binaries and coefficient archives, and is retained as provenance, not as a standalone replay command.
The r85 interval module is a direct dependency of the numerical producers.

Publishing this archive does not rerun the matrix jobs or certify their analytic
suppliers. The book retains the complete Gamma bounds, one full signed crossing
debit and the exact weighted form domain. All earlier certificates are fixed data.
