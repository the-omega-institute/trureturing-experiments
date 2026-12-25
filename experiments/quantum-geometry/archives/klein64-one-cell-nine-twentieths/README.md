# One cell in the second share: the certificate for 21/50 <= c <= 9/20

This bundle holds the programs and run records behind Appendix J.5.23, section 7, of the book
"Geometric Intuition for Quantum Computing" (reduced model: the second share of the pure initial
state lies on one cell). They check the last two segments, which use the potential U:

- segment 1: c in [21/50, 11/25], design d1 (k = 14241/625, g = 513/512, ell = 4, seven knots of b);
- segment 2: c in [11/25, 9/20], design d2 (k = 200259/10000, same g and ell, seven knots of b).

## What the bundle proves, and what it does not

It is a computer-assisted proof of the scalar inequalities of section 7 on these two segments:

- the start condition (S) on each segment (one START run per segment and implementation);
- the one-beat inequality in the three regions R1, R2, R3 (the c-slices of each region are joined
  into the whole segment, and the joins are checked in exact rationals);
- the side conditions (A1'') and the rest of the exact checks of the proof text, and (S) once more
  on an exact rational lattice (40 x 20 cells for d1, 20 x 20 for d2).

It does not prove anything else. The structure of the argument and Lemmas W, E, D and P are
hand-derived; both implementations rely on them, so an error there would not be found here. The
other segments of the page (c <= 21/50) are not in this bundle. The counts of boxes and seconds only
describe one run; they are not part of the proof.

## Files

| Path | What it is |
| --- | --- |
| `impl-1/cert12.c` | Implementation I (one file). |
| `impl-1/pool/d1.txt`, `impl-1/pool/d2.txt` | Design files read by Implementation I. |
| `impl-1/runseg.sh` | Original wrapper: one run per call, record in `cout/`. |
| `impl-1/cout/f_*.out` | The 37 passing run records of Implementation I. |
| `impl-1/covercheck.py`, `impl-1/cout/coverage.txt` | Exact check that the slices cover each segment; its output. |
| `impl-1/cout/SHA256.txt` | Checksums written at run time (sources, designs and the binary). |
| `impl-2/cert17.c`, `impl-2/mv.h`, `impl-2/ia.h` | Implementation II (main file and its two includes). |
| `impl-2/run1.sh` | Original wrapper: one run per call, record in `runs/`. |
| `impl-2/runs/*.out` | The 26 passing run records of Implementation II. |
| `impl-2/cov17.py`, `impl-2/cov17.out` | Exact coverage check of the slices; its output. |
| `impl-2/runs/SHA256_src.txt` | Source checksums written at run time. |
| `side/side17.py`, `side/side17.out` | Exact checks of the side conditions and of (S) on the lattice; its output. |
| `num/` | Only numerics, not part of the proof: mutation runs, an exact recheck of (S) under a mutation, and numerical searches (see the last section). |
| `run.sh` | Rebuild and rerun everything under `/tmp`. |
| `SHA256SUMS` | Checksums of every file of the bundle except itself. |

All files are the original files, byte for byte, except `num/impl-2/search/adv/xchk_g43.out`, which was written when the bundle was made (see the last section). No run record was changed: they contain no local
absolute paths, so no path prefix had to be replaced.

## The two implementations

- Implementation I is `impl-1/cert12.c`.
- Implementation II is `impl-2/cert17.c` with `mv.h` and `ia.h`. It was written only from the proof
  text, without the code of Implementation I.
- Shared code: the interval primitives (outward rounding, square root, division, NaN handling) of
  both come from the same earlier source file. `ia.h` says so in its first line; `cert12.c` carries
  its own copy. An error in those primitives would not be caught by having two implementations.
- Both encode the same designs: Implementation I reads `pool/d1.txt` and `pool/d2.txt`;
  Implementation II has the same numbers in `cert17.c`; `side/side17.py` has a third copy and
  checks it. The three copies are identical, number for number (checked when this bundle was made).

## How to reproduce

Requirements, as measured: x86-64, gcc 13.3.0, bash, coreutils (`timeout`, `sha256sum`), Python 3
(3.13 used) with the standard library only. One thread, about 13 MB of memory per run.

```sh
sha256sum -c SHA256SUMS      # in this directory
./run.sh build               # copies impl-1 and impl-2 to $WORK (default /tmp/klein64-one-cell-nine-twentieths) and compiles
./run.sh side                # coverage and side-condition scripts, compared byte for byte
./run.sh list                # run IDs
./run.sh run impl-1/cout/f_d1_START_42-100_44-100 impl-2/runs/RS_d1_420-1000_440-1000_p0of1
./run.sh all                 # everything: about 4.3 hours on one core of the original machine
```

The build commands are the ones written in the source headers:

```sh
gcc -O2 -frounding-math -ffp-contract=off -o cert12 cert12.c -lm                  # impl-1
gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -o cert17 cert17.c -lm   # impl-2
```

With gcc 13.3.0 on x86-64 these commands reproduce the run-time binaries bit for bit: `cert12` has
SHA-256 `f35e7fe7230d5c9e...`, as recorded in `impl-1/cout/SHA256.txt`, and `cert17` has
`9fafe6e48d18c963...`, the hash of the binary that wrote the records (that binary is not archived).
gcc prints five warnings for `cert12.c` (unused return value of `fscanf` in `read_design`). They
are expected. The first line of each impl-1 record prints the values that were read (k, g, ell,
number of knots).

The run commands are the original wrappers. `run.sh` derives their arguments from the record names:

```sh
# impl-1: ./runseg.sh REGION pool/dN.txt cn cd hn hd ["dim k n"]
#   -> CERT_TRIAL=0 timeout 595 ./cert12 REGION pool/dN.txt cn cd hn hd 60 585   (CERT_PART="dim k n" for a piece)
# impl-2: ./run1.sh REGION DESIGN cn cd hn hd K N
#   -> ./cert17 REGION DESIGN cn cd hn hd piece K N time 570, then "exit N" is appended to the record
```

`60` is the bisection depth limit. `585` (wall clock) and `time 570` (CPU time) are time limits.

### Why the compile flags are part of the proof

Both programs switch the processor to round-upward (`fesetround(FE_UPWARD)`). Upper ends are then
rounded up directly, and lower ends are computed as `-((-a) op b)`. This is only sound if the
compiler keeps every operation as written:

- `-frounding-math` stops gcc from assuming round-to-nearest, so it does not fold or move
  floating-point operations across the rounding-mode change.
- `-ffp-contract=off` stops gcc from fusing a multiply and an add into one FMA. A fused operation
  rounds once instead of twice and breaks the outward rounding of the lower ends.

Do not add `-ffast-math`, `-Ofast` or anything that implies them.

### What a correct rerun prints

Every proof record ends with a result line `... failed 0, open 0, ... -> PASS`; Implementation II
records then have `exit 0`. `run.sh` compares a new record with the archived one after masking only
the seconds (`177s -> PASS` becomes `Ts -> PASS`); the box counts and depths must be identical.

| Segment | Start | Region 1 | Region 2 | Region 3 | Max depth |
| --- | --- | --- | --- | --- | --- |
| [21/50, 11/25] (Impl. II) | 5 | 7319812 | 3937228 | 6922734 | 50 |
| [11/25, 9/20] (Impl. II) | 1 | 5000104 | 2675436 | 4212790 | 47 |

- Implementation II: 26 runs, 30068110 boxes, 4418 s, max depth 50 (`impl-2/cov17.out`).
  Single runs take 1 to 434 s.
- Implementation I: 37 runs, 25012763 boxes, 11095 s, max depth 43 (`impl-1/cout/coverage.txt`,
  one table row per run with its seconds). Single runs take 0 to 457 s.
- `impl-1/cout/coverage.txt` ends with `problems: none`; `impl-2/cov17.out` ends with
  `COVERAGE OK`; `side/side17.out` ends with `FAILURES: 0`.

Memory: about 13 MB peak resident size on the reruns (measured).

### Exit codes (read from the sources)

| Program | 0 | 1 | 2 | 3 | 4 |
| --- | --- | --- | --- | --- | --- |
| `cert12` | PASS | FAIL (some box did not pass at the depth limit) | usage, bad design file, a side condition fails, bad `CERT_PART` | TIMEOUT | - |
| `cert17` | PASS | FAIL | usage, or a start-up check refused (`REFUSED`) | box stack overflow | TIMEOUT |

`timeout 595` in `runseg.sh` returns 124 if it has to stop `cert12`. A TIMEOUT proves nothing. On a
slower machine raise the limit in the copy under `$WORK` (`585` and `timeout 595` in `runseg.sh`,
`time 570` in `run1.sh`); the box counts do not depend on the limit.

## Known limitations

- Leaf boxes were not recomputed in exact rational arithmetic.
- The proof depends on the hardware honouring the round-upward mode for +, -, * and /, and on the
  square root being within one floating-point step of the true value (IEEE 754 makes it correctly
  rounded; both programs widen it by one step on each side).
- The results were reproduced only on x86-64 with gcc 13.3.0.
- Both implementations rely on the same hand-derived lemmas and on the same interval primitives.

## Only numerics, not part of the proof (`num/`)

These records belong to the mutation test paragraph at the end of section 7 of the page.
They show that the certificates fail or time out when a premise is removed; they prove nothing.

- `num/impl-1/cout/mut/START_k125.out` with its design file `d1_k125.txt` (k times 5/4): the START run
  of Implementation I fails. Command, from a copy of `num/impl-1` that holds a built `cert12`:
  `CERT_TRIAL=0 ./cert12 START cout/mut/d1_k125.txt 21 50 11 25 60 585` (exit 1; reproduced
  byte for byte).
- `num/impl-2/mut/*.out`: 16 runs of `cert17` with the switch `mut NAME` (`g43`: g = 4/3; `noU`:
  drop every use of U > 0; `khalf`: k times 1/2; `k125`: k times 5/4; `b045`: b(0) = 4/5) on
  c in [0.42, 0.425] (`k125_hi_*`: [0.435, 0.44]). Time limits were 90 to 150 s; the exact command
  lines were not recorded. A TIMEOUT there depends on the machine. For b(0) = 4/5 only regions 1
  and 3 have a record (`b045_R1`, `b045_R3`); no region 2 record was found.
- `num/side/exact_side.py` and its output `exact_side.out`: an exact-rational recheck of the
  constants and of the start condition (S), written separately from `side/side17.py` when the page
  was reviewed. Its last block evaluates (S) with k times 5/4: on the first segment at c = 11/25 and
  L0 = L_Q(c) the left side is -0.10494573 (exact rationals, printed to eight digits), which is the
  value the page rounds to -0.105. Command: `cd num/side && python3 exact_side.py` (needs `mpmath`
  for printing only; reproduced byte for byte).
- `num/impl-2/search/`: the numerical searches quoted in the same paragraph. `model17.py` is a
  separate 5 x 5 model of one beat, written from the definitions only, in float64 (numpy) and with
  50 digits (mpmath). `advgen17.py c seconds seed [mut]` searches for states that satisfy all
  hypotheses of the one-beat lemma and makes E = nu (U' - g U) small; it writes `adv/*.json`. The
  searches stop on a time budget, so they are records, not reproducible outputs.
  - `adv/gen_c0.425_s5_g43.json` (g = 4/3, c = 0.425) and `adv/xchk_g43.out`: `xchk17.py`
    recomputes these ten states from their matrices with 50 digits. Seven have E < 0, in regions 2
    and 3; the smallest in region 2 is E = -0.121599421971. For each state it also asks `cert17`
    for its bound at that single point and checks that the bound is not above the 50-digit value
    (`certificate bound above the 50-digit true value: 0`). Command, in a directory that holds a
    built `cert17` and a copy of `search/`: `python3 xchk17.py mut=g43 adv/gen_c0.425_s5_g43.json`.
    The review that first ran this check kept no output file; `xchk_g43.out` was written when the
    bundle was made, with `cert17` rebuilt from `impl-2/`.
  - `mut/noU_numeric.out`: `nouchk17.py` drops U > 0 and finds, at c = 0.42, a state with
    E = -0.23265, U = -0.6029, Q < 0 that satisfies the other hypotheses. Float64 only; it was not
    recomputed with 50 digits. Command: `python3 nouchk17.py` in a copy of `search/` (fixed seed;
    reproduced byte for byte).
  - `mut/khalf_numeric.out` and `mut/cex_khalf_c0.42.json`: `mutchk17.py` searches near the failing
    box of the `khalf` run (k times 1/2) and finds no E < 0; the smallest normalised value is
    0.10878. The command line (the box coordinates) was not recorded.
  - `adv/gen_c0.44_s21_k125.json` (k times 5/4, c = 0.44) and `adv/gen_c0.42_s22_b045.json`
    (b(0) = 4/5, c = 0.42): searches that found no E < 0; the smallest normalised values are
    0.1151 and 0.1104 (the field `v`).
