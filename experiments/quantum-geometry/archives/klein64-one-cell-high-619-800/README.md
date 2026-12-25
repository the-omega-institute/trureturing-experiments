# One cell in the second share, high retention: the certificate for 7/10 <= c <= 619/800

This bundle holds the programs and run records for the extension of Appendix J.5.25, scheme 2, of
the book "Geometric Intuition for Quantum Computing" from c <= 7/10 to c <= 619/800 (reduced model:
the second share of the pure initial state lies on one cell). The page section for this extension
is not written yet; the formulas are those of the proof draft that goes with it.

The range is cut into 15 rectangles in c. Each uses Theta = 33/64, g = 1025/1024, its own kappa,
x_lo, W and Lambda_W (`impl-2/params.txt` lists them), and the whole range l in [0, W/4].

## What the bundle proves, and what it does not

It is a computer-assisted proof of the scalar inequalities of scheme 2 on these 15 rectangles: on
every box of each initial box, the lower bounds B_I, B_II, B_m and h_x are non-negative where they
are required, or the box is discarded by a necessary condition. It also holds the exact rational
checks of the side conditions of each rectangle and of the coverage of [7/10, 619/800] by the
rectangles (`impl-1/sidecheck15.py`, `impl-2/sidecheck18.py`).

It does not prove anything else. The window, the lemmas and the final argument are hand-derived in
the proof draft. The gaps 21/50 < c < 23/40 and 619/800 < c < 39/40 stay open. No leaf box was
recomputed in exact rational arithmetic. Box counts and seconds only describe one run; they are not
part of the proof.

## Files

| Path | What it is |
| --- | --- |
| `impl-1/cert15.c` | The first implementation, one file. |
| `impl-1/run15.sh`, `impl-1/batch15.sh` | Original wrappers: one rectangle per call; several in a row. |
| `impl-1/eng.py`, `impl-1/win.py` | Used by `run15.sh` to derive x_lo, W and Lambda_W, and by `sidecheck15.py`. |
| `impl-1/cert15_*.out` | Its 15 passing run records, one per rectangle. |
| `impl-1/sidecheck15.py`, `impl-1/sidecheck15.out` | Exact side conditions and coverage; output. |
| `impl-1/SHA256SUMS` | The original checksum list written at run time (see below). |
| `impl-2/src/cert18.cpp`, `s18eval.h`, `ad.h`, `ia.h` | The second implementation (C++); `cert18.cpp` includes `s18eval.h`, which includes `ad.h` and `ia.h`. |
| `impl-2/run18.sh`, `impl-2/params.txt` | Original wrapper and its table of rectangles R01 to R15. |
| `impl-2/runs/R01.out` ... `R15.out` | Its 15 passing run records. |
| `impl-2/sidecheck18.py`, `impl-2/runs/sidecheck18.out` | Exact side conditions and coverage; output. |
| `impl-2/runs/cert18_sources_v1.sha256` | Checksums of its sources and binary, written at run time. |
| `run.sh` | Rebuild and rerun everything under `/tmp`. |
| `SHA256SUMS` | Checksums of every file of the bundle except itself. |

All files are the original files, byte for byte. No run record was changed: they contain no local
absolute paths, so no path prefix had to be replaced.

`impl-1/SHA256SUMS` is kept as it was written. It also lists the `cert15` binary and seven numerical
scripts that are not in this bundle, so `sha256sum -c SHA256SUMS` inside `impl-1` reports 8 files it
cannot read; every file it lists that is in the bundle matches. Use the `SHA256SUMS` at the top of
the bundle to check the bundle.

## The two implementations

- The first is `impl-1/cert15.c` (C). It continues the earlier certificates for J.5.25.
- The second is `impl-2/src/cert18.cpp` with three headers (C++, its own interval library with
  forward differentiation). It was written only from the proof draft, the J.5.25 page and the text
  of Theorem U, without opening the code of the first.
- They share no code. The constants of `impl-2/params.txt` were copied from the headers of the
  first implementation's records, and both were written from the same text: an error in those
  formulas would be the same in both.
- They cut the boxes differently, so the counts differ by a factor of 30 to 170.

## How to reproduce

Requirements, as measured: x86-64, gcc and g++ 13.3.0, bash, coreutils (`timeout`, `sha256sum`),
Python 3 (3.13 used) with numpy (2.5.3 used; `sidecheck15.py` imports it through `win.py`) and
mpmath (1.3.0 used; `sidecheck18.py`). One thread, about 13 MB of memory per run.

```sh
sha256sum -c SHA256SUMS      # in this directory
./run.sh build               # copies to $WORK (default /tmp/klein64-one-cell-high-619-800) and compiles
./run.sh side                # both side-condition scripts, compared byte for byte
./run.sh list                # run IDs
./run.sh run impl-2/runs/R01 impl-1/cert15_72000_73000_k17o4_T33o64
./run.sh all                 # everything: about 33 minutes on one core of the original machine
```

The build commands:

```sh
gcc -O2 -frounding-math -ffp-contract=off -o cert15 cert15.c -lm                              # impl-1 (source header)
g++ -O2 -frounding-math -ffp-contract=off -fno-math-errno -std=c++17 -o cert18 cert18.cpp     # impl-2/src
```

With gcc 13.3.0 on x86-64 these commands reproduce the run-time binaries bit for bit: `cert15` has
SHA-256 `b34c0bfe1e703609...` (listed in `impl-1/SHA256SUMS`), `cert18` has `92bf58d08bc87e81...`
(listed in `impl-2/runs/cert18_sources_v1.sha256`).

The run commands:

```sh
# impl-1, from impl-1 (what run15.sh runs):
CONTRACT=1 PPFINE=1 timeout 595 ./cert15 ca_n ca_d cb_n cb_d k_n k_d 33 64 1025 1024 XL 256 WN 64 LWN 4096 60 575 > cert15_<tag>.out
# impl-2, from impl-2:
./run18.sh R01 600 R01
#   -> ./src/cert18 RUN <row R01 of params.txt> 33 64 1025 1024 ... 0 1 W_n 4*W_d 60 600 runs/R01.ckpt > runs/R01.out
```

`run15.sh` derives XL, WN and LWN from the c range with `eng.py` and `win.py`. `run.sh` instead
passes the values printed in each record header (`xlo=XL/256 W=WN/64 LW=LWN/4096`). On the machine
used for this bundle the derivation in `run15.sh` gives the same values for all 15 rectangles. The
two environment variables matter: `CONTRACT` switches on box contraction and `PPFINE` the fine (P')
check; the records print `box contraction on` and `fine (P') check on`. `run.sh` clears the other
environment switches that `cert15` reads (mutation and diagnostic switches). `60` is the depth
limit; `575` and `600` are time limits in seconds. `cert18` also writes a checkpoint file next to the
record; it is not archived.

### Why the compile flags are part of the proof

Both programs switch the processor to round-upward (`fesetround(FE_UPWARD)`). Upper ends are then
rounded up directly, and lower ends are computed as `-((-a) op b)`. For square roots the first
program widens the hardware result by one floating-point step on each side; the second takes the
hardware result, rounded upward, as the upper end and moves the lower end one step down. This is
only sound if the compiler keeps every operation as written:

- `-frounding-math` stops gcc from assuming round-to-nearest, so it does not fold or move
  floating-point operations across the rounding-mode change.
- `-ffp-contract=off` stops gcc from fusing a multiply and an add into one FMA. A fused operation
  rounds once instead of twice and breaks the outward rounding of the lower ends.
- `-fno-math-errno` (C++ build) lets g++ use the hardware square-root instruction directly, without
  the library call that only sets `errno` for negative inputs; the instruction rounds in the current
  mode, so the upper end stays an upper bound.

Do not add `-ffast-math`, `-Ofast` or anything that implies them.

### What a correct rerun prints

`run.sh` compares a new record with the archived one after masking only the seconds; every other
byte must be the same.

| Rectangle | c | kappa | First: boxes / depth / s | Second: boxes / depth / s |
| --- | --- | --- | --- | --- |
| R01 | [0.70, 0.71] | 15/4 | 534824 / 30 / 122 | 12420 / 26 / 0.6 |
| R02 | [0.71, 0.72] | 17/4 | 607950 / 29 / 121 | 12648 / 25 / 0.6 |
| R03 | [0.72, 0.73] | 17/4 | 427530 / 28 / 61 | 12566 / 27 / 0.7 |
| R04 | [0.73, 0.74] | 17/4 | 830302 / 39 / 141 | 15102 / 29 / 0.8 |
| R05 | [0.74, 0.745] | 17/4 | 452908 / 41 / 79 | 11700 / 30 / 0.6 |
| R06 | [0.745, 0.75] | 9/2 | 359072 / 33 / 62 | 11262 / 30 / 0.6 |
| R07 | [0.75, 0.755] | 5 | 553918 / 31 / 98 | 10424 / 27 / 0.4 |
| R08 | [0.755, 0.76] | 5 | 556776 / 43 / 95 | 11780 / 30 / 0.5 |
| R09 | [0.76, 0.765] | 6 | 811178 / 33 / 124 | 13054 / 27 / 0.6 |
| R10 | [612/800, 613/800] | 6 | 742416 / 29 / 118 | 9560 / 26 / 0.5 |
| R11 | [613/800, 614/800] | 6 | 749430 / 31 / 121 | 9678 / 26 / 0.5 |
| R12 | [614/800, 615/800] | 6 | 606132 / 35 / 103 | 9698 / 26 / 0.4 |
| R13 | [615/800, 617/800] | 6 | 1504046 / 33 / 239 | 9922 / 28 / 0.5 |
| R14 | [617/800, 618/800] | 6 | 1565798 / 41 / 254 | 9376 / 28 / 0.5 |
| R15 | [618/800, 619/800] | 6 | 1425424 / 36 / 226 | 9154 / 28 / 0.5 |

- First implementation: each record ends with `... failed 0, Ts -> PASS` and a line of minimal lower
  bounds; the file name `cert15_70000_71000_...` means c in [0.70000, 0.71000]. Total 1964 s.
- Second implementation: each record ends with `RESULT PASS  boxes N ... maxdepth D  Ts  minlb ...`.
- `impl-1/sidecheck15.out` ends with `SIDECHECK PASS on [7/10, 619/800]`; `impl-2/runs/sidecheck18.out`
  ends with `SIDECHECK PASS`.

Memory: about 13 MB peak resident size on the reruns (measured).

### Exit codes (read from the sources)

| Program | 0 | 1 | 2 |
| --- | --- | --- | --- |
| `cert15` | PASS | FAIL, TIMEOUT, boxes left open, or a side condition fails | usage, parameters not dyadic, bad `LSPLIT` or `SUBBOX` |
| `cert18` | PASS | FAIL | stopped at the time limit with a checkpoint (`RESULT CHECKPOINT`, continue with `run18.sh RESUME TAG SECONDS`), usage, bad parameters, unreadable checkpoint |

`timeout 595` returns 124 if it has to stop `cert15`. `run18.sh` does not pass on the exit code of
`cert18`; read the `RESULT` line. A TIMEOUT or CHECKPOINT proves nothing. On a slower machine raise
`575` (and `timeout 595`) for `cert15`, or continue `cert18` from its checkpoint; box counts do not
depend on the limit.

## Known limitations

- Leaf boxes were not recomputed in exact rational arithmetic.
- The proof depends on the hardware honouring the round-upward mode for +, -, *, / and the square
  root. The first program needs the square root only within one floating-point step of the true
  value; the second needs it correctly rounded upward (IEEE 754 requires both).
- The results were reproduced only on x86-64 with gcc and g++ 13.3.0.
- Both implementations were written from the same text, and the second takes its constants from the
  first one's records.
- The page section for this range is not written yet.
