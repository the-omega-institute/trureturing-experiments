# One cell in the second share, high retention: the certificate for 619/800 <= c <= 39/40

This bundle holds the programs and run records for the extension of Appendix J.5.25, scheme 2, of
the book "Geometric Intuition for Quantum Computing" from c <= 619/800 to c <= 39/40 (reduced model:
the second share of the pure initial state lies on one cell). It continues the bundle
`klein64-one-cell-high-619-800`, which covers 7/10 <= c <= 619/800 with the same two programs.

The range is cut into 58 rectangles Q001 to Q058 in c. Each has its own kappa, Theta, g, x_lo, W and
Lambda_W, listed in `impl-2/params17.txt` (one row per rectangle: name, c_a, c_b, kappa, x_lo, W,
Lambda_W, Theta, g, each as numerator and denominator). `impl-1/params17_copy.txt` is the same file
byte for byte. Every run covers the whole range l in [0, W/4].

## What the bundle proves, and what it does not

It is a computer-assisted proof, done twice by two implementations, of the scalar inequalities of
scheme 2 on these 58 rectangles: on every box of each initial box, the lower bounds B_I, B_II, B_m and
h_x are non-negative where they are required, or the box is discarded by a necessary condition.

It also holds exact rational checks (Python `fractions`):

- the side conditions of each rectangle and the coverage of [619/800, 39/40] by the 58 rectangles,
  without gap or overlap, by two scripts written independently of each other
  (`impl-2/sidecheck17.py` and `impl-1/side19.py`);
- the coverage of each rectangle by the c pieces of the first implementation
  (`impl-1/side19.py` and `impl-1/cover15.py`).

It does not prove anything else:

- The window, the lemmas and the final argument are hand-derived in the proof draft for this range
  and on the J.5.25 page. Theorem U (J.5.13) is used as stated; it was not checked again here.
- It says nothing about c outside [619/800, 39/40].
- No leaf box was recomputed in exact rational arithmetic.
- Box counts and seconds only describe one run; they are not part of the proof.
- The files under `num/` are numerical experiments. They are not part of the proof (see the last
  section).

## Files

| Path | What it is |
| --- | --- |
| `impl-1/src/cert15.c` | The first implementation (C), one file. |
| `impl-1/runone.sh` | Original wrapper: one c piece of one rectangle per call, constants from `params17_copy.txt`. |
| `impl-1/drive.py` | Original driver: runs the pieces one after another and cuts c in half when a piece fails. |
| `impl-1/params17_copy.txt` | The table of the 58 rectangles (identical to `impl-2/params17.txt`). |
| `impl-1/runs/cert/*.out` | Its 303 passing run records, one per c piece. |
| `impl-1/runs/state_main.json` | The driver's state file at the end of the runs (see "How the 303 pieces were chosen"). |
| `impl-1/side19.py` | Exact side conditions, coverage by rectangles, and coverage of each rectangle by the pieces. |
| `impl-1/runs/side19_params.out`, `impl-1/runs/side19.out` | Its output without and with the run records. |
| `impl-1/cover15.py`, `impl-1/cover15.out` | Exact check that the 303 pieces of each rectangle join end to end; its output. |
| `impl-2/src/cert18.cpp`, `s18eval.h`, `ad.h`, `ia.h` | The second implementation (C++); `cert18.cpp` includes `s18eval.h`, which includes `ad.h`, which includes `ia.h`. |
| `impl-2/run17.sh`, `impl-2/params17.txt` | Original wrapper and its table of rectangles Q001 to Q058. |
| `impl-2/runs/final/Q001.out` ... `Q058.out` | Its 58 passing run records, one per rectangle. |
| `impl-2/sidecheck17.py`, `impl-2/runs/sidecheck17.out` | Exact side conditions and coverage by rectangles; output. |
| `num/` | Numerical experiments, not part of the proof (see the last section). |
| `run.sh` | Rebuild and rerun everything under `/tmp`. |
| `SHA256SUMS` | Checksums of every file of the bundle except itself. |

`impl-1/` and `num/` are subsets of the working directory of the first implementation's runs, and
`impl-2/` of that of the second; each file keeps its relative path, so the scripts find each other.
All files are the original files, byte for byte, except `impl-1/cover15.py`, `impl-1/cover15.out`,
`run.sh`, `README.md` and `SHA256SUMS`, which were written when the bundle was assembled. No run
record was changed: they contain no local absolute paths, so no path prefix had to be replaced.

The four sources of the second implementation are byte for byte the files `impl-2/src/` of
`klein64-one-cell-high-619-800`, and `impl-1/src/cert15.c` is byte for byte `impl-1/cert15.c` there.

## The two implementations

- The first is `impl-1/src/cert15.c` (C). It continues the earlier certificates for J.5.25.
- The second is `impl-2/src/cert18.cpp` with three headers (C++, its own interval library with
  forward differentiation). It was written only from the proof draft of the previous range, the
  J.5.25 page and the text of Theorem U, without opening the code of the first.
- The 58 rectangles and their constants were found with the second implementation. The first was
  then run on the same table by a reviewer who did not open the second implementation's programs.
- They share no code. Both were written from the same text, and the first uses the constants table
  of the second: an error in those formulas or in the table would be the same in both.
- `side19.py` was written by that reviewer from the text of the proof drafts only, without opening
  `sidecheck17.py`. `cover15.py` reads only the records of the first implementation.
- They cut the boxes differently, so the counts differ: the first evaluates 1.9 (Q012) to 27.7 (Q043)
  times as many boxes as the second, 4.62 times in total.

### Why the first implementation is run on c pieces

`cert15` splits the c direction only when its relative width (counted as 0.05) exceeds the others.
Run on a whole rectangle it hardly ever splits c and often fails at the depth limit 60 (example:
`num/runs/t_Q058_sm1.out`, the whole of Q058; the five pieces of Q058 in `impl-1/runs/cert/` pass).
Such a failure only means that the boxes were not cut finely enough; it is not a counterexample. So c
was cut into pieces, by the driver `drive.py` and once by hand; l was never cut. Each piece is one
run of `cert15` with the constants of its rectangle and c in the piece. The file name
`Q043_6117o6400_97873o102400.out` means rectangle Q043, c in [6117/6400, 97873/102400]. The
narrowest pieces are 1/64 of their rectangle (in Q022 and Q050).

The runs also set `SPLITMODE=1`, which chooses the direction of each split from the derivatives of
the failing criterion. It changes only the order of the work, not what is checked; the records do not
print it, and their box counts are reproduced only with `SPLITMODE=1`. With the default
`SPLITMODE=0`, Q001 did not finish in 60 seconds (`num/runs/t_Q001_sm0.out`); with `SPLITMODE=1` it
passes in 14 seconds.

### How the 303 pieces were chosen

The 303 records are exactly the pieces with status `PASS` in `impl-1/runs/state_main.json`, and the
only passing records in `runs/cert/` of the original run directory. The driver started each piece
with a short time limit; a piece that failed at the depth limit, or ran out of time, was cut in half
in c (down to 1/64 of the rectangle) or rerun with a longer limit. The state file lists 458 pieces
(303 `PASS`, 155 `split`) and a log of 460 attempts (302 PASS, 137 FAIL, 21 TIMEOUT). The 154
records of failed or timed-out attempts that it names are not in this bundle: each of those pieces
was replaced by finer pieces, or by the same piece with a longer time limit, that pass. The history
is not complete: for 30 of the 58 rectangles the state file starts from pieces that had already been
cut, and the attempts before that are not recorded.

One piece, `Q043_6117o6400_97873o102400`, was run by hand with the same program, constants and
options and then copied into place, and the state file was edited to match; that is why it is not in
the log. In the state file, the entry of its earlier 30-second attempt (status `split`, reason
`TIMEOUT`) still names the same output file, which now holds the passing record. The rerun below
reproduces this record.

`drive.py` and `runone.sh` are the versions found at the end of the runs. `drive.py` was last edited
while the runs were in progress, and `runone.sh` 23 seconds after the last certificate run ended;
the earlier versions were not kept. A record does not depend on the driver: it depends only on the
program, its arguments and its environment, and `run.sh` reproduces the records with these versions
(see "What a correct rerun prints").

## How to reproduce

Requirements, as measured on the reruns: x86-64, gcc and g++ 13.3.0, bash 5.2, GNU coreutils 9.4
(`timeout`, `sha256sum`), Python 3 (3.13.18 used) with mpmath (1.3.0 used; `side19.py` and
`sidecheck17.py`). `cover15.py` needs only the standard library. `num/hp19.py` also needs numpy
(2.5.3 used). One thread, about 13 MB peak resident size per run (measured).

```sh
sha256sum -c SHA256SUMS      # in this directory
./run.sh build               # copies to $WORK (default /tmp/klein64-one-cell-high-39-40) and compiles
./run.sh side                # side19.py (twice), cover15.py and sidecheck17.py, compared byte for byte
./run.sh list                # run IDs: 303 of impl-1, 58 of impl-2
./run.sh run impl-2/runs/final/Q037 impl-1/runs/cert/Q037_61o64_3051o3200
./run.sh all                 # everything: about 65 minutes on one core of the original machine
```

The build commands:

```sh
gcc -O2 -frounding-math -ffp-contract=off -o cert15 cert15.c -lm                              # in impl-1/src (source header)
g++ -O2 -frounding-math -ffp-contract=off -fno-math-errno -std=c++17 -o cert18 cert18.cpp     # in impl-2/src
```

With gcc and g++ 13.3.0 on x86-64 these commands reproduce the run-time binaries bit for bit:
`cert15` has SHA-256 `b34c0bfe1e703609db7e1031ba3df02fc313f501e7941ae7e1e98ffea9199943`, and
`cert18` has `92bf58d08bc87e81b9ccd519bd03a11b73eae1803f6c7c3ad836ae2cb7027fba` (the same binaries
as in `klein64-one-cell-high-619-800`).

The run commands:

```sh
# impl-1, one piece, from impl-1 (what drive.py runs):
SPLITMODE=1 ./runone.sh Q043 6117 6400 97873 102400 575 runs/cert/Q043_6117o6400_97873o102400.out
#   -> CONTRACT=1 PPFINE=1 timeout 600 ./src/cert15 6117 6400 97873 102400 44 1 33 64 1025 1024 15 16 41 8 2607 512 60 575
#      (row Q043 of params17_copy.txt: kappa, Theta, g, x_lo, W, Lambda_W), then appends "rc=<exit code>" to the record
# impl-2, one rectangle, from impl-2:
./run17.sh params17.txt Q037 600 final/Q037
#   -> ./src/cert18 RUN <c_a c_b kappa Theta g x_lo W Lambda_W of row Q037> 0 1 W_n 4*W_d 60 600 runs/final/Q037.ckpt
#      > runs/final/Q037.out   (l from 0 to W/4, depth limit 60, 600 s)
```

The environment variables matter. `runone.sh` sets `CONTRACT` (box contraction) and `PPFINE` (the
fine (P') check); the records print `box contraction on` and `fine (P') check on`. `runone.sh` also
reads `KN`, `KD`, `TN`, `TD`, `GN`, `GD` (replace kappa, Theta or g) and `BIN`, and `run17.sh` reads
`BIN`, `L0_n`, `L0_d`, `L1_n`, `L1_d`; these exist for the mutation tests and must be unset for the
proof runs. `run.sh` unsets them and every other switch that `cert15` reads (mutation and diagnostic
switches), and sets only `SPLITMODE=1` for the first implementation. `60` is the depth limit; `575`
and `600` are time limits in seconds (the driver used shorter limits; a passing record does not
depend on the limit). `cert18` also writes a checkpoint file next to the record; it is not archived.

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

- First implementation: each record ends with `... max depth D, failed 0, Ts -> PASS`, a line of
  minimal lower bounds and `rc=0`. 303 records: 13,061,130 boxes, 3722 s in total, maximal depth 60
  (Q056).
- Second implementation: line 4 of each record reads `RESULT PASS  boxes N ... maxdepth D  Ts  minlb ...`.
  58 records: 2,828,622 boxes, 144.4 s in total, maximal depth 59 (Q031).
- `impl-1/runs/side19_params.out` and `impl-1/runs/side19.out` end with `SIDE19 PASS`; the second also
  lists every rectangle as `COVERED`. `impl-1/cover15.out` lists every rectangle as `JOINED` and ends
  with `COVER15 PASS`. `impl-2/runs/sidecheck17.out` ends with `SIDECHECK PASS`.

Per rectangle (first: number of c pieces / boxes / maximal depth / seconds, summed over the pieces;
second: boxes / depth / seconds):

| Rectangle | c | kappa | Theta | g | First: pieces / boxes / depth / s | Second: boxes / depth / s |
| --- | --- | --- | --- | --- | --- | --- |
| Q001 | [619/800, 621/800] | 7 | 17/32 | 1025/1024 | 1 / 55004 / 26 / 14 | 16612 / 24 / 0.8 |
| Q002 | [621/800, 25/32] | 7 | 17/32 | 1025/1024 | 1 / 48492 / 26 / 13 | 15722 / 27 / 0.8 |
| Q003 | [25/32, 633/800] | 7 | 17/32 | 1025/1024 | 1 / 63520 / 44 / 18 | 18850 / 28 / 1.0 |
| Q004 | [633/800, 641/800] | 8 | 17/32 | 1025/1024 | 1 / 181954 / 49 / 46 | 49484 / 29 / 2.2 |
| Q005 | [641/800, 649/800] | 8 | 17/32 | 1025/1024 | 2 / 77536 / 33 / 22 | 25006 / 31 / 1.4 |
| Q006 | [649/800, 657/800] | 9 | 17/32 | 1025/1024 | 2 / 152034 / 34 / 41 | 47426 / 30 / 2.3 |
| Q007 | [657/800, 133/160] | 9 | 17/32 | 1025/1024 | 2 / 127764 / 58 / 35 | 28576 / 32 / 1.5 |
| Q008 | [133/160, 673/800] | 10 | 17/32 | 1025/1024 | 3 / 128700 / 40 / 37 | 33608 / 32 / 1.8 |
| Q009 | [673/800, 681/800] | 10 | 17/32 | 1025/1024 | 4 / 126614 / 41 / 37 | 36826 / 33 / 2.0 |
| Q010 | [681/800, 689/800] | 11 | 17/32 | 1025/1024 | 4 / 136416 / 44 / 40 | 36480 / 33 / 1.9 |
| Q011 | [689/800, 697/800] | 12 | 17/32 | 1025/1024 | 4 / 143660 / 45 / 42 | 35706 / 33 / 2.0 |
| Q012 | [697/800, 141/160] | 13 | 17/32 | 1025/1024 | 4 / 142294 / 49 / 40 | 74090 / 37 / 3.9 |
| Q013 | [141/160, 713/800] | 14 | 135/256 | 1025/1024 | 11 / 357506 / 59 / 102 | 165154 / 47 / 8.3 |
| Q014 | [713/800, 717/800] | 16 | 17/32 | 1025/1024 | 2 / 70986 / 54 / 20 | 27308 / 38 / 1.4 |
| Q015 | [717/800, 721/800] | 17 | 17/32 | 1025/1024 | 3 / 93016 / 44 / 27 | 28746 / 40 / 1.5 |
| Q016 | [721/800, 29/32] | 18 | 17/32 | 1025/1024 | 8 / 193620 / 50 / 59 | 36304 / 53 / 1.9 |
| Q017 | [29/32, 729/800] | 19 | 135/256 | 1025/1024 | 3 / 103354 / 48 / 29 | 37620 / 40 / 1.9 |
| Q018 | [729/800, 733/800] | 20 | 67/128 | 1025/1024 | 5 / 180608 / 46 / 52 | 59126 / 38 / 3.0 |
| Q019 | [733/800, 737/800] | 21 | 67/128 | 1025/1024 | 6 / 172964 / 49 / 50 | 69894 / 47 / 3.5 |
| Q020 | [737/800, 739/800] | 23 | 67/128 | 1025/1024 | 2 / 73380 / 35 / 22 | 23068 / 34 / 1.2 |
| Q021 | [739/800, 741/800] | 24 | 67/128 | 1025/1024 | 2 / 76680 / 43 / 23 | 18008 / 35 / 1.0 |
| Q022 | [741/800, 149/160] | 24 | 133/256 | 1025/1024 | 25 / 859866 / 57 / 239 | 187464 / 53 / 9.1 |
| Q023 | [149/160, 747/800] | 27 | 133/256 | 1025/1024 | 3 / 140510 / 49 / 40 | 50272 / 36 / 2.6 |
| Q024 | [747/800, 749/800] | 28 | 133/256 | 1025/1024 | 2 / 117066 / 45 / 33 | 45872 / 36 / 2.5 |
| Q025 | [749/800, 751/800] | 29 | 133/256 | 1025/1024 | 4 / 137718 / 40 / 41 | 40018 / 45 / 2.1 |
| Q026 | [751/800, 47/50] | 30 | 133/256 | 1025/1024 | 2 / 65986 / 56 / 20 | 17172 / 43 / 1.0 |
| Q027 | [47/50, 753/800] | 31 | 133/256 | 1025/1024 | 3 / 104944 / 43 / 31 | 25002 / 44 / 1.3 |
| Q028 | [753/800, 377/400] | 32 | 133/256 | 1025/1024 | 3 / 127046 / 43 / 37 | 33716 / 46 / 1.8 |
| Q029 | [377/400, 151/160] | 33 | 133/256 | 1025/1024 | 3 / 150986 / 42 / 45 | 43410 / 46 / 2.3 |
| Q030 | [151/160, 757/800] | 33 | 33/64 | 1025/1024 | 13 / 516296 / 59 / 146 | 137954 / 46 / 6.8 |
| Q031 | [757/800, 759/800] | 34 | 33/64 | 1025/1024 | 11 / 334738 / 53 / 94 | 117080 / 59 / 5.9 |
| Q032 | [759/800, 19/20] | 37 | 33/64 | 1025/1024 | 4 / 198506 / 34 / 58 | 52058 / 36 / 2.7 |
| Q033 | [19/20, 761/800] | 37 | 33/64 | 1025/1024 | 5 / 151738 / 44 / 44 | 37326 / 50 / 1.9 |
| Q034 | [761/800, 1523/1600] | 39 | 33/64 | 1025/1024 | 2 / 106644 / 34 / 31 | 28218 / 34 / 1.4 |
| Q035 | [1523/1600, 381/400] | 39 | 33/64 | 1025/1024 | 2 / 80926 / 42 / 24 | 21628 / 42 / 1.1 |
| Q036 | [381/400, 61/64] | 40 | 33/64 | 1025/1024 | 2 / 102064 / 40 / 30 | 26626 / 36 / 1.4 |
| Q037 | [61/64, 763/800] | 41 | 33/64 | 1025/1024 | 2 / 147098 / 40 / 42 | 51874 / 36 / 2.8 |
| Q038 | [763/800, 1527/1600] | 41 | 33/64 | 1025/1024 | 4 / 156556 / 50 / 46 | 23976 / 49 / 1.3 |
| Q039 | [1527/1600, 191/200] | 42 | 33/64 | 1025/1024 | 3 / 159414 / 50 / 47 | 39446 / 48 / 2.1 |
| Q040 | [191/200, 3057/3200] | 43 | 33/64 | 1025/1024 | 4 / 401640 / 40 / 120 | 58130 / 41 / 3.1 |
| Q041 | [3057/3200, 1529/1600] | 43 | 33/64 | 1025/1024 | 2 / 129712 / 51 / 39 | 29206 / 47 / 1.5 |
| Q042 | [1529/1600, 6117/6400] | 43 | 33/64 | 1025/1024 | 3 / 146734 / 51 / 43 | 23172 / 53 / 1.2 |
| Q043 | [6117/6400, 3059/3200] | 44 | 33/64 | 1025/1024 | 16 / 3036150 / 34 / 869 | 109580 / 34 / 5.8 |
| Q044 | [3059/3200, 153/160] | 44 | 33/64 | 1025/1024 | 2 / 233520 / 51 / 75 | 70882 / 46 / 3.7 |
| Q045 | [153/160, 6121/6400] | 44 | 33/64 | 1025/1024 | 3 / 205020 / 52 / 64 | 30018 / 58 / 1.6 |
| Q046 | [6121/6400, 4897/5120] | 44 | 33/64 | 1025/1024 | 2 / 119312 / 51 / 35 | 25372 / 52 / 1.3 |
| Q047 | [4897/5120, 24549/25600] | 42 | 525/1024 | 65537/65536 | 10 / 222792 / 57 / 59 | 48862 / 53 / 2.4 |
| Q048 | [24549/25600, 24613/25600] | 44 | 1047/2048 | 65537/65536 | 21 / 516862 / 58 / 139 | 131020 / 49 / 6.3 |
| Q049 | [24613/25600, 4929/5120] | 49 | 1047/2048 | 65537/65536 | 4 / 118822 / 32 / 35 | 28782 / 34 / 1.5 |
| Q050 | [4929/5120, 24709/25600] | 49 | 1045/2048 | 65537/65536 | 28 / 599274 / 53 / 160 | 162582 / 52 / 7.9 |
| Q051 | [24709/25600, 24741/25600] | 54 | 1045/2048 | 65537/65536 | 4 / 110844 / 35 / 32 | 29260 / 35 / 1.5 |
| Q052 | [24741/25600, 24773/25600] | 56 | 1045/2048 | 65537/65536 | 4 / 94902 / 35 / 25 | 24852 / 39 / 1.3 |
| Q053 | [24773/25600, 4961/5120] | 58 | 1045/2048 | 65537/65536 | 8 / 157762 / 50 / 43 | 24498 / 54 / 1.2 |
| Q054 | [4961/5120, 24837/25600] | 60 | 1043/2048 | 65537/65536 | 4 / 93374 / 43 / 27 | 28476 / 44 / 1.5 |
| Q055 | [24837/25600, 24869/25600] | 63 | 1043/2048 | 65537/65536 | 6 / 115722 / 52 / 31 | 26520 / 51 / 1.3 |
| Q056 | [24869/25600, 24901/25600] | 66 | 521/1024 | 65537/65536 | 5 / 112340 / 60 / 29 | 26740 / 45 / 1.4 |
| Q057 | [24901/25600, 24933/25600] | 68 | 65/128 | 65537/65536 | 8 / 175438 / 52 / 50 | 59454 / 42 / 3.0 |
| Q058 | [24933/25600, 39/40] | 72 | 65/128 | 65537/65536 | 5 / 106706 / 39 / 30 | 28490 / 43 / 1.5 |
| Total | [619/800, 39/40] | | | | 303 / 13061130 / 60 / 3722 | 2828622 / 59 / 144.4 |

For this bundle the build, all 58 runs of the second implementation, 7 pieces of the first (the five
with the fewest boxes, `Q037_61o64_3051o3200` and the hand-run `Q043_6117o6400_97873o102400`) and
`./run.sh side` were rerun; every record matched. The other 296 pieces were not rerun.

### Exit codes (read from the sources)

| Program | 0 | 1 | 2 | 3 |
| --- | --- | --- | --- | --- |
| `cert15` | PASS | FAIL, TIMEOUT, boxes left open, or a side condition fails | usage, parameters not dyadic, bad `LSPLIT` or `SUBBOX` | an internal assumption fails (a box straddles u = 1; Lambda <= 1 or x_lo < 3c/8 in the contraction) |
| `cert18` | PASS | FAIL | stopped at the time limit with a checkpoint (`RESULT CHECKPOINT`), usage, bad parameters | - |

`runone.sh` writes the exit code of `timeout ... cert15` as the last line `rc=N` of the record;
`timeout` gives 124 if it has to stop `cert15`. `run17.sh` does not pass on the exit code of `cert18`;
read the `RESULT` line (a checkpoint can be continued with `run17.sh RESUME TAG SECONDS`). A TIMEOUT
or CHECKPOINT proves nothing. On a slower machine raise the time limits; box counts do not depend on
them.

## Known limitations

- Leaf boxes were not recomputed in exact rational arithmetic.
- The proof depends on the hardware honouring the round-upward mode for +, -, *, / and the square
  root. The first program needs the square root only within one floating-point step of the true
  value; the second needs it correctly rounded upward (IEEE 754 requires both).
- The results were reproduced only on x86-64 with gcc and g++ 13.3.0.
- Both implementations were written from the same text: the brackets B_I, B_II, B_m, h_x of both
  come from the J.5.25 page, so an error copied from there would be the same in both. The first
  implementation uses the constants table of the second.
- The tightest rectangle is Q037, and its margin rests on Theorem U, which was not checked again:
  omega at c_a and U = 1/Lambda_W is 7225433892651/194598161908976518144, about 3.7e-8 (exact, > 0),
  and Lambda_W - 1/U_c(c_a) is about 4.9e-7 (50-digit floating point, reported only). See lines 38,
  63 and 71 of `impl-1/runs/side19.out` and lines 37 and 60 of `impl-2/runs/sidecheck17.out`.
- The first implementation passes only when c is cut into pieces; its 303 pieces were chosen by a
  driver and once by hand. Their coverage is checked exactly by two scripts.

## `num/`: numerical experiments, not part of the proof

These records support sentences of the page section; none of them is a proof. `num/` keeps the
relative paths of the first implementation's working directory.

| Path | What it shows |
| --- | --- |
| `num/runs/mut/khalf_Q001_619o800_621o800.out`, `khalf_Q058_24933o25600_99759o102400.out` | `cert15` with kappa = floor(kappa_max / 2) (3 in Q001, 36 in Q058; kappa_max = (1 - c_b^2)/(1 - c_a)^2) fails at the depth limit on the first piece. |
| `num/runs/mut/fine_khalf_Q001_*.out`, `fine_khalf_Q058_*.out` | The same pieces cut into 8 slices each: all 16 slices fail. |
| `num/runs/mut/khalflong_Q030_151o160_3021o3200.out` | Q030 with kappa = 16, first piece: fails after 131 s with 20 failed boxes. |
| `num/mut.py`, `num/finemut.py` | The scripts that ran these mutations (they call `runone.sh` and read `params17_copy.txt` and `runs/state_main.json`; copy them into a work copy of `impl-1` to run them). |
| `num/adv19.py`, `num/hp19.py` | A separate 5 x 5 matrix model of one step (written from sections 1 to 4 of the J.5.25 page only), a constrained adversarial search, and a 50-digit recomputation of its end points. |
| `num/runs/adv/c080_*.json`, `c090_*.json`, `c095_*.json`, `c097_*.json`, `num/runs/adv/hp50.out` | End points of the search at c = 0.80, 0.90, 0.95, 0.97 with the constants of Q004, Q015, Q033, Q054 (5 objectives x 8 starts each) and their 50-digit recomputation: all 160 satisfy every constraint (smallest margin 8.5e-13) and every objective is positive, so no violation was found. |
| `num/runs/adv/c080k4_gap_psi.json`, `c097k31_gap_psi.json`, `hp50_calib.out`, `hp50_calib2.out` | The same search with kappa about halved (4 instead of 8 at c = 0.80, 31 instead of 60 at c = 0.97; `adv19.py` lines 24 to 33): points of the constraint set where Psi'/Psi - g < 0, recomputed with 50 digits as -0.0260756480907 (`hp50_calib.out` line 1) and -0.00593366790468 (`hp50_calib2.out` line 6). |
| `num/runs/t_Q058_sm1.out`, `num/runs/t_Q001_sm0.out` | Two trial runs that explain the c pieces and `SPLITMODE=1` (see above). |

Notes:

- The mutation records were run with the diagnostic switch `CEX=1` (a search for a counterexample at
  box centres); it found none. A failure of `cert15` at the depth limit does not by itself show that
  the mutated statement is false.
- The points found with kappa halved satisfy all constraints of the certificate (the region, (W1),
  (W2) and the gap), but it was not checked whether any trajectory reaches them.
- The adversarial search is a local search in 37 parameters; it can miss structured counterexamples.
  It covers only the four values of c listed.
- `hp19.py` reproduces `hp50.out` byte for byte from the four JSON files, and lines 1 to 8 of
  `hp50_calib.out` and of `hp50_calib2.out` from `c080k4_gap_psi.json` and `c097k31_gap_psi.json`
  (from `num/`: `python3 -I -B hp19.py runs/adv/c080_gap_psi-xb-mx-q-L.json ...`). The other lines of
  those two files come from searches whose inputs are not in this bundle. `adv19.py` itself stops on
  a time limit, so its search is not reproducible bit for bit.
- This bundle holds no run of the second implementation with kappa halved.
