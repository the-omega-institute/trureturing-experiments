# Retention up to 3/8: the box certificate for the segments G to J2

This bundle holds the programs and run records behind Appendix J.5.24, section 7, of the book
"Geometric Intuition for Quantum Computing": the second group of constants on the seven segments
G, H1, H2, I1, I2, J1, J2, which together cover c in [139/400, 3/8].

| Segment | c | b |
| --- | --- | --- |
| G | [139/400, 7/20] | 23/32 |
| H1 | [7/20, 71/200] | 47/64 |
| H2 | [71/200, 9/25] | 47/64 |
| I1 | [9/25, 73/200] | 3/4 |
| I2 | [73/200, 37/100] | 3/4 |
| J1 | [37/100, 299/800] | 3/4 |
| J2 | [299/800, 3/8] | 49/64 |

All segments use k = 19, g = 33/32, ell = 4, b_s = 5/16, h2 = 1/8, h3 = 4, h5 = 25/16, and pick
h4 in {1/4, 1/2} box by box.

## What the bundle proves, and what it does not

It is a computer-assisted proof of the box certificate of section 7 on these seven segments: in each
of the three regions, every box of the initial box either passes all requirements or is discarded by
a necessary condition. It also holds the exact rational checks that the page needs next to it:

- the side conditions (S1), (S2), (S3), (S4'), (S5), s_max < 1/2 and z_max - b_s/b > 0 at the right
  end of each segment (`impl-1/check/sidecond.py`, `impl-2/side/sidecond16.py`);
- that the segments meet end to end, and that the nu_o pieces of the second implementation meet end
  to end and cover [-s_max(cbar), 0] (`impl-2/side/cover.py`).

It does not prove anything else. The lemmas of sections 2 to 6 and the proof of the theorem are
hand-derived. Segments A to F and the first group of constants (c <= 139/400) are not in this
bundle. No leaf box was recomputed in exact rational arithmetic. The near-tie lines in
`impl-1/out/tie_side.out` (from `check/tie_iv.py`) were used only to choose b; they are not a premise
of the proof. Node counts and seconds only describe one run; they are not part of the proof.

## Files

| Path | What it is |
| --- | --- |
| `impl-1/cert/s14cert.c` | The first ("former") implementation, one file. |
| `impl-1/cert/run.sh` | Original wrapper: one segment and region per call, record in `out/`. |
| `impl-1/out/*_G1.out`, `*_G2a.out`, `*_G2b.out` | Its 24 passing run records (G1, G2a, G2b are regions 1, 2, 3). |
| `impl-1/check/sidecond.py`, `impl-1/check/tie_iv.py`, `impl-1/out/tie_side.out` | Exact side conditions and near-tie check; their output. |
| `impl-2/cert16.c`, `impl-2/base_from_r12.inc` | The second ("latter") implementation and its one include. |
| `impl-2/run.sh` | Original wrapper: one run per call, record in `out/`. |
| `impl-2/rtest.c` | Small test that the round-upward mode is in effect with the compile flags. |
| `impl-2/out/*.out` | Its 29 passing run records (R1, R2, R3 are regions 1, 2, 3; `_p<i>` is a nu_o piece). |
| `impl-2/side/sidecond16.py`, `impl-2/side/sidecond16.out` | Exact side conditions; output. |
| `impl-2/side/cover.py`, `impl-2/side/cover.out` | Exact check of segments and nu_o pieces; output. |
| `num/` | Only numerics, not part of the proof (see the last section). |
| `run.sh` | Rebuild and rerun everything under `/tmp`. |
| `SHA256SUMS` | Checksums of every file of the bundle except itself. |

All files are the original files, byte for byte. No run record was changed: they contain no local
absolute paths, so no path prefix had to be replaced.

## The two implementations

- The first implementation is `impl-1/cert/s14cert.c`.
- The second is `impl-2/cert16.c` with `base_from_r12.inc`. Its new parts (conditions (W12), (W13),
  the intersection of the two Q_beta intervals, h4 box by box, four rounds of the iteration) were
  written from the formulas of the page, before and without looking at the code of the first.
- Shared code: both start from earlier implementations of the same family. The interval primitives,
  L_Q(c), the E_beta brackets of the three regions and the code for C_Q, F_Q, BL_-, den and Cre exist
  only once; both files carry copies of it. For these parts the two implementations are not
  independent.

## How to reproduce

Requirements, as measured: x86-64, gcc 13.3.0, bash, coreutils (`timeout`, `sha256sum`), Python 3
(3.13 used) with the standard library only. One thread, about 13 MB of memory per run.

```sh
sha256sum -c SHA256SUMS      # in this directory
./run.sh build               # copies to $WORK (default /tmp/klein64-retention-three-eighths), compiles, runs rtest
./run.sh side                # side-condition and coverage scripts, compared byte for byte
./run.sh list                # run IDs
./run.sh run impl-1/out/G_G2b impl-2/out/G_R3
./run.sh all                 # everything: about 1.25 hours on one core of the original machine
```

The build commands are the ones written in the source headers:

```sh
gcc -O2 -frounding-math -ffp-contract=off -o s14cert s14cert.c -lm   # impl-1/cert
gcc -O2 -frounding-math -ffp-contract=off -o cert16 cert16.c -lm     # impl-2
gcc -O2 -frounding-math -ffp-contract=off -o rtest rtest.c -lm       # impl-2, then ./rtest must exit 0
```

With gcc 13.3.0 on x86-64 these commands reproduce, bit for bit, the binaries that wrote the
records: `s14cert` SHA-256 `db743e1d49bce171...`, `cert16` `080d7a5e4c031ea1...`, `rtest`
`8f0bb1d58270cb3d...` (the original binaries are not archived).

The run commands are the original wrappers:

```sh
# impl-1, from impl-1:  cert/run.sh TAG REGION c0 c1 b [part=6:4:i]
#   -> ./cert/s14cert box REGION c=c0:c1 b=b tl=570 [part=6:4:i] > out/TAG_REGION.out
# impl-2, from impl-2:  ./run.sh NAME REGION c0 c1 b [part=K:i nw0=W]
#   -> timeout 595 ./cert16 box REGION c0 c1 b=b tl=570 [part=K:i nw0=W] > out/NAME.out
```

`run.sh` takes c0, c1 and b from the table above. Two details:

- The first implementation runs J1, regions 2 and 3, on the wider range c in [37/100, 3/8] with
  b = 3/4 (records `J_G2a`, `J_G2b`), and J2, region 1, in four nu_o pieces (`J2q0` to `J2q3`,
  option `part=6:4:i`).
- The second implementation runs J1, region 1, in 2 nu_o pieces and J2, region 1, in 8
  (`part=2:i`, `part=8:i`). These piece runs also used `nw0=W`, which measures the width of nu_o
  against the full range W = s_max(cbar) (0.3251163627 for J1, 0.3278978921 for J2, as printed in
  the records). `nw0` only steers the choice of the bisection direction, and it is not printed in the
  record. The value was found by rerunning: `J1_R1_p1` and `J2_R1_p7` match their records with it;
  `J2_R1_p7` without it gives 3127467 nodes instead of 2039585 (it still passes).

`tl=570` is a time limit in seconds; the depth limit is 60 (the default).

### Why the compile flags are part of the proof

Both programs switch the processor to round-upward (`fesetround(FE_UPWARD)`). Upper ends are then
rounded up directly, and lower ends are computed as `-((-a) op b)`; square roots are widened by one
floating-point step on each side. This is only sound if the compiler keeps every operation as
written:

- `-frounding-math` stops gcc from assuming round-to-nearest, so it does not fold or move
  floating-point operations across the rounding-mode change.
- `-ffp-contract=off` stops gcc from fusing a multiply and an add into one FMA. A fused operation
  rounds once instead of twice and breaks the outward rounding of the lower ends.

Do not add `-ffast-math`, `-Ofast` or anything that implies them. `rtest` checks that the mode is in
effect for this compiler and these flags.

### What a correct rerun prints

Every proof record has a result line `tree nodes N, ... max depth D, failed 0, Ts -> PASS`. `run.sh`
compares a new record with the archived one after masking only the seconds; every other byte must be
the same.

Second implementation (the node table of the page; nodes, with passed and discarded leaves):

| Segment | Region 1 | Region 2 | Region 3 | Max depth |
| --- | --- | --- | --- | --- |
| G | 802255 | 449953 | 114675 | 33 |
| H1 | 1198363 | 700031 | 185403 | 35 |
| H2 | 2228891 | 977409 | 388055 | 36 |
| I1 | 4998303 | 1614649 | 981361 | 37 |
| I2 | 12886749 | 2514771 | 3107485 | 41 |
| J1 | 45942106 (2 pieces) | 5393087 | 13545113 | 45 |
| J2 | 72885706 (8 pieces) | 5972185 | 23105667 | 45 |

- Second implementation: 29 runs, 199992217 nodes, 2251 s; single runs take 2 to 344 s.
- First implementation: 24 runs, 2193 s; single runs take 2 to 498 s. Its J2 region 1 pieces add up
  to 77113464 nodes, max depth 45.
- `impl-2/side/sidecond16.out` and every block of `impl-1/out/tie_side.out` end with
  `all side conditions: ok`; `impl-2/side/cover.out` reports `True` for the segments and for both
  piece checks.
- `impl-2/side/cover.out` is the last 6 lines of the output of `python3 side/cover.py`: the script
  first prints the table of `sidecond16.out` again when it imports `sidecond16`. `run.sh` compares
  those 6 lines. `impl-1/out/tie_side.out` is rebuilt by `run.sh` from the two scripts, one block per
  b segment (G, H, I, J1, J2; H and I cover H1, H2 and I1, I2, and the checks are at the right end).
  These two command lines were reconstructed from the files; both give byte-identical output.

Memory: about 13 MB peak resident size on the reruns (measured).

### Exit codes (read from the sources)

| Program | 0 | 1 | 2 | 3 |
| --- | --- | --- | --- | --- |
| `s14cert` | PASS | FAIL (a box failed at the depth limit) | usage, failed side condition, bad `part=` | TIMEOUT |
| `cert16` | PASS | FAIL | usage, unknown argument, failed side condition, constant not exactly representable | TIMEOUT |
| `rtest` | round-upward is in effect | it is not | - | - |

`timeout 595` in `impl-2/run.sh` returns 124 if it has to stop `cert16`. A TIMEOUT proves nothing.
On a slower machine raise `tl=570` (and `timeout 595`) in the copy under `$WORK`; node counts do not
depend on the limit.

## Known limitations

- Leaf boxes were not recomputed in exact rational arithmetic.
- The proof depends on the hardware honouring the round-upward mode for +, -, * and /, and on the
  square root being within one floating-point step of the true value (IEEE 754 makes it correctly
  rounded; both programs widen it by one step on each side).
- The results were reproduced only on x86-64 with gcc 13.3.0.
- The shared parts listed above were written once and copied into both programs. An error there
  would not be caught by comparing the two implementations.

## Only numerics, not part of the proof (`num/`)

These records belong to the mutation paragraph and table at the end of section 7 of the page and to
its sentence on the rerun with h4 = 1/2 everywhere. They prove nothing.

- `num/impl-2/out/mut/`: runs of the second implementation with one change each. `*_h4h.out`:
  h4 = 1/2 everywhere (all pass, 205166759 nodes in total); `I1_R1_NOUCAP` (drop (W12)),
  `J1_R1_b2332`, `J1_R1_k8`, `J1_R1_g43`, `J1_R1_k60`, `J2_R1_p0_h4q` (h4 = 1/4 everywhere): fail;
  `J2_R1_b34_p0`, `J2_R1_b34_p7` (b = 3/4 on J2): time out; `J2_R1_p0_NOGAP`, `J2_R1_p0_nit2`,
  `J2_R1_p0_NOQT`, `I1_R*_NOQT`: pass. `*.log` are the one-line summaries printed while they ran.
  The header line of each record names the change; the full command lines were not recorded.
- `num/impl-1/check/mutate.sh` and `num/impl-1/out/mutate.out`: mutation runs of the first
  implementation (120 s limit, one line per run with its arguments). The script expects to sit in
  `impl-1/check/` next to a built `impl-1/cert/s14cert` and reads one `label | region | args` line per
  run on standard input.
