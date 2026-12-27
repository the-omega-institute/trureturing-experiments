# Material cited once in Chapters 31 and 39 and in Appendices J and O

Each item supports one sentence of *Geometric Intuition for Quantum Computing*. Section numbers are those of December 2026.

| Item | Section | Result in one sentence | Checks |
| --- | --- | --- | ---: |
| [The normalized square of an unknown state with a random number of copies](square-readout-random-stopping.md), [program](square-readout-random-stopping.py) | Appendix J.3 | One protocol turns copies of any positive definite real $R$ into a state that is $R^2/\operatorname{tr}(R^2)$ on average and stops with probability 1. Every protocol that is exact on all these inputs has delivery probability 0 on singular real inputs. | 25 |
| [Affine-plane system modulo 3 and 9](affine-plane-lifting-kernel.py) | Appendix O.2.4 | With 72 basis coordinates, 36 deletion equations and 126 extension equations the kernel modulo 3 has dimension 11, and the part that lifts modulo 9 has dimension 9. | 10 |
| [Five kernels on ten lattice partitions](arithmetic-pivot-kernel-partitions.py), [log of the original run](arithmetic-pivot-kernel-partitions.log) | §31.2 | Interval arithmetic at 256 and at 320 bits certifies 616 pairs of corresponding balls. All pairs overlap and the largest distance between centres is about $2.14\times10^{-42}$. | 616 |

## Kinds of evidence

The first item is a written proof. Its program checks finite cases and cannot replace the proof. The second item is an exact finite computation. It agrees with the decomposition $(\mathbb Z/9\mathbb Z)^9\oplus(\mathbb Z/3\mathbb Z)^2$, which has a [Lean proof](https://github.com/the-omega-institute/trureturing/blob/9e4d79362a6d19fedd6698a75c7d684ac614c6b4/D5/S3/Combinatorics/Matroids/RankThreeOmissionPotentials.lean). The third item is numerical evidence for the listed finite windows only.

## Running

Run from the repository root. The first two programs use only the Python standard library and finish within a few seconds.

```sh
python3 experiments/quantum-geometry/ch04-ch39-single-citations/square-readout-random-stopping.py
python3 experiments/quantum-geometry/ch04-ch39-single-citations/affine-plane-lifting-kernel.py
```

They print one line for each check and end with `PASS <N> checks`. They stop with a nonzero exit status at the first failure.

The third program needs python-flint 0.9.0.

```sh
python3 -u experiments/quantum-geometry/ch04-ch39-single-citations/arithmetic-pivot-kernel-partitions.py
```

It reads no files, stops at the first failed assertion and ends with `PASS all cross-precision enclosures overlap`. The program and its log are byte-for-byte the files as first published, so the checksum quoted in the book still applies. The run command in the program's header is that of the original machine.

```text
bc256a26c37a944e74804658f0cf93afd26033fdf58a740747e2ba7704db7a1f  arithmetic-pivot-kernel-partitions.py
9015d8b0d520eaba45149ccb42d1529de11ee373ecc8f53a757947048d1ecac0  arithmetic-pivot-kernel-partitions.log
```
