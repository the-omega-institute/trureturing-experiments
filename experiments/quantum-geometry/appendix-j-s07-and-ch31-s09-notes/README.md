# Notes behind Appendix J.7 and Section 31.9.1

These files support two pages of *Geometric Intuition for Quantum Computing*. Appendix J.7 samples rational outputs of the two-sheet Klein64 channel and asks which share needs preparation rank two. Section 31.9.1 reads spectral heights on the equator of the minimal arc body and tests finite moment records for positivity.

| Note or program | Book section | Result in one sentence | Checks |
| --- | --- | --- | ---: |
| [preparation-rank-counts.py](preparation-rank-counts.py) | Appendix J.7 | Recounts every table of exact counts in the appendix by the integer criterion, compares that criterion with sums of three squares, reproduces the table of the limits $L_h(t)$ from the recurrence $F(h,t)$, and encloses the local densities by counting residues modulo $2^{13}$. | 90 |
| [Repairing a finite Toeplitz record](finite-lag-toeplitz-repair.md) · [program](finite-lag-toeplitz-repair.py) | §31.9.1 | A per-lag error budget repairs a Toeplitz record exactly when every rank-one witness passes; for a synthetic off-line cluster with polynomial $P$ the worst first unrepairable lag is $(t^2/\delta)(2r\log t+m\log\log t)+O(t^2)$, where $m$ is the largest multiplicity of a root of $P$ on the unit circle. | 18 |
| [The time line shared by two rotations](time-line-singular-value.md) · [program](time-line-singular-value.py) | §31.9.1 | The direct rotation and the two-step wall rotation of §29.5 share only the real axis, and their least nonzero stacked singular value is asymptotic to $\epsilon^2/(2\sqrt2)$. | 40 |
| [equator-reading-identities.py](equator-reading-identities.py) | §31.9.1 | Checks the exact phase identities of the normalized reading, the per-zero identity $-(z-1)^2/z=1/(\rho(1-\rho))$, the band chord identities with the bound $2/3$ and the error coefficient $4T^2+1/4$, and the octant address sum $(3+2^{-t})^L$. | 14 |

## Kinds of evidence

The notes give written proofs. The programs check finite cases, exact identities and the numerical examples printed in the book; they do not replace the proofs. The density enclosures in `preparation-rank-counts.py` test the local counting step of Appendix J.7 for fixed moduli only. The passage from those densities to limits is proved in the book.

## Running

Run from the repository root. The programs use only the Python standard library, read no files and were run with Python 3.13. Each one prints `ok   <claim>` or `FAIL <claim>` for every check and ends with `PASS <N> checks`, or exits with status 1.

```sh
python3 experiments/quantum-geometry/appendix-j-s07-and-ch31-s09-notes/preparation-rank-counts.py
python3 experiments/quantum-geometry/appendix-j-s07-and-ch31-s09-notes/finite-lag-toeplitz-repair.py
python3 experiments/quantum-geometry/appendix-j-s07-and-ch31-s09-notes/time-line-singular-value.py
python3 experiments/quantum-geometry/appendix-j-s07-and-ch31-s09-notes/equator-reading-identities.py
```

The first program takes about twenty seconds, the others less than one.
