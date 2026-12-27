# Notes for section 22.4: Robin readouts on zero-gate rays

These notes give the written arguments behind several finite Robin address tests in section 22.4 of *Geometric Intuition for Quantum Computing*. Each note comes with a program that checks its numbers. Run the programs from this repository root with python-flint 0.9.0, for example `python3 experiments/quantum-geometry/ch22-s04-notes/single-endpoint-ray-error.py`. Each program prints one line per check and ends with `PASS <n> checks`. It exits with a nonzero status if any check fails. The proofs are written arguments, not Lean proofs.

| Note / program | Book section | Result | Checks |
| --- | --- | --- | --- |
| [two-query-depth-three-dual](two-query-depth-three-dual.md) / [.py](two-query-depth-three-dual.py) | 22.4, two-query lower bound | At depth three two queries cannot decide the Robin minimum: a 234-term integer certificate makes the two-query equations inconsistent. | 13 |
| [single-endpoint-ray-error](single-endpoint-ray-error.md) / [.py](single-endpoint-ray-error.py) | 22.4, single-endpoint readout | Every ray minimum lies at one of two frames fixed by the address, and choosing the first frame costs at most the stated excess. | 11 |
| [single-endpoint-sharpness](single-endpoint-sharpness.md) / [.py](single-endpoint-sharpness.py) | 22.4, single-endpoint readout | Powers of three with a fixed prefix approach every excess ratio between 0 and 1, so the bound is sharp. | 19 |
| [ray-minimum-to-precision](ray-minimum-to-precision.md) / [.py](ray-minimum-to-precision.py) | 22.4, single-endpoint readout | A finite atanh series and a rounding rule give the ray minimum to any requested precision. | 7 |
| [robin-tie-count-and-halting](robin-tie-count-and-halting.md) / [.py](robin-tie-count-and-halting.py) | 22.4, ties and halting | Ties between adjacent frames are rare, and a reader that may abstain always halts. | 10 |
| [near-tie-powers-of-three](near-tie-powers-of-three.md) / [.py](near-tie-powers-of-three.py) | 22.4, ties and halting | Interval checks of the near-tie rows, and a construction of near ties for each prefix. | 35 |
| [first-extremum-order](first-extremum-order.md) / [.py](first-extremum-order.py) | 22.4, first extrema | If the relative minimum comes first, the absolute minimum follows one frame later and is negative; if it comes later, the whole ray is positive. | 7 |
| [normalized-score-peak-frame](normalized-score-peak-frame.md) / [.py](normalized-score-peak-frame.py) | 22.4, first extrema | The peak frame of the normalized score depends only on the depth, except at sparse split depths. | 10 |
| [two-frame-ratio-test](two-frame-ratio-test.md) / [.py](two-frame-ratio-test.py) | 22.4, two-frame test | A frame gap computed from the address forces the normalized score to fall, and trial division bounds the divisor ratio in polynomial time. | 5 |
| [lcm-endpoint-frame-switch](lcm-endpoint-frame-switch.md) / [.py](lcm-endpoint-frame-switch.py) | 22.4, lcm endpoints | Within one bit length the lowest frame of the endpoints switches at most once, and explicit prime estimates fix it for the 85-frame record. | 13 |
