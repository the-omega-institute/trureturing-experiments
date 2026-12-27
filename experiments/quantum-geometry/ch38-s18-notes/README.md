# Notes behind section 38.18

Section 38.18 of *Geometric Intuition for Quantum Computing* compares an S arc with a semicircle of the same length, lets 64 two-sided Hurwitz gates act on the end states, and selects the gates by the phases of zeta zeros. The notes in this directory give the proofs and calculations behind the sentences that cite them. All results are written proofs or finite calculations. None of them is a Lean verification. Statements taken from the literature are named in the notes.

| Note | Part of the section | Result in one sentence | Checks |
| --- | --- | --- | ---: |
| [Equal-length taiji paths](equal-length-taiji-paths.md) | 38.18.2 | Slanted rulers, delays, gyroscopes and accelerometers separate the S arc from the semicircle of equal length, with sharp bounds and shortest times. | 50 |
| [Hopf lifts of the two paths](hopf-lifts-of-the-taiji-paths.md) | 38.18.2 | Two attitude reports separate the paths up to an error of about 2.84°, three reports up to about 10.91°, and two phases recover a common small translation. | 33 |
| [Gates with erased labels](erased-gate-labels.md) | 38.18.3 | After $d$ random gates two fixed inputs give the same law or laws at distance at least $4^{-d}$. The sharp error factors of the inversion are given. | 54 |
| [Scalar intensities without addresses](scalar-intensities-without-addresses.md) | 38.18.3 | The unlabelled intensities determine the four squared coordinates at every depth, with a loss of the order $4^d$. | 19 |
| [One fixed axis](gates-seen-along-one-axis.md) | 38.18.3, 38.18.4 | Best rational calibration for each size of denominator, 4 and 5 preparations for one and two beats, and the best input for one or two signed readings. | 23 |
| [Address bits](route-address-bits.md) | 38.18.3 | One separating address bit needs degree 3 and 15 monomials, two quadratic bits need 8. The first 2048 zeros reverse the order of two miscopied tables. | 20 + 5 |
| [Two circles and planar loops](two-circles-and-planar-loops.md) | 38.18.3 | Behind erased gates two orthogonal circles stay at the distance $2\arcsin(\sin a\sin b)$ from all planar loops. | 17 |
| [Prime queries and sorted decoding](prime-queries-and-sorted-decoding.md) | 38.18.4 | With $r$ wrong answers $3r+2$ prime queries are needed. Sorting the coordinates decodes the height with the sharp error, also across a sorting boundary. | 47 |
| [Probes for the gate depth](gate-depth-probes.md) | 38.18.4 | The largest squared distances of opposite decisions are $1/(4+\sqrt5)$, $1-1/\sqrt2$ and $4-2\sqrt2$ for signed, projective and two-axis readings. | 24 |
| [Prefixes of the zeta zeros](zero-prefix-thresholds.md) | 38.18.4 | Among the first 32768 zeros a threshold for equal classes exists for every prefix from 18582 on, and one common threshold from 18605 on. | 12 + 4 |
| [Catalogues of zeta zeros](zeta-zero-catalogues.md) | 38.18.4 | The sharp errors of the continuous model are attained by zeta zeros in the limit, with rates. | 34 |
| [Clocks fitted to the S arc](s-arc-clock-fitting.md) | 38.18.2 | Rational mountings and the 32, 16 and 16 instruments that separate the S arc from the semicircle, with the first order term of a small delay. | 24 |
| [Shutter times on the S arc](s-arc-shutter-times.md) | 38.18.2 | Among all layouts with four distinct times the stated one and its time reversal have the best coefficient, and two Hopf readings through one unknown gate suffice. | 17 |
| [Readings while the axis moves](moving-axis-route-readings.md) | 38.18.2 | Leaving a pole, the slowest pair separates with the coefficient 722/32761, a circle of curvature 5 confuses a share 1.55e-5 of the angles at the error 1e-12, and three exposures separate 92 or 168 classes. The shortest exposure plans for two prime clocks have 5 and 9 points. | 22 + 10 |
| [Prime addresses and one fixed coordinate](addresses-and-fixed-readings.md) | 38.18.3, 38.18.4 | Error rates 6.7734 % and 3.4818 % for shared gates, the least prime bound 1583 modulo 71, the four pairs of register bits after one Hopf reading, and the best scale for one fixed coordinate. | 22 |
| [Six free clocks and wrong readings](orthogonal-clock-fits.md) | 38.18.4 | The values of $\rho_q$, the thresholds of the reflected route and the curves for 14 and 15 deletions, by row counts and rational weights. | 20 + 11 |
| [Intensities at four addresses](four-address-intensities.md) | 38.18.4 | One calibrated reading separates 4608640 candidates, exactly the 696 balanced sets of four addresses work with an unknown mounting, $2e+4$ addresses tolerate $e$ erasures, 654 different functions, and the best pair of zeros for one scalar. | 21 + 7 |
| [Covering radii of 380 zeros](six-clock-covering.md) | 38.18.4 | The radii 0.30008, 0.15188 and 0.17343 turns for one fixed zero, two free zeros and a start before the end, with exact formulas. | 10 + 3 |
| [Zero windows for the waist routes](waist-clock-windows.md) | 38.18.4 | The half-widths for the zeros 270 to 649, the sixth power law with the volume 463/3150, and the laws for neighbouring zeros and blocks of zeros. | 9 |
| [Gate labels and weak measurements](labelled-gate-channels.md) | 38.18.3 | Which gate pairs keep one Hopf fibre, how a same-fibre reference recovers a hidden axis, and the exact channel distances for one or two orthogonal weak measurements under every kind of gate label. | 38 |
| [Orienting the prime clocks](clock-orientation-heights.md) | 38.18.4 | The half-width $D=0.15286\ldots$ for a shared height, $0.15208\ldots$ for the best five edges fitted one by one, and $D$ again for the star with one shared batch. | 7 |

## Running the programs

Each note has a program of the same name. It prints one line per check, ends with `PASS <number> checks`, and exits with an error if a check fails. The programs use only the Python standard library (3.10 or later), for example

```sh
python3 experiments/quantum-geometry/ch38-s18-notes/erased-gate-labels.py
```

`route-address-zero-window.py` (5 checks), `zero-prefix-words.py` (4 checks), `moving-axis-route-readings.py`, `two-clock-exposures.py`, `addresses-and-fixed-readings.py`, `four-address-intensities.py`, `four-address-scalar.py`, `six-clock-covering.py`, `waist-clock-windows.py` and `clock-orientation-heights.py` need `python-flint` and were run with version 0.9.0. `four-address-scalar.py` and `waist-clock-windows.py` also need `numpy`. `orthogonal-clock-rows.cpp` and `six-clock-covering.cpp` are C++17 programs; the comment at the top of each gives the commands. They certify the gate words of the first 2048 and 32768 zeta zeros with interval arithmetic. The other programs read the results as data: `route-address-bits.py` contains the 64 frequencies, and `zero-prefix-words.txt` contains the words. `zero-prefix-words.py` takes about ten minutes of processor time, all others at most a few minutes. `notes_common.py` holds the shared helpers.
