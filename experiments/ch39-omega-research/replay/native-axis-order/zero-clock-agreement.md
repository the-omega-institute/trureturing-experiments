# Single and paired clocks on the first 384 positive ordinates

For each of the first 384 positive zeta ordinates \(\gamma\) use one phase \(x=\{\gamma\log(2)/(2\pi)\}\) for an entire sequence of native coordinate-axis gates. The six adjacent equal intervals of the circle choose the ordered pair of initial distinct axes in lexicographic order on \((i,j,k)\). At every later gate the first fraction \(r\) of the current interval returns to the axis used two gates ago. The remainder takes the third axis. For each trial compare the first \(m\) axes with the \(m\) increments obtained by grouping the very same gates into successive pairs and multiplying modulo sign. This uses \(2m\) gates for the paired clock. [Native update and clock agreement](pathwise-clock.md) · [Positive-ordinate phase preparation](phase-word-horizon.md)

The second and third count columns compare two calibration rules. The per-record rule allows one permutation of the three axis labels per ordinate, held fixed throughout its record. The common rule must use one permutation for all 384 records, and the table shows the largest of its six match counts. The no-return column counts the ordinates without any return over the first \(2m\) native gates. They are all accepted by the per-record rule.

| Return probability | Recorded ticks | No return | Per-record calibration | Common calibration |
|---:|---:|---:|---:|---:|
| 1/4 | 2 | 210 | 363 | 112 |
| 1/4 | 4 | 67 | 149 | 51 |
| 1/4 | 8 | 4 | 12 | 5 |
| 1/4 | 12 | 0 | 0 | 0 |
| 1/16 | 8 | 155 | 179 | 69 |
| 1/16 | 16 | 51 | 61 | 25 |
| 1/16 | 32 | 4 | 6 | 3 |
| 1/16 | 48 | 0 | 0 | 0 |
| 1/64 | 32 | 149 | 156 | 60 |
| 1/64 | 64 | 50 | 55 | 20 |
| 1/64 | 128 | 4 | 5 | 3 |
| 1/64 | 192 | 0 | 0 | 0 |

For example at \(r=1/64,m=64\) there are five agreeing records containing at least one return. The counts over the six common permutations in lexicographic order of their image triples are \((0,17,20,0,0,18)\). Two distinct fine labels at the start ensure that each agreeing record determines a unique permutation for \(m\ge2\), which explains why these counts sum to 55. At \(mr=3\) every tested return rate has zero surviving records in this sample. Under uniform phase the no-return event alone has the strictly positive probability \((1-r)^{2m-2}\). The [phase discrepancy extrema](pathwise-discrepancy.md) describe how interval discrepancy limits agreement over a family of input laws.

The [certificate](zero-clock-agreement.py) uses Arb at 144-bit precision to enclose all phases in individually determined half-open bins of width \(1/(6\cdot4^{40})\). Write \(r=1/K\). For each gate it verifies that the entire surviving phase enclosure lies in the chosen child before rescaling the endpoints by \(y\mapsto Ky\) or \(y\mapsto(Ky-1)/(K-1)\). All calculations after bin selection use integers. Each tick removes permutations that already disagree at that tick. When this set becomes empty every extension is excluded, and the no-return event is also excluded. This permits certification through the longest tested horizon without resolving additional digits of phases whose records have already failed. The measured circular discrepancy for the 384 inputs is \(0.11206937241403336394\) to the displayed precision.
