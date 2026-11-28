# Shared electroweak inputs distinguish two spectra with overlapping predictions

In the [joint electroweak input box](ch39-gauge-ew-box.md), let $a_n(e,s)$ be the low-energy strong coupling required by the unique three-way crossing of spectrum $n$ in the scale rectangle $28.940\le L\le29.140$, $0.117\le\alpha_s(M_Z)\le0.119$. Here $e\in[127.90,127.96]$ is the low-energy inverse electromagnetic coupling and $s\in[0.23125,0.23133]$ is the squared weak mixing angle. Holding both inputs common gives the uniform strict bounds

$$
0.00001<a_{11934}(e,s)-a_{58214}(e,s)<0.00024.
$$

Nevertheless, on the single slice $s=0.23129$, each spectrum attains the same strong coupling $0.1184$ at its own value of $e$. At $e=127.90$ both predictions exceed the target and at $e=127.96$ both fall below it. Each prediction is continuous. Indeed, for inputs converging to a limiting input, the crossings live in a fixed compact rectangle. Every convergent subsequence has a limit solving the crossing equations by continuity, including at sharp mass thresholds. The unique crossing at the limiting input identifies every such subsequential limit. The intermediate value theorem supplies an input for each spectrum, and the positive separation enforces different inputs for those two hits.

For the joint comparison, partition the same box into twelve equal intervals in $e$ and eight in $s$. In each of the 96 cells enclose each unique three-way coupling by repeated interval images. Subtract the two bounds from that same cell before taking the union over the box. Each cell difference contains every difference for its common inputs, even though the two interval evaluations allow the inputs to vary independently inside the cell. The four endpoint checks on the central mixing-angle slice use point inputs. The result compares the fitted low-energy couplings across spectra. Their crossing scales may also differ.

Run `python3 ch39-gauge-common-spectrum.py` with Python 3.12 and python-flint 0.9.0. Individual rows can be reproduced by passing their zero-based indices. [Paired interval replay](ch39-gauge-common-spectrum.py)
