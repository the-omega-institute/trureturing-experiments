# How much uncertainty in a zero ordinate can an exact Haar sampling design tolerate?

Use the [six-prime clock experiment](zero-clock-orthogonal-support.md) and choose ordinates from the first 384 positive zeta zeros. Allow each selected ordinate $\gamma_i$ to enter its six clocks as $\gamma_i+e_i$, with the errors independently chosen in the adversarial sense: the allowed set is the full box $|e_i|\le r$. Give the perturbed node its original nonnegative weight and retain the convention that a zero cosine has positive sign. Ask for the largest common error radius achievable while the weighted probability remains exactly the Haar-phase answer on **every** real starting ray for **all** these errors.

Both optimal designs from the support problem can attain
$$
r_* = \frac{749\pi}{4\log 13}-\gamma_{96}
\in (0.009502520866446397,\;0.009502520866446399).
$$
The design with arbitrary positive weights still needs only 33 distinct nodes. With equal weights, 128 distinct nodes suffice. No choice of nodes and fixed weights from this prefix admits a larger error box.

To prove the upper bound, the rotor class $((-1,1,-1),(-1,-1,1))$ up to simultaneous sign occurs just once in the prefix, at index 96 and address 429. Isolated witness rays force each class to carry $1/128$ in any exact design. Thus node 96 is indispensable. Its next change of readout class is the zero of $\cos(2u\log 13)$ at $u=749\pi/(4\log 13)$. The bit is positive on the left and at the tie. Directly to the right the address is $429+2048=2477$ and gives an inactive rotor class. Changing just this coordinate therefore loses $1/128$ on an isolated witness. The other perturbations in the box may be set to zero.

For the lower bound, the replay computes both adjacent changes of **class** around each of the 384 ordinates. Along the real height coordinate, the only possible sign changes occur at
$$
u=\frac{(2j+1)\pi}{2k\log p},\quad j\ge0,\quad k\in\{1,2\}.
$$
The program generates these cuts through height 670, certifies their strict order by Arb intervals, and flips the indicated address bit at each cut. Before the first cut all six cosines and their doubles are positive. It records the cuts at which the resulting class changes. At any sign boundary, its tie convention agrees with one of the two adjoining addresses. Therefore ignoring a cut whose two sides have the same class preserves the full readout there as well.

Every active class other than the indispensable one has a representative for which the distance to both adjacent class changes strictly exceeds $r_*$. The 96th node is stable also at its right endpoint because that tie takes its original bit. Among the 295 inactive ordinates, 277 have margin strictly above $r_*$. Choose one safe representative for each active class, giving it mass $1/128$. For the positive-weight rule assign $3/4$ to one safe inactive node. For the equal-weight rule add 96 distinct safe inactive indices. Each selected node retains its class throughout the closed box, giving the asserted guarantees. The computation concerns the spectral ordinate used to drive all six clocks at one node. Converting this error bound into a laboratory timing tolerance requires a clock calibration. [Exact interval replay](zero-clock-height-tolerance.py)
