# Sharp phase resolution for agreement of two clocks on the same trajectory

Use the [same-trajectory calibration experiment](pathwise-clock.md). One circular phase chooses the initial ordered pair in six equal half-open intervals. Within every current interval a return occupies its first fraction \(r\), and taking the third axis occupies the rest. Compare \(m\) single-gate increments with \(m\) two-gate increments of the same word. Let \(E_m\) be the event that one permutation of the three axes aligns all the recorded increments. Let \(E_m(\pi)\) prescribe that permutation across all initial pairs. Write \(D(\mu)\) for the circular interval discrepancy of the phase law \(\mu\) relative to normalized length.

Suppose \(r\downarrow0\), \(mr\to\lambda\in(0,\infty)\), \(D\to0\), and \(D/r\to c\in[0,\infty]\). Over all phase laws with \(D(\mu)\le D\), the limiting minimum and maximum agreement probabilities are
\[
 s e^{-2\lambda},\qquad
 s\left(e^{-2\lambda}+\int_0^{2\lambda}\min(3c,e^{-v})\,dv\right).
\]
Use \(s=1\) for \(E_m\), \(s=1/3\) for a preassigned transposition, and \(s=0\) for a preassigned identity or three-cycle. The same two bounds with \(s=1/3\) are the limiting extrema of the *best* preassigned permutation. At \(c\ge1/3\) the upper limit equals \(s\). At any positive \(c\) the upper and lower limits differ for the two readers with \(s>0\). In particular \(D=o(r)\) is necessary and sufficient for interval discrepancy alone to guarantee the uniform-phase limit for all allowed phase laws at this critical scale.

## Where can an agreeing word first return?

Fix a pair \((a,b)\), put \(d=a\oplus b\), and denote by \(\sigma\) the transposition fixing \(b\) and exchanging \(a,d\). Within this initial interval the cells \(B_t\) of first return at gate \(t\) occur in order \(t=3,\dots,2m\), followed by the no-return interval. Their lengths are \(q_t=r(1-r)^{t-3}/6\). Except for the first two return cells the first four gates force \(\sigma\). Even first returns from gate six already preclude agreement. At an odd first return \(5\le t=2j-1\le2m-3\), write the reference cycle from gate \(t\) as \((x,y,z,x)\). The return switches \(x\) to \(y\). Matching pair \(j\) requires the second axis to be \(x\). Matching pair \(j+1\) requires the two axes \(z,x\), in that order because the previous axis is \(x\). The fine clock at both comparisons still follows the reference cycle. Consequently all agreeing words in \(B_t\) have the next three decisions continuation, continuation, return. This puts them in one interval contained within distance \(3r q_t\) of the left endpoint of \(B_t\). The two continuations skip a fraction \(1-(1-r)^2\) of the cell and the following return uses a fraction \(r(1-r)^2\).

Every such odd cell contains an agreeing word. Swap the two axes of the original pair at the first return. To append each later pair \(k\), its required product \(\sigma(A_k)\) is already known from the written prefix of length \(2k-2\). Of the other two axes choose as first one distinct from the last written axis and use the remaining one as second. Every transition has distinct neighbors and can therefore be realized by the native decisions. This constructs an entire positive-length word cell of agreement inside each required interval.

## How much mass can be put into the agreeing cells?

For a nonempty proper union \(E\) of finitely many half-open word cells the exact upper mass is
\[
 |E|+\sum_{G}\min(D,|G|),
\]
summing over the maximal gaps of \(E\) on the circle. Each gap can lose at most its mass or \(D\). For attainment, move the last \(\min(D,|G|)\) of its uniform mass to the left endpoint of the following component of \(E\). In cyclic order the cumulative mass error stays in an interval of width \(D\), which bounds the error on every arc, including wrapping arcs. The complementary formula gives the minimum. [Circular run formula](phase-word-horizon.md)

In each of the \(6s\) eligible initial intervals, bound \(E\) below by the no-return interval and one constructed word interval per interior odd \(t\). For the upper bound use the containing interval with the three forced decisions for each such \(t\), together with no-return. The omitted edges at \(t=3,4,2m-1,2m\) may be added for the upper bound at cost \(O(r+D)\): within each of the six initial intervals these cells form at most two intervals of total length at most \(4r/6\). In an ineligible initial interval any agreement for the prescribed permutation must already have returned by gate four. For the adaptive reader every initial interval is eligible.

In either bounding union, chosen odd-cell intervals have total length at most \(3r\sum_t q_t\) per initial pair. For consecutive interior odd cells \(t,t+2\), their gap has length \(q_t+q_{t+1}\) up to an error bounded by \(3r(q_t+q_{t+2})\). Summing these errors costs \(O(r)\) since the cap function is 1-Lipschitz. The finite number of gaps at the beginnings and ends of the initial intervals contribute \(O(D)\), even where a gap spans an entire ineligible initial pair. The combined no-return length is \(s(1-r)^{2m-2}\). Thus both upper-mass formulas have this leading term plus
\[
 6s\sum_{\substack{5\le t\le2m-5\\t\ \mathrm{odd}}}\min(D,q_t+q_{t+1}) + O(r+D).
\]
With \(v=(t-3)r\), adjacent summands are spaced by \(2r\) and \((q_t+q_{t+1})/r=(2-r)(1-r)^{t-3}/6\to e^{-v}/3\) uniformly on the bounded range. This is the Riemann sum for the integral above. The no-return intervals also give a lower mass of at least \(s(1-r)^{2m-2}-6D\). Uniform phase attains the same limit by the first-return estimate. For the best preassigned permutation the maximum commutes with the supremum over laws since there are only six choices. For the minimum one can use a single transposition for the lower bound and the uniform law for the upper bound.

For the actual prime-2 phases of positive zero ordinates the [RH input and explicit-formula estimate](rare-phase-resolution.md) supply an upper bound on their discrepancy. The extremizing measures above range over arbitrary phase laws. Whether actual ordinate measures approach an extremum in the critical band requires further information about their distribution inside the first-return cells. The [exact finite replay](pathwise-discrepancy.py) constructs witnesses, tests the three forced decisions and computes the extremal masses for four calibrations. For example at \(m=6,r=1/4,D=1/24\), adaptive agreement ranges from zero to one, with Haar value \(36207/262144\). For the transposition exchanging the first and third axis labels the maximum is \(2261641/6291456\).
