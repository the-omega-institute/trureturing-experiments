# Resolving the shortest three-cycles in a zero-phase sample

Use the prime-2 phase of one positive zero ordinate to choose an initial ordered pair and the successive gate decisions. At every subdivision the first fraction \(r\) of the current interval is the return branch, with \(0<r<1\). For \(m\ge4\) let \(A_m\) be the set of phases for which the fine and paired clocks align by a three-cycle using the fewest possible returns. Write \(d\) for the least integer with \(4\cdot 2^d>m\), \(k=d+1\), \(n=2m-2\) and \(N=\lceil(4\cdot 2^d-m)/3\rceil\). There are \(N\) shortest decision words per frame. Each specifies a half-open interval of length
\[
 \ell= r^k(1-r)^{n-k}/6 .
\]
For any allowed circular interval discrepancy \(D\ge0\), the exact minimum probability of the event is
\[
 \min_{D_{\rm circ}(\mu)\le D}\mu(A_m)=6N\max(\ell-D,0).
\]
Here discrepancy is the supremum of the absolute difference from uniform probability over half-open circular intervals. If \(D<\ell\), every shortest word in every initial frame has positive mass. At \(D=\ell\) one phase law avoids all of them. [Characterization of the shortest words](three-cycle-depth.md)

## Why a single interval length is sharp

The shortest words have identical Hamming weight \(k\) and set the free decision \(X_{2m-1}\) to zero. The left-to-right ordering of the words within each frame is binary lexicographic order with the return branch first. Two consecutive binary strings of the same Hamming weight must end in 01 and 10 with identical preceding digits. They therefore differ on their penultimate decision. Since that decision is fixed for all shortest words, there is a positive gap between any two selected intervals. The extreme words of a frame are constant and each falls outside the selected set. Thus no pair touches across a frame boundary.

Put \(s=\min(D,\ell)\). Each selected interval must have probability at least \(\ell-s\). To attain all these lower bounds at once, start from uniform measure. In each selected interval \([a,b)\), remove the uniform mass on \([b-s,b)\) and place it at \(b\). Every such endpoint lies outside the union. As one traverses the phase circle, the cumulative mass difference stays between \(-s\) and zero, returning to zero after passing each endpoint. Every half-open circular interval therefore has error at most \(s\). This also gives uniform relative accuracy for \(A_m\) over all such laws exactly when \(D=o(\ell)\) along a sequence of parameters. The upper estimate follows from the individual bounds \(\mu([a,b))\le\ell+D\).

## Sufficient height for actual positive zeros

Take all positive zeta ordinates through height \(T\), with their analytic multiplicities. Use the established prime-2 phase discrepancy \(D_T=O(1/\log T)\). Its derivation uses the critical-line statement and the explicit-formula estimate together with the prime-phase discrepancy argument. The pinned Landau envelope quantifies its frequency dependence. Thus \(\ell\log T\to\infty\) suffices for the empirical probability of the selected event, divided by \(6N\ell\), to tend to one. When \(r\to0\) and \(mr\to\lambda\in(0,\infty)\), we have \(k=\log(1/r)/\log 2+O(1)\) and \((n-k)\log(1-r)\to-2\lambda\). Consequently
\[
 \log(1/\ell)=\frac{(\log(1/r))^2}{\log 2}+O(\log(1/r)).
\]
A sufficient condition on the rate is \(\limsup (\log(1/r))^2/\log\log T<\log 2\). Necessity of this height growth for the actual ordinates is open. The extremizing laws in the discrepancy calculation place atoms at coding endpoints. [Pinned RH input](https://github.com/the-omega-institute/trureturing/blob/62fa73c32c7791f376b5f423df539f8b7d4fcae6/D5/S3/Zeros/GRH.lean#L18) · [Explicit-formula envelope](https://github.com/the-omega-institute/trureturing/blob/62fa73c32c7791f376b5f423df539f8b7d4fcae6/D5/S3/Weil/ZetaExplicit/LandauUniformCutoff.lean#L572-L577) · [Prime-phase input and arithmetic coding](rare-phase-resolution.md)

## The first 384 ordinates

At four ticks there are 12 shortest cells across the six frames. For \(r=1/4,1/8,1/16\) the first 384 positive ordinates hit these cells 18, 9 and 1 times, occupying 9, 8 and 1 distinct cells respectively. At eight ticks there are 18 cells. One ordinate hits a shortest cell for \(r=1/4\), and the other two tested rates yield zero hits. At each of 12, 16, 32 and 64 ticks all three rates yield zero hits. These measurements count only three-cycles using exactly the minimum number of returns. The program encloses each phase with 144-bit Arb arithmetic and compares its whole enclosure against rational interval endpoints. [Finite counts and checks](zero-minimal-cycles.py)
