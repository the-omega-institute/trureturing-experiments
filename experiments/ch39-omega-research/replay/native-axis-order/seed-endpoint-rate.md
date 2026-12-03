# Cumulative clock agreement after one change of probe

Consider the [two native clocks with one choice of starting ray](seed-clock-alignment.md). The first recording occurs at tick one. Let \(E_m\) be the probability that all \(m\) cumulative endpoints match, for any fixed nonzero fine probe, after choosing one nonzero paired probe for that trajectory. Under the uniform-phase model, the native return decisions \(X_3,\ldots,X_{2m}\) are independent with probability \(0<r<1\). One may fix the initial ordered pair of distinct axes. The calculation below concerns this probability law. The [strict replay](strict-seed-clock.md) verifies the first two endpoint comparisons for signed rational ray equivalence.

For \(m\ge3\), write \(d\) for the least nonnegative integer with \(6\cdot2^d>m\). Set \(N=\lceil(6\cdot2^d-m)/3\rceil\), \(x=r/(1-r)\), and
\[
 F_m(x)=N x^{d+1}+2(2^d-N)x^{d+2}.
\]
If \(r\to0\) and \(mr^2\to0\), then
\[
 E_m=(1-r)^{2m-2}F_m(x)\bigl(1+O(r+mr^2)\bigr).
\]
The error is relative, with a uniform constant. In particular, for \(mr\to\lambda\in(0,\infty)\), the probability is asymptotic to \(e^{-2\lambda}F_m(x)\). Along \(m=6\cdot 2^d-1\), there is one shortest path and the ratio of the second term in \(F_m\) to the first tends to \(\lambda/3\). At \(m=64\), the two terms are \(11x^5+10x^6\).

## The required root and its stopping leaves

Put \(A_j\) for the fine axis at tick \(j\) and \(C_j=A_{2j-1}\oplus A_{2j}\), with \(\oplus\) the projective coordinate-unit product. The [probe criterion](seed-clock-alignment.md) reduces the event to \(C_j=A_j\) for \(2\le j\le m\). The [native four-case table](clock-survival-rate.md) determines the complete constraints. First, \(C_2=A_2\) requires \(X_4=0\). In the next block, the missing axis must be the first member \(A_3\) of the preceding pair. This requires \((X_5,X_6)=(0,1)\). Thereafter the two words starting at tick two agree exactly when the coarse word has distinct consecutive axes and the fine and coarse return bits agree at each tick from four on. Equivalently, the roots are \(X_4=0,X_6=1\), no block \((X_{2j-1},X_{2j})\), \(2\le j\le m\), contains two ones, and
\[
 X_j=X_{2j-3}\mathbin{\mathrm{xor}}X_{2j}\qquad(4\le j\le m).
\]
The block rule with \(X_6=1\) forces \(X_5=0\).

Follow the one at index 6. An occupied internal index \(j\le m\) has exactly one occupied child among \(2j-3,2j\). Stop on the first index greater than \(m\). On the infinite binary tree the indices at depth \(k\) are \(6\cdot 2^k-3s\), with each \(0\le s<2^k\) occurring once, by binary expansion. No path has stopped before depth \(d\). At depth \(d\), exactly \(N\) indices exceed \(m\). Every remaining child at depth \(d+1\) exceeds \(m\), since even the minimum index at that depth is \(6\cdot2^d+3\). Each path can occur by itself with the other decisions zero. Consecutive path indices differ by at least three, so they never fill a forbidden block. The minimum return count is \(d+1\), attained by exactly \(N\) words.

## Recovering the probability from the path

Let \(T_m\) be the probability of the [transposition calibration for the whole increment record](clock-survival-rate.md) under the same native law. Erasing the distinguished path changes \(X_6\) to zero. It preserves the parity equations by toggling an occupied parent and its unique occupied child at each internal path vertex. It leaves the other root zero and preserves all block exclusions. These are precisely the requirements for a transposition success after erasure, including the unrestricted exterior decisions wherever their own blocks allow them. Given the path and the erased word, the original word is unique. The ratio of their probabilities is \(x^{k+1}\) for a path ending at depth \(k\). Summing over all possible paths and using the words consisting only of one such path gives
\[
 (1-r)^{2m-2} F_m(x)\ \le\ E_m\ \le\ T_m F_m(x).
\]
For \(m\ge4\), the [uniform transposition estimate](clock-survival-rate.md) gives \(\log(T_m/(1-r)^{2m-2})=O(r+mr^2)\) for small \(r\). At \(m=3\) the first two coarse constraints give \(E_3=r(1-r)^2\) directly. At \(m=1,2\) the probabilities are \(1,1-r\), respectively. These calculations give the stated asymptotic over the full range \(m\ge3\). [Exact word and stopping-tree checks](seed-endpoint-rate.py)
