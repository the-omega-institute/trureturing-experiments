# How many returns force a three-cycle calibration?

In the [native whole-record clock comparison](pathwise-clock.md), a successful match of the fine and paired records determines one permutation of the three axis labels. It can exchange two labels or cyclically permute all three. Let \(T_m\) and \(C_m\) be the respective unconditional probabilities of these two successful events for a record of length \(m\ge 4\), with independent return decisions of probability \(0<r<1\). Fix any ordered initial pair of distinct axes. The probabilities of the two classes are independent of that choice.

Write \(d\) for the least nonnegative integer such that \(4\cdot 2^d>m\), and put \(N=\lceil(4\cdot 2^d-m)/3\rceil\). The fewest native returns that can realize a three-cycle is \(d+1\). Exactly \(N\) decision words attain this minimum. Thus, for fixed \(m\) and \(r\downarrow0\),
\[
C_m=N r^{d+1}+O_m(r^{d+2}).
\]
The probability of a particular three-cycle under a uniformly random ordered initial pair is \(C_m/2\) by conjugation. At \(m=64\) the minimum is six returns and 22 words attain it.

## The forced path and its multiplicity

Use the [native decision equations](clock-survival-rate.md). Write \(X_3,\ldots,X_{2m}\) for the return decisions. Success excludes two ones in each block \((X_{2j-1},X_{2j})\), \(2\le j\le m\), and requires \(X_6=0\) and \(X_j=X_{2j-3}\mathbin{\rm xor}X_{2j}\) for \(4\le j\le m\). A three-cycle has \(X_4=1\). Descend from index 4. At each index \(j\le m\) carrying a one, exactly one of its children \(2j-3,2j\) carries a one. This yields a unique path ending at the first index exceeding \(m\).

After \(k\) steps the possible indices in the infinite tree are \(4\cdot 2^k-3s\) for \(0\le s<2^k\), each once. This follows by writing the succession of left and right choices as binary digits of \(s\). No path ends before depth \(d\). At that depth exactly \(N\) indices exceed \(m\). Setting ones only along any of these paths gives a legal decision word. All parity constraints then hold, including those in the separate tree rooted at 6. Any two consecutive indices on a path differ by at least two except for the edge \(4\to5\), whose indices belong to different forbidden blocks. The two free end decisions can both be zero. Conversely, a successful word with just \(d+1\) returns has used all of them on its forced path. Each such word has probability \(r^{d+1}(1-r)^{2m-3-d}\), proving the expansion.

## Odds at fixed return rate

Write \(x=r/(1-r)\) and let \(L_k\) count the stopping leaves of the tree rooted at 4 at depth \(k\). Then
\[
 \frac{C_m}{T_m}\le \sum_{k\ge d} L_k x^{k+1}.
\]
Indeed, erase every one on the distinguished path of a three-cycle word. At each internal path vertex this switches both the parent parity and one child, preserving the constraint. Erasure can only remove forbidden pairs. The resulting word has \(X_4=0\) and is a transposition success. Its probability multiplied by \(x^{k+1}\) is the original word's probability. The erased word and the stopping leaf recover the original word uniquely. Summing over all transposition successes gives the bound. If \(0<x\le 1/2\), the complete binary stopping tree satisfies \(\sum_k L_k 2^{-k}=1\), so
\[
 C_m/T_m\le x(2x)^d.
\]
In particular, for any **fixed** \(0<r<1/3\), the conditional probability of a three-cycle among all successful calibrations tends to zero as the record grows. For \(r=1/8\) and \(m=64\), the finite tree bound uses 22 leaves at depth 5 and 20 at depth 6. [Enumeration and rational odds bounds](three-cycle-depth.py)
