# Can changing the starting ray align the fine and paired clocks?

Let \(A_1,A_2,\ldots\) be the native coordinate axes along a trajectory; successive axes differ. The fine increments are \(A_j\). The paired increments are \(C_j=A_{2j-1}\oplus A_{2j}\). Here the four rays of the coordinate units \(1,i,j,k\) form the Klein four-group and \(\oplus\) denotes its operation. Fix any nonzero integer quaternion \(q\) as the fine probe. Permit the paired clock one choice of nonzero integer probe \(q'\) for the entire record, with the axes named in the same frame.

Two lists of coordinate units \(U_j,V_j\), including the real unit, obey \([U_jq]=[V_jq']\) at every position for some such \(q'\) exactly when \(U_j\oplus V_j\) is constant. For each position, left multiplication by the inverse of \(V_j\) forces the ray of \(q'\) to be \([(V_j^{-1}U_j)q]\). This operation preserves signed rational proportionality. Distinct coordinate units applied to the same nonzero quaternion have orthogonal, nonzero outputs: right multiplication scales their dot products by \(q\cdot q\). Such outputs represent distinct rays. Conversely an integer unit representing the constant group difference gives a valid integer probe. [Strict orthogonality and ray criteria](strict-clock-ray-readout.md)

Write the first pair as \(a,b\), and its missing axis as \(c\). The first increment comparison forces the group difference \(a\oplus c=b\). At the second increment the fine label is \(b\), so equality would require \(C_2=0\), the real-unit ray. A product of two successive distinct native axes always has an imaginary coordinate ray. Thus a probe change **always** aligns one increment, and **never** aligns two. A permutation of the three named axes is a different permitted operation in the [whole-record calibration](pathwise-clock.md).

## Sampling cumulative endpoints

Let \(P_j=A_1\oplus\cdots\oplus A_j\). Compare \([P_jq]\) and \([P_{2j}q']\) for \(1\le j\le m\), omitting time zero. The first observation again forces the shift \(b\). The shift stays constant exactly when \(C_j=A_j\) for every \(2\le j\le m\), by differencing consecutive endpoint differences. Including time zero would force equal starting rays and the first observed endpoints would already differ.

For this endpoint comparison the minimum number of native returns among the \(2m-2\) decisions is the number of indices \(s\ge0\) satisfying \(3\cdot2^s\le m\). To see necessity, take \(t=3\cdot2^s\le m\) and consider the \(t\) decision indices \(t+1,\ldots,2t\). In the absence of a return in this interval, the axes from \(t-1\) through \(2t\) follow one three-cycle in a fixed direction. For the two ticks \(j=t-1,t\), the fine labels advance in that direction. The missing axis of a pair of successive labels advances two positions per coarse tick, hence in the opposite direction. They cannot agree at both ticks. These decision intervals are disjoint.

For attainment choose the first four axes \(a,b,c,a\), truncating at \(2m\) as necessary. At every \(j\ge3\) append
\[
 (A_{2j-1},A_{2j})=(A_{j-1},\ A_{j-1}\oplus A_j).
\]
The missing label equals \(A_j\); adjacent axes within and between these pairs are distinct. At the join of the prefix to the first new pair the labels are \(a,b\). Identify the three axes cyclically with residues modulo three and choose the direction so that \(a,b,c\) increase. Let \(e_n=A_n-A_{n-1}\) in this cyclic ordering. We have \(e_2=\cdots=e_5=+1\), where \(A_5=b\). The construction gives \(e_{2j}=e_{2j+1}=-e_j\) for \(j\ge3\). Direction changes are exactly the return decisions. The first change is at 6; all subsequent changes are precisely the doubles of previous changes. Thus the construction returns exactly at \(6,12,24,\ldots\), attaining the lower bound for every truncation.

If the return decisions are independent with probability \(0<r<1\), let \(K\) be the minimum count above and \(E_m\) the probability of successful endpoint alignment after choosing the second seed. The constructed decision word gives the lower bound and the disjoint necessary intervals give the upper bound
\[
 r^K(1-r)^{2m-2-K}\le E_m\le
 \prod_{3\cdot2^s\le m}\left(1-(1-r)^{3\cdot2^s}\right).
\]
For \(m=1,2,3\) the exact probabilities are \(1,1-r,r(1-r)^2\). For the second tick the last decision of the first block must be a continuation. At the third tick the desired label is the first axis of the preceding pair. The next block must continue and then return to give that label. At \(r=1/4\), the values for four and six ticks are \(27/256\) and \(2673/131072\). [Complete native enumeration and sparse word](seed-clock-alignment.py)
