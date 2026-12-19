# Two 48-phase layouts with a strict lower bound

Use the centered common-affine radiation model with radius \(64\), anchor charge \(1\), affine ratio \(3/2\) and winding \(7\). Every nonnegative normalized reweighting of either fixed phase layout below has higher worst-case first-harmonic loss than the exact uniform 60-phase rule, at both squared caps. Weights may vanish. [Uniform 60-phase reference](../uniform60/README.md) · [Sampled winding model](../oblique-sampled-winding.md)

| Phase turns | Cuts | Outward lower bound |
| --- | --- | --- |
| \(j/48\) for \(0\le j<48\) | 47 | \(0.455885165270\) |
| \((40k+s)/240\) for \(0\le k<6\), \(s\in\{0,4,8,12,25,28,32,36\}\) | 45 | \(0.452553726161\) |

The uniform rule has upper bound \(0.409267661314\) at cap \(4095\) and \(0.409267708890\) at cap \(4096\). The exact column minima of the two dual certificates occur at turns \(200/240\) and \(236/240\), respectively. The minimax problem with freely chosen positions remains open.

## Proof and replay

For a turn \(t\) at charge \(p(t)=\Theta_{64}^{-1}(2\pi(7+t))\), let \(B_M(t)\) be the demodulated centered charge derivative over membership \(M\), with the row-1 target subtracted if row 1 belongs to \(M\). Here \(h=|n_1|\). Each membership chooses either all or none of each of the complete signed rows \(h=1,2\). It may choose each signed mode with \(h\ge3\) independently. The same membership is used at every phase.

For each cut \(i\), choose an admissible membership \(M_i\), a rational vector \(d_i\) of norm at most one, and a rational mixture mass \(\lambda_i>0\). The masses sum to one. If \(a_{ij}\) is an outward lower bound on \(d_i\cdot B_{M_i}(t_j)\), then for any allowed weights \(w_j\),
\[
\max_M \left|\sum_j w_j B_M(t_j)\right|
\ \ge\ \sum_i\lambda_i\sum_j w_j a_{ij}
\ \ge\ \min_j\sum_i\lambda_i a_{ij}.
\]
The first inequality uses the norm bound on each direction. The second uses nonnegative weights summing to one.

The witness memberships use the strict cap \(4095\). Each high group \((h,s)\), with \(s=n_2^2+n_3^2\), contains all modes with the same oscillator readout and can be taken whole or omitted in a witness. Every strict-cap witness is also legal at cap \(4096\). Its only additional participating group is \((64,0)\), since dividing \(n_1^2+n_2^2+n_3^2=4^6\) six times by four reduces the integer shell to unit vectors.

The two compressed inputs record the 92 cuts. Their little-bit-order membership masks begin with the two complete rows, then list high groups in increasing \((h,s)\) order. The first two scalar coordinates are aggregated using all signed modes in their respective rows. Every high group has multiplicity \(2\#\{(n_2,n_3):n_2^2+n_3^2=s\}\). The direction numerators have denominator \(10^6\), and the mixture numerators have denominator \(10^9\).

The replay regenerates the 84 distinct turns with the [same Arb input and oscillator](../uniform60/README.md) used for the 60-phase enclosure. The compiled solver works on one turn at a time, and each worker projects its outward oscillator boxes onto the needed cuts before discarding the temporary files. The replay rounds scalar boxes outward on the \(2^{-60}\) lattice, floors each cut payoff on the \(10^{-12}\) lattice, and sums the mixture in exact rational arithmetic. Finally it compares the squares of the positive column minima with the stored rational uniform-rule upper squares at both caps.

Use the arithmetic environment documented for the 60-phase reference. From this directory, run the replay with a fresh work directory.

    python3 -B replay.py /tmp/fixed48-replay --workers 8

The column output is [results.json](results.json).
