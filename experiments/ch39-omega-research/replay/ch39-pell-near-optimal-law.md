# From the original Pell pair-score deficit to the observable law

Use the signed Pell panel of [Experiments #3764](ch39-pell-parity-frontier.md) for [Book #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453). The original paired-sign win-weight deficit bounds the distance to a law with separate local responses and conjunctive flags at the same pooled yield. The linear coefficients for this distance and for the two bad-record masses are optimal uniformly over yields. The parity comparison has a certified coefficient of \(2/3\). At half yield and perfect parity the maximum original score is \((3+\sqrt5)/8\).

## Model and normalization

The referee draws one of the sixteen trusted signed probes uniformly and keeps its label private. One upstream POVM runs before the fresh independent uniform settings \(c=(x,y)\) are drawn. Its shared classical record is the terminals' sole preparation-dependent information. A communicating response can use the record and both settings. A local response uses only the record, presampled randomness and its own setting at each wing, and accepts when both flags allow it.

Refine the upstream measurement by conditioning on a presampled deterministic report table \(\omega\). Each context has either one global rejection or an accepted pair in \(\{-1,0,+1\}^2\). A zero is a wing erasure. It counts in acceptance and misses both scores. The refined effects satisfy \(T_\omega\succeq0\) and \(\sum_\omega T_\omega=I\). Set \(p_\omega=\operatorname{tr}(T_\omega)/4\), let \(k_\omega\) count all accepts, and let \(L_\omega\) sum the matching rank-one probe projectors for the accepted binary reports. Then
\[
h=\tfrac14\sum_\omega p_\omega k_\omega,\qquad
w_0=\tfrac1{16}\sum_\omega\operatorname{tr}(T_\omega L_\omega).
\]
These are probabilities conditional on selecting the original matched row. The joint match-and-accept probability on the full grid is \(h/4\). Each context's selected ensemble has mean \(I/4\), so \(h\) also equals the pooled yield on the parity-selected rows and the full grid. The original score is \(S_0=w_0/h\) at \(h>0\).

Write \(r=1/\sqrt2\) and let \(g\) interpolate the original frontier knots \((0,0),(1,1),(2,1+r),(4,(1+r)^2)\). In particular \(g(3)=(5+6r)/4\). The deficit and operator gaps are
\[
\delta=\frac{g(4h)}4-w_0,\qquad G_\omega=g(k_\omega)I-L_\omega,\qquad
4\delta=g(4h)-\sum_\omega p_\omega g(k_\omega)
              +\sum_\omega\tfrac14\operatorname{tr}(T_\omega G_\omega).
\]
The first two terms on the right form the nonnegative Jensen slack. Every \(G_\omega\) is positive semidefinite. [Original score frontier](ch39-pell-upstream-retention.md)

## Record masses and law repair

Call a table bad if its accepted mask fails to be a rectangle or if its reports disagree on a shared wing setting among the accepted contexts. Put \(\beta=(3\sqrt2-\sqrt{17})/4\). The smallest binary bad-table gaps at counts two, three and four are
\[
r-\tfrac12,\qquad \beta,\qquad
\tfrac{1+3r-\sqrt{7/2+4r}}{2}.
\]
At count two a bad edge has orthogonal projectors, while opposite contexts have absolute overlap \(1/2\). At count three, the absolute Gram comparison has edge entries \(r,r\) and opposite entry \(1/2\). Its largest eigenvalue is \((5+\sqrt{17})/4\). At count four at least one edge overlap vanishes. Order its endpoints first and the other two in the corresponding order. The comparison Gram matrix is
\[
\begin{pmatrix}
1&0&r&1/2\\
0&1&1/2&r\\
r&1/2&1&r\\
1/2&r&r&1
\end{pmatrix}.
\]
Its positive top eigenvector is invariant under the simultaneous swap of the two first and the two last coordinates. The resulting two-dimensional matrix has rows \((1,r+1/2)\) and \((r+1/2,1+r)\), giving the claimed gap. Constant \(++\) attains the count-two and count-three comparison on opposite and three-context masks, respectively. Flipping Alice's sign at \(ZX\) in the constant four-context table attains the count-four comparison spectrum. With an accepted erasure the gap is at least \(g(k)-g(k-1)\) by deleting erasures from the win operator.

On all bad tables \(G_\omega\succeq\beta I\) and \(G_\omega\succeq k_\omega\beta I/3\). The replay certifies a stronger generic gap floor of \(1/5,1/4,1/4\) at counts two, three and four, respectively, outside the consistent binary three-context tables. Those exceptional tables have gap \(\beta\). Consequently
\[
p_{\rm bad}\le\min(1,4\delta/\beta),\qquad
q_{\rm bad}\le\min(1,3\delta/(h\beta))\quad(h>0).
\]
Here \(p_{\rm bad}\) sums \(p_\omega\) over bad tables, and \(q_{\rm bad}\) sums \(k_\omega p_\omega/(4h)\) over bad tables. Both masses depend on the refinement. For example, assigning \(I/4\) to each of the four three-context masks with constant \(++\) reports gives all-bad records. Its observable law is also realized by accepting all contexts with probability \(3/4\) and otherwise rejecting.

For an observable comparison, keep every local table. For a consistent binary three-context table, use equal probabilities for a completion to the full rectangle and a restriction to a contained edge. The expected retained count remains three. The summed expected full report mismatch cost is one and the summed accepted half-\(L^1\) cost is \(1/2\). For other bad tables choose an all-or-none local response with mean count \(k_\omega\). The two costs are at most four and \(k_\omega\), respectively. The generic gap floors and \(0<\beta<3/100\) absorb these costs with coefficients \(1/\beta\) and \(1/(2\beta)\) per unit operator gap.

Each context has uniform weight \(1/4\), and each context's probe average gives record \(\omega\) weight \(p_\omega\). Convexity therefore bounds the costs of the repaired law by the corresponding trace gaps after dividing by four. The repair preserves pooled yield because it preserves expected kept count on every record. With one global rejection symbol the resulting bounds are

| Distance to local laws at the same \(h\) | Upper bound |
| --- | --- |
| Average report TV over the probe and context labels | \(\min(1,\delta/\beta)\) |
| Half-\(L^1\) of the accepted subprobabilities with those labels | \(\delta/(2\beta)\) |
| TV of the pooled accepted laws with those labels, \(h>0\) | \(\min(1,\delta/(2h\beta))\) |

The third row divides the second by the common total mass \(h\). At \(h=0\) the observable report law is all reject and the accepted conditional law is undefined. The bounds cover the original matched rows, the parity-selected rows, and the full uniform probe/context grid. They use pooled acceptance and a single global rejection outcome.

## Sharpness at pooled yield \(3/4\)

Fix the mask \(ZZ,ZX,XZ\). The normalized rank-one top projector of \(L_\omega\) for each of the sixteen consistent binary sign tables, divided by four, gives an upstream effect. The projectors sum to \(4I\) by independent Pauli conjugation on both wings. Every record keeps the mask. Thus \(h=3/4\), \(p_{\rm bad}=q_{\rm bad}=1\) and \(\delta=\beta/4\). A local frontier model at the same yield mixes a sharp-edge control on \(ZZ,ZX\) and the full-grid control in equal proportions. These controls attain \(g(2)\) and \(g(4)\), and \(g(3)\) is their average.

Mix the fixed-mask model with the local model using fixed-mask weight \(t\in[0,1]\). Then \(\delta=t\beta/4\) and both bad masses equal \(t\). The sum of the three kept context acceptance rates minus the missing context rate equals \(2+t\). Every conjunctive-local table has contrast at most two, so every conjunctive-local law has that bound. Testing context acceptance indicators bounds the contrast difference by four times average full TV. Testing the signed context weights on the accepted subprobabilities bounds it by eight times accepted half-\(L^1\). These lower bounds meet the repair bounds, giving distances \(t/4,t/8,t/6\), respectively. This shows coefficient optimality at arbitrarily small positive deficit. The construction uses pooled yield with unequal context acceptance effects.

The same fixed-mask model belongs to the model with independent local reports and a central acceptance gate. For a general table in that model's approximation problem, preserve the original mask and the reports on the larger set of opposite kept contexts. Those two contexts share neither wing setting, so extend their reports to a local pair of wing tables. A consistent three-context table needs no report changes. The other bad tables need at most one, one or two changes at counts two, three and four. The generic gap floors then give both full average TV and accepted half-\(L^1\) bounds of \(8\delta\), with each acceptance effect \(H_c\) preserved. At \(h=1\) all positive-weight tables have full masks, so this bound also applies with conjunctive flags.

## Parity comparisons

Let \(L^*_\omega\) sum the #3764 parity projectors of the accepted binary reports. Its weight \(w_*=hS_*\) is computed on the parity-selected rows. Put \(d=(1+2r)/3\). The exact table certificate gives
\[
L^*_\omega\preceq [1+(k_\omega-1)d]I+\tfrac23G_\omega.
\]
Averaging this bound and using the communicating frontier \(w_{\rm comm}^*(h)\) and the local frontier \(w_{\rm loc}^*(h)\) from #3764 gives
\[
w_*\le \min\{w_{\rm comm}^*(h),\,w_{\rm loc}^*(h)+\tfrac23\delta\}.
\]
For \(h\le1/4\) both frontiers are \(h\), which supplies the cap when the local affine support exceeds \(h\). At positive yield one may divide by \(h\) to compare scores. The certificate establishes validity of \(2/3\).

At \(h=1/2\) and \(S_*=1\), each positive effect must lie in all its accepted parity ranges. Opposite parity signs within one class have disjoint ranges, and the two parity axes anticommute, so a record can keep at most two contexts. Erasures miss, and the required mean kept count is two. Each positive effect therefore keeps exactly two opposite binary contexts with common parity. On their common rank-two range \(P\), the compression \(B=P L_\omega P\) has eigenvalues \((3\pm\sqrt5)/4\). The sixteen top projectors
\[
P/2+(2/\sqrt5)(B-3P/4)
\]
sum to \(4I\). The \(P\) terms before the factor \(1/2\) sum to \(8I\), and the centered terms cancel. After dividing each projector by four the resulting POVM attains \(S_0=(3+\sqrt5)/8\), equivalently \(\delta=(1+2\sqrt2-\sqrt5)/16\).

Under the additional scalar-success requirement \(H_c=I/2\) at that endpoint, the maximum \(S_0\) is \(5/8\). On an opposite mask let \(D\) be its selected parity axis, \(K\) the signed product axis of the nonmatching context, and \(J\) the matching rank-one win projector. Then \(B=J+(P+KDP)/4\), with \(J\preceq P\) and \(\operatorname{tr}(KD)=0\). The effects in each mask sum to \(I/2\), and each effect is supported on its own \(P\), so the \(KD\) term cancels after summing within the mask. The resulting bound is attained by sampling the mask fairly, measuring its matched sharp axes upstream, and using the same sign pair at both opposite contexts. The fair-sign half-yield control from #3764 gives \(S_0=3/8\).

## Exact replay

Use the repository-relative replay command from the repository root.

```
python3 -IBS experiments/ch39-omega-research/replay/ch39-pell-near-optimal-law.py
```

The replay uses the landed #3764 merge `271ac2f0724154c41ac753ef5bba1dc5d2126c2a` and checks the SHA-256 of its sibling parity replay. That sibling checks its upstream-retention and two-region inputs. All arithmetic uses the existing exact rational and \(\mathbb Q(\sqrt2)\) operations, with the extra spectral radicals certified by matrix identities. The replay covers 10,000 response tables and 1,125 distinct operator cases, including erasures, plus the table repairs, Gram extremizers and both endpoint constructions. [Replay source](ch39-pell-near-optimal-law.py)
