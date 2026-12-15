# Shortest native Pell phase bands for Books #8453

R638's two dyadic minima and its C38/C39 loss-length obstruction hold in the pinned model. The all-word count inequalities below give three additional exact dyadic minima and extend the finer dyadic band. They also give a sharp asymptotic length law for phase tolerances down to \(20\eta^3\). The C38 and C39 loss windows require finer phase control, and their exact shortest lengths remain open. [Independent replay](replay/stdout) · [R638 proof and replay inputs](inputs/r638/pell-native-shortest/REVIEW.md)

## Shared retention and chronological rows

The model uses the seed \(ww^\mathsf T/10\), \(w=(2,1,1,-2)^\mathsf T\), reader \(B=ZZ+ZX+XZ-XX\), and the 64 addresses at trureturing commit \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\). Each chronological address applies its gate, dephases in the coordinate frame at the same retention \(1-\eta\), then squares and trace-normalizes. For the address sequence \(g_1,\ldots,g_i\), the cumulative product is \(P_i=G_{g_i}\cdots G_{g_1}\). Its row is the frame carried to the coordinate frame by \(P_i\). Pullback of the physical operation by \(P_i\) gives pinching in that row and a normalized square on the previous pulled-back state. The Lean product takes a list in the written order \([g_i,\ldots,g_1]\). [Pinned source from the model commit](inputs/pinned-model.lean)

The replay compared exact matrices for ten path/defect combinations against the row recurrence, with the same defect at every step. The addresses \((11,16,1,26,8)\) give chronological rows \(20102\), and traversing the reversed addresses gives \(21202\). Prefix-wise comparisons verify the gate-order convention before the reader check. At a \(+B\) endpoint the direct score is \(2(U+V)>0\) in the unit-trace chart below, so the signed and absolute losses agree there. [Matrix comparisons](audit.py) · [Chronological rows](replay/stdout)

## Signed phase estimate

Let \(H=\log(4/3)\), \(\ell=\log((1-\eta/2)/(1-\eta))\), and \(\Delta=2\ell+\log(1-\eta)=\log(1+\eta^2/[4(1-\eta)])\). In the unit-trace chart \(p=1-q\) and \(q\) are the plus and minus block traces, \(b\) is the smaller plus eigenvalue, \(U,V\) are the plus coordinates, and \(T\) is the minus imbalance. The seed has \((U,V,T)=(4/5,3/5,0)\). With \(y=\log(V/U)\) and \(t=T/V\), let \(e=+1,-1\) on side rows 0 and 1. Write \(e=0\) on a center and at the seed for lag accounting.

The spectral mass bound \(b+q\le2\eta^2\) follows by induction for \(0<\eta\le1/100\). If it holds at the inlet, pinching dominates \(1-\eta\) times the state in positive semidefinite order. Thus the largest plus eigenvalue is at least \((1-\eta)(1-2\eta^2)>1/2\), and the other pinched eigenvalues have total at most \(\eta+2\eta^2\). The ratio of the square of that total to the square of the largest eigenvalue is below \(2\eta^2\) on the stated interval. Positivity preserves \(U>0\), \(V>|T|\). The bound holds for every prefix. [Upstream invariant](inputs/r638/pell-native-shortest/inputs/R620-invariants.md)

Write \(\kappa=\eta/(2-\eta)\). A side adds \(\ell+\log(1+e\kappa t)\) to \(y\) and sends \(t\) to
\[
 \frac{q_{\rm pin}}{1-q_{\rm pin}}\frac{t+e\kappa}{1+e\kappa t},
 \qquad q_{\rm pin}=\eta/2+(1-\eta)q .
\]
A center adds \(\log(1-\eta)\) to \(y\) and sends \(t\) to \(qt/(1-q)\). These formulas follow because the normalized square multiplies pinched \(U,V\) by the same factor and multiplies \(T\) by \(q_{\rm pin}/(1-q_{\rm pin})\) times that factor, with \(q_{\rm pin}=q\) on a center.

Under \(|t|\le\eta^2\), the two factors in the side update are bounded in modulus by \(0.53\eta\) and \(0.52\eta\). Their deviations from \(\eta/2\) and \(e\eta/2\) are at most \(3\eta^2\) and \(2\eta^2\). The center update has modulus at most \(3\eta^4\). The seed therefore gives \(|t_i|\le\eta^2\) and \(|t_i-e_i\eta^2/4|\le3\eta^3\) at all cuts. Use \(a=1/100\), \(h=(2-a)^{-1}\), and \(|\log(1+x)-x|\le |x|^2/[2(1-|x|)]\). The per-side error in replacing the log correction by \(e_{i-1}e_i\eta^3/8\) is bounded in units of \(\eta^4\) by
\[
 3h+\frac h8+\frac{h^2 a^2}{2(1-ha^3)}<\frac85.
\]
Here the middle term comes from \(\kappa-\eta/2=\eta^2/[2(2-\eta)]\). The center contribution is exact. Thus for length \(n\), \(m\) centers, \(s=n-m\) sides and \(k=n-3m\), we have
\[
 y=-H+k\ell+m\Delta+\frac{\eta^3}{8}J+E,\qquad
 J=\sum_{i=1}^n e_{i-1}e_i,\qquad
 |J|\le s,\quad |E|\le\tfrac85 s\eta^4 .
 \tag{1}
\]
The rational constants and the per-row corrections on the exact matrix probes are checked in the replay. [R638 signed estimate](inputs/r638/pell-native-shortest/REVIEW.md) · [Replay source](audit.py)

## General finite lower bound

For any phase center \(Y\), closed tolerance \(\tau\ge0\) and integer length cap \(N\), set
\[
 \mu=\frac{\eta^3}{8}+\frac85\eta^4.
\]
Every native word with \(n\le N\) and \(|y-Y|\le\tau\) has integer \(k,m\) satisfying
\[
 \max\!\left(-2N,\left\lceil\frac{H+Y-\tau-N(\Delta+\mu)}{\ell}\right\rceil\right)
 \ \le k\le\
 \min\!\left(N,\left\lfloor\frac{H+Y+\tau+N\mu}{\ell}\right\rfloor\right)
\]
and, for each such \(k\),
\[
 \begin{split}
 m&\ \ge\
 \max\!\left(0,\left\lceil-\frac{k}{2}\right\rceil,
 \left\lceil\frac{H+Y-\tau-k(\ell+\mu)}{\Delta+2\mu}\right\rceil\right),\\
 m&\ \le\
 \min\!\left(\left\lfloor\frac{N-k}{3}\right\rfloor,
 \left\lfloor\frac{H+Y+\tau-k(\ell-\mu)}{\Delta-2\mu}\right\rfloor\right).
 \end{split}
 \tag{2}
\]
In fact (1) gives \(|H+Y-k\ell-m\Delta|\le\tau+s\mu\), and \(s=k+2m\), \(0\le m,s\le N\). Both denominators are positive because \(\Delta'=\eta\ell'\ge\eta/2\) and \(2\mu<\eta^2/4\). Thus a cap with no integer pair in (2) is rigorously excluded, inclusive of the phase-band endpoints, for all native words and reader signs. Any compatible-reader or suffix requirement only restricts membership further. The relaxation applies at count resets and also at negative \(k\). For \(N=O(\eta^{-1})\) and \(\tau=O(\eta^2)\) the number of \(k\) values to check is bounded. The replay uses outward rational logarithm bounds and outward rounding of the integer ranges. Existence at any surviving count is a separate condition.

For a sufficient native certificate use \(A=(0,10)\), \(F=(1,26)\), and \(C_b=[11]A^{(b-1)/2}[16]\) for positive odd \(b\). The first two return to identity with rows \(00\), \(10\). The third returns to identity with rows \(2^b0\), since the middle \(A\) returns to the product of the initial gate 11 with rows \(22\). Use \(W=[0]^3[8]^r[1,37]\), with \(r=34\) for odd total length and \(r=35\) for even. Both attachments have one center, terminal reader \(+B\), and simultaneously winning C38 and C39 suffixes of lengths 37 and 38. The replay checks both suffixes directly against their winning arrays.

For prescribed counts with \(m\ge1\), put \(m-1\) centers in up to two odd clusters. Each cluster has even length, and the remaining side count is even by choice of \(W\). When nonnegative, fill it with \(A^{h-j}F^j\) for \(0\le j\le h\), where \(h\) is half the remaining side count. Each pair starting with row 0 on its left contributes \(+2\) or \(-2\) to \(J\), and ends in row 0. The formal sequence of lags \(J_j=2h-4j+J_W\) uses row 0 at the left of \(W\), with \(J_W\) the resulting attachment lag. When there are zero center clusters and at least one pair, the first pair starts at the seed and changes this expression by at most one. The first and last leading phases from (1) enclose a grid of spacing \(\eta^3/2\), with endpoints
\[
 -H+k\ell+m\Delta\ \pm\ s\eta^3/8+O(\eta^3)
 \quad\text{as long as the side count tends to infinity.}
\]
For a target inside the formal grid interval, rounding to the closest grid point gives actual error at most \(\eta^3/4+\eta^3/8+(8/5)s\eta^4\); the middle term can be dropped if a cluster precedes the pairs. For a target outside the interval, the nearer endpoint achieves its distance to that interval to within \(\eta^3/8+(8/5)s\eta^4\). [Native lifts and constants](replay/stdout)

## Exact dyadic bands

At \(\eta=2^{-30}\) the replay uses (2) to exclude every length strictly below each entry on its whole band. The matching compressed words share both winning suffixes and \(+B\). The exact relaxation at the upper tolerance leaves a single count pair at the stated length. The five closed intervals below use units of \(\eta^2\) for \(\tau\).

| \(\tau/\eta^2\) | Shortest length |
| --- | ---: |
| \([0.9623527,1]\) | 6,940,592,347 |
| \([0.7123527,0.9623526]\) | 6,940,592,350 |
| \([0.4623527,0.7123526]\) | 6,940,592,353 |
| \([0.2123527,0.4623526]\) | 6,940,592,356 |
| \([8\eta,0.2123526]\) | 6,940,592,359 |

Relative to R638 this adds the three intermediate lengths and enlarges the certified interval for 6,940,592,359 in both directions. Monotonicity bounds the minimum in each \(10^{-7}\)-wide transition gap by its two adjacent table entries. The last witness uses the same switch count \(80{,}847{,}060\) as R638. Its sharper phase-error bound certifies the lower tolerance \(8\eta^3\). [Exact results and compressed words](replay/stdout) · [Byte-identical R638 rerun](r638-rerun/stdout)

## Sharp asymptotic phase length law

Let \(Y(\eta)=O(\eta^3)\) and \(\tau(\eta)/\eta^2\to\lambda\) with \(0\le\lambda<\infty\). Require \(\tau(\eta)\ge20\eta^3\) eventually. Put \(N(\eta)=\min\{n: |y-Y|\le\tau\}\), with either the all-word minimum or the minimum subject to \(+B\) and both winning suffixes. Then
\[
 \liminf_{\eta\downarrow0}\eta N=2H,\qquad
 \limsup_{\eta\downarrow0}\eta N
  =\max\{2H+6,\ 15/2-H-12\lambda\}.
 \tag{3}
\]
In particular the coarse band of R638 takes \(\lambda=1\). Phase bands with \(\lambda=0\) in this theorem attain exactly the obstruction constant for the narrower loss windows.

To prove this, write \(Q=\lfloor H/\ell\rfloor\), \(\theta=H/\ell-Q\), and \(X_j=(j+\theta)\ell/\Delta\). Uniformly for bounded \(j\), \(\eta Q=2H+O(\eta)\), \(\ell/\Delta=2/\eta-1/2+O(\eta)\), and \(\Delta/\eta^2=1/4+O(\eta)\), by Taylor expansion. For candidates with \(\eta n\le8\), (1) gives \(k\ell+m\Delta=H+O(\eta^2)\). Consequently \(\eta k=2H+O(\eta)\), and \(k=Q-j\) has bounded \(j\). Within that count layer, \(m=X_j+O(1)\), so
\[
 \eta s=2H+4(j+\theta)+O(\eta),\qquad
 |m-X_j|\le H+2(j+\theta)+4\lambda+o(1).
 \tag{4}
\]
The last inequality follows by dividing (1) by \(\Delta\). Also \(k\ge Q+1\) is excluded wherever \((1-\theta)/\eta\to\infty\), by \(m\Delta\ge0\) and \(k\ell-H\ge(1-\theta)\ell\). For any surviving \(k\le Q-1\),
\[
 \eta n\ge2H+6(1+\theta)+O(\eta).
 \tag{5}
\]
Words with \(\eta n>8\) exceed the length constants in (3).

For the upper bound put \(a=\max(0,(1/2-H-4\lambda)/2)\). For fixed sufficiently small \(\varepsilon>0\), choose \(j=0\) when \(\theta\ge a+\varepsilon\) and \(j=1\) otherwise. Take \(m\) to be the nearest integer to \(X_j\). Uniformly in these cells \(m\) is positive eventually and \(\eta n=2H+6(j+\theta)+O(\eta)<8\). The phase interval of the native grid has center \(-H+k\ell+m\Delta+O(\eta^3)\) and halfwidth \(s\eta^3/8+O(\eta^3)\). Its center differs from \(Y\) in units of \(\eta^2\) by at most \(1/8+O(\eta)\). Its halfwidth plus \(\tau\), in the same units, exceeds \(1/8\) by a fixed positive margin since \(H+2(j+\theta)+4\lambda>1/2\) with uniform strict margin. If \(Y\) lies in the grid interval, the nearest point is within \(20\eta^3\) by the error estimate above. Otherwise the margin absorbs endpoint errors of order \(\eta^3\). This proves the upper bound \(2H+6(1+a+\varepsilon)\) for the limsup, and \(\varepsilon\) can decrease to zero.

For the lower bound \(2H+6\) on the limsup, take \(Q=i^2,\ \theta=1-1/i\). The cell gap excludes \(k\ge Q+1\), and \(\eta n=2H+6(j+\theta)+O(\eta)\) for all bounded-length candidates with \(j\ge0\). For the other limsup term, the case \(a>0\) suffices. Fix \(0<\theta_0<a\). Within every large \(Q\) cell there is a half-integral \(X_0\) with \(\theta=\theta_0+O(1/Q)\). Indeed \(\ell/\Delta=(Q+\theta)/H+1+O(1/Q)\), and the continuous function \(X_0\) spans an interval of length tending to four between \(\theta_0-2H/Q\) and \(\theta_0+2H/Q\). Formula (4) for \(j=0\) would force \(|m-X_0|<1/2\). Thus \(k\le Q-1\) and (5) applies. Let \(\theta_0\) tend to \(a\). The lower bound for the liminf is immediate from \(\eta k=2H+O(\eta)\) and \(m\ge0\). Its upper bound follows by choosing \(X_0=1\) in each large cell by continuity, with \(\theta\to0\). The construction then uses \(m=1\), zero clusters and \(\eta n=2H+O(\eta)\). Its phase grid brackets \(Y\) because the nominal phase is zero, and the grid error bound is below \(20\eta^3\).

## Physical loss and evidence disposition

Let \(N_d\) minimize the length under \(|D-P_d|\le M\eta^{d+1}\) for \(d=38,39\) and either physical loss. For fixed sufficiently large \(M\), the archived localization gives \(y=Y+O(\eta^{(d+1)/2})\) with \(Y=Y_{19}\) or \(Y_{20}\), each \(O(\eta^3)\). The proof of the lower bound in (3) uses (1) and half-integrality and applies to every such word. The exact-matching subsequences in the lower proofs and the uniform \(Q-4\) schedules in the upper proofs give
\[
 \liminf_{\eta\downarrow0}\eta N_d=2H,\qquad
 15/2-H\ \le\ \limsup_{\eta\downarrow0}\eta N_d\ \le\ 30+2H .
\]
These are eventual small-defect statements. The positive-reader phase-grid construction here reaches \(O(\eta^3)\) error. Coverage at the first viable counts to precision \(O(\eta^{(d+1)/2})\) with a winning suffix remains open. The exact dyadic loss minimum and the global fixed-retention crossing remain open. [C38 lower](inputs/r638/pell-native-shortest/inputs/R634-C38-lower.md) · [C38 upper](inputs/r638/pell-native-shortest/inputs/R634-C38-upper.md) · [C39 lower](inputs/r638/pell-native-shortest/inputs/R635-C39-lower.md) · [C39 upper](inputs/r638/pell-native-shortest/inputs/R635-C39-upper.md)

The R638 batch recorded ten native workers at 08:05:16 UTC on 2026-12-15, within the interval shared by all ten status receipts. The shortest-word worker ran from 08:05:00 to 08:12:59 UTC. Its carrier and batch exits were zero, its runner status was COMPLETE, and its published envelope matches the retained prepared envelope byte for byte. The model file matches the blob from the pinned Git commit. The original proof inputs, experiment streams, exits and status receipts are retained. Runner diagnostic references are opaque, with file sizes recorded. The fresh R638 replay exited zero and reproduced its verified stdout byte for byte. [Input origins and hashes](inputs/origins.json) · [R638 worker receipt](inputs/r638/receipts/6b20f4aca100dad4d2b6760f/status.json) · [Replay invocation](replay/invocation.json)

The proof and experiment belong to the-omega-institute/trureturing-experiments, the pinned model to the-omega-institute/trureturing, and hosted book verification to the-omega-institute/trureturing-books. Root owns tracked delivery. [Owning repository instructions](inputs/r638/pell-native-shortest/inputs/owner-ch39-AGENTS.md)

Evidence appraisal used the scientific-critical-thinking procedure from Timothy Kassis, Vinayak Agarwal, Yuhuan He, Darshil Patel and Aubrey M. Brueckner (2026), *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [arXiv](https://arxiv.org/abs/2609.00065)
