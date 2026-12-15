# Shortest native Pell phase and physical windows

For Books #8453, the R642 all-word envelope and R643 independent replay certify an exact physical-window minimum at \(\eta=2^{-30}\). For either signed or absolute loss about either \(P_{38}\) or \(P_{39}\), every closed budget \(b\in[2^{-56}\eta^4,2^{-11}\eta^4]\) has minimum native length 6,940,592,359 and unique center count 2,107,599,938 at that length. The original near witness attains this minimum. The same-length alternate lies in the necessary phase band and exceeds both physical windows at the largest certified budget. [R642 proof](envelope/inputs/r642/PROOF.md) · [R643 audit](envelope/AUDIT.md) · [Counterexample](runs/physical-window/stdout)

## Model and all-word exclusion

The seed is \(ww^\mathsf T/10\) with \(w=(2,1,1,-2)^\mathsf T\). The reader is \(B=ZZ+ZX+XZ-XX\). Every address uses one of the 64 pinned gates, then coordinate dephasing at the common retention \(1-\eta\), then squaring and trace normalization. Chronological addresses \(g_1,\ldots,g_i\) have cumulative matrix \(G_{g_i}\cdots G_{g_1}\). Each pulled-back step pinches in the row of this cumulative matrix. Rows \(0,1\) are sides with signs \(+1,-1\) and row \(2\) is the center with sign \(0\). The phase \(y=\log(V/U)\) uses the positive plus-block coordinates \(U,V\), with \(y=-H\) at the seed. The archived replay compares ten exact matrix paths, including the address word \((11,16,1,26,8)\) with chronological rows \(20102\) and reverse-address rows \(21202\). [Pinned model](originals/r639/pell-shortest-audit/inputs/pinned-model.lean) · [Native input hashes](native-inputs.json) · [R639 matrix checks](runs/r639/stdout)

For length \(n\) and \(m\) centers, define \(k=n-3m\), \(s=n-m=k+2m\), and
\[
 H=\log(4/3),\qquad
 \ell=\log\!\frac{1-\eta/2}{1-\eta},\qquad
 \Delta=2\ell+\log(1-\eta).
\]
The normalized-square recurrence gives the following signed estimate for \(0<\eta\le 1/100\):
\[
 y=-H+k\ell+m\Delta+\tfrac18\eta^3 J+E,\qquad
 J=\sum_{i=1}^n e_{i-1}e_i,\qquad
 e_0=0,\qquad |E|\le\tfrac85s\eta^4 .
\]
The \(y\) increment on a center is \(\log(1-\eta)\). On a side it is \(\ell+\log(1+e_i\eta t_{i-1}/(2-\eta))\), where the minus-block imbalance divided by \(V\) obeys \(t_i=e_i\eta^2/4+O(\eta^3)\) uniformly in the prefix. The error bound follows from the invariant that the smaller plus eigenvalue and the minus trace sum to at most \(2\eta^2\), together with the per-side remainder bound. [Recurrence and rational constants](originals/r639/pell-shortest-audit/AUDIT.md#signed-phase-estimate)

With \(\mu=\eta^3/8+(8/5)\eta^4\), a word in the closed band \(|y-Y|\le\tau\) must satisfy \(|H+Y-k\ell-m\Delta|\le\tau+s\mu\). R639 gives outward integer ranges in \(k,m\) for any cap \(N\). In the dyadic check, \(Q=\lfloor H/\ell\rfloor=617{,}792{,}545\). For \(n\le N\) and \(k\le Q-1\), an upper bound on \(y\) comes from replacing \(m\) by \((N-k)/3\) and maximizing the resulting increasing affine function of \(k\). For \(k\ge Q+1\) use \(y\ge-H+(Q+1)(\ell-\mu)\), since \(m\ge0\) and \(\Delta>2\mu\). The remaining \(k=Q\) bound uses the largest smaller center count. The independent replay uses even and odd alternating rational sums for \(\log(1+x)\). The original replay uses a rational inverse hyperbolic tangent series and tests the full integer ranges. [All-word count ranges](originals/r639/pell-shortest-audit/AUDIT.md#general-finite-lower-bound) · [Independent implementation](verify.py)

## Exact dyadic phase duration

The native witnesses use the identity-returning address pairs \(A=(0,10)\) and \(F=(1,26)\), whose rows are \(00\) and \(10\). For positive odd \(b\), the identity-returning cluster \(C_b=(11)A^{(b-1)/2}(16)\) has rows \(2^b0\). The word consists of its one or two listed clusters, then all its \(A\) pairs, then all its \(F\) pairs, then \(W_r=[0]^3[8]^r[1,37]\). The attachment contributes the final center, fixes parity with \(r\in\{34,35\}\), and ends at \(+B\) with a C38-winning 37-row suffix and a C39-winning 38-row suffix. The independent replay computes the lag of this chronological concatenation using the first and last signs of each block, so it can certify the compressed witness without expanding billions of addresses. [Native witness counts](runs/r639/stdout)

| Closed band for \(\tau/\eta^2\), \(Y=0\) | Minimum length | Centers |
| --- | ---: | ---: |
| \([0.9623527,1]\) | 6,940,592,347 | 2,107,599,934 |
| \([0.7123527,0.9623526]\) | 6,940,592,350 | 2,107,599,935 |
| \([0.4623527,0.7123526]\) | 6,940,592,353 | 2,107,599,936 |
| \([0.2123527,0.4623526]\) | 6,940,592,356 | 2,107,599,937 |
| \([8\eta,0.2123526]\) | 6,940,592,359 | 2,107,599,938 |

For each band the all-word bound excludes every shorter word at the upper endpoint. The native witness satisfies the phase constraint at the lower endpoint, so both endpoints are included. At each minimum the relaxation leaves a single \((k,m)\) pair. The minimum over all words and the minimum with the compatible reader and both suffix conditions therefore agree on these bands. In each of the four intervening \(10^{-7}\)-wide gaps, monotonicity bounds the minimum by the adjacent lengths. [Original witness and exclusion output](originals/r639/pell-shortest-audit/replay/stdout) · [Independent phase enclosures](runs/independent/stdout)

## Sharp asymptotic phase law

Let \(Y=O(\eta^3)\), let \(\tau/\eta^2\to\lambda\in[0,\infty)\), and suppose \(\tau\ge20\eta^3\) eventually. If \(N\) minimizes length subject to \(|y-Y|\le\tau\), then
\[
 \liminf_{\eta\downarrow0}\eta N=2H,\qquad
 \limsup_{\eta\downarrow0}\eta N=\max\{2H+6,\ 15/2-H-12\lambda\}.
\]
The same limits hold with \(+B\) and both winning suffixes imposed. The tolerance \(8\eta^3\) above is certified at the specified dyadic defect. [Asymptotic proof](originals/r639/pell-shortest-audit/AUDIT.md#sharp-asymptotic-phase-length-law)

Set \(\theta=H/\ell-Q\), \(j=Q-k\), and \(X_j=(j+\theta)\ell/\Delta\). For a feasible word with \(\eta n\le8\), the signed estimate forces \(j=O(1)\), \(m=X_j+O(1)\), and
\[
 \eta n=2H+6(j+\theta)+O(\eta),\qquad
 |m-X_j|\le H+2(j+\theta)+4\lambda+o(1).
\]
These follow from \(\ell/\Delta=2/\eta-1/2+O(\eta)\) and \(\Delta/\eta^2=1/4+O(\eta)\). The inequality comes from dividing the signed estimate by \(\Delta\). The positive \(m\Delta\) contribution excludes \(k>Q\) along cells with \((1-\theta)/\eta\to\infty\). Taking \(Q=i^2,\ \theta=1-1/i\) gives the lower bound \(2H+6\) for the limsup. Put \(a=\max(0,(1/2-H-4\lambda)/2)\). When \(a>0\), fix \(0<\theta_0<a\) and choose \(\theta=\theta_0+O(1/Q)\) with \(X_0\) half-integral. This is possible because \(\ell/\Delta=(Q+\theta)/H+1+O(1/Q)\) and varying \(\theta\) by \(\pm2H/Q\) makes the continuous \(X_0\) sweep an interval of length tending to four. The displayed inequality excludes \(j=0\), so \(j\ge1\) gives the second lower bound as \(\theta_0\uparrow a\).

For the upper bound, use \(j=0\) when \(\theta\ge a+\varepsilon\) and \(j=1\) otherwise. Choose \(m\) nearest to \(X_j\), which is positive for all sufficiently small \(\eta\) in the chosen regions. Replacing \(A\) pairs by \(F\) pairs changes the leading phase in steps of \(\eta^3/2\). The grid endpoints differ from \(-H+k\ell+m\Delta\pm s\eta^3/8\) by \(O(\eta^3)\) because the clusters and attachment cost \(O(1)\) lag. Since \(H+2(j+\theta)+4\lambda>1/2\) with a uniform strict margin, the halfwidth plus the phase tolerance exceeds the nearest-integer rounding discrepancy in the limit. For a target within the grid, rounding and the signed estimate cost at most \(\eta^3(1/4+1/8+(8/5)\eta s)<20\eta^3\) for \(\eta n<8\). For a target outside, the strict margin absorbs the endpoint error. This gives \(2H+6(1+a+\varepsilon)\) as an upper bound for the limsup. For the liminf, \(k\eta\to2H\) and \(m\ge0\) give the lower bound. Choosing \(X_0=1\) in each large \(Q\)-cell gives \(m=1\), \(n=Q+3\) and a grid bracketing \(Y=O(\eta^3)\) by a margin of order \(\eta^2\). [Native grid proof and endpoint bounds](originals/r639/pell-shortest-audit/AUDIT.md#general-finite-lower-bound)

## All-word loss envelope and exact physical duration

For every finite native word, either loss \(D\), and \(0\le\eta\le2^{-30}\), R642 proves
\[
D\ge P_{39}(\eta)-4096\eta^7+
  \frac{1}{32}\min\{(y-Y_{20}(\eta))^2,\,2^{-26}\}.
\]
The same lower bound holds with \(P_{38}\) since \(P_{39}-P_{38}=C_{39}\eta^{39}\) with \(C_{39}>0\). The proof uses the matched pure reference on five-row suffixes, curvature and transfer estimates, and a rational coefficient calculation through degree 16 with a Cauchy tail. The two independent calculations cover the 81 reflection pairs and retain the negative degree-seven coefficient \(-1/16384\) for \(01021\) and its reflection. The signed-reader check uses the positive chart for 48 incompatible signed pullbacks and a matrix bound for the other 1,088. Nonempty compatible words end on a side row, and the short-word floor covers the empty word. [Proof and arithmetic](envelope/inputs/r642/PROOF.md) · [Independent check](envelope/AUDIT.md)

At \(\eta=2^{-30}\), acceptance \(\lvert D-P_d(\eta)\rvert\le b\) at \(b\le2^{-11}\eta^4\) gives \(D-P_{39}\le b\) for \(d=38,39\). Exact arithmetic gives
\[
32(b+4096\eta^7)<\eta^4/49<2^{-26}.
\]
The envelope therefore forces \(\lvert y-Y_{20}\rvert<\eta^2/7\). Evaluating the bound on \(Y_{20}\) gives \(\lvert y\rvert<\eta^2/5\). R641's count exclusion at the length cap \(6{,}940{,}592{,}359\) leaves only \(k=617{,}792{,}545\) and \(m=2{,}107{,}599{,}938\). In the last excluded case, \(k=617{,}792{,}545\) and \(m\le2{,}107{,}599{,}937\), so \(y/\eta^2\le-212352639/10^9<-1/5\). [R641 count guard](envelope/inputs/r642/inputs/r641/AUDIT.md#exact-phase-guard) · [R642 certificate](envelope/inputs/r642/runs/envelope-verified/stdout)

For attainment, take \(C_{2107599937} A^{2335649131} F^{80847060}W_{34}\). Its compatible positive reader gives equal signed and absolute losses. R643 independently brackets the pure inlet of the winning 38-row suffix with outward-rounded rational intervals, bounds the slope by secants, and applies curvature and transfer to enclose \(D-P_d\) in \([-1,11]2^{-60}\eta^4\) for \(d=38,39\). The interval lies inside the smallest budget, \(2^{-56}\eta^4\). Count exclusion at the upper endpoint and attainment at the lower endpoint prove the stated minimum throughout the closed interval. In the parametrization \(b=M\eta^{d+1}\), the closed \(M\) ranges are \([2^{994},2^{1039}]\) for \(d=38\) and \([2^{1024},2^{1069}]\) for \(d=39\). [R643 exact replay](envelope/runs/verified/stdout)

## Physical-window counterexample at the dyadic defect

Let \(D_+=1-S/(2\sqrt2)\) and \(D_{\rm abs}=1-|S|/(2\sqrt2)\) for the physical reader score \(S\). They coincide at the positive reader in both words of this comparison. At \(\tau=\eta^2/5\), start with R639's 6,940,592,359-step word, with 80,847,060 copies of \(F\). Replace \(2^{28}\) of its last \(A\) pairs by \(F\) pairs immediately before the original \(F\) block. Both words have \(m=2{,}107{,}599{,}938\), \(k=617{,}792{,}545\), the same terminal product and the same last 38 rows. The outward phase intervals in units of \(\eta^2\) are \([-7,7]10^{-9}\) for the original and \([-125000007,-124999993]10^{-9}\) for the alternate word. Both fall inside the same minimum-length phase band. [Exact same-length comparison](runs/independent/stdout)

Use the depth-38 pure-inlet reference \(F_s(\eta,y)\) matched to the terminal phase for the common suffix \(s\). At \(Y_{20}\), its jet through degree 39 equals \(P_{39}\). The archived matched-suffix geometry bounds the physical transfer error per word by \(9\cdot3^{38}\eta^{40}\) and the centered reference tail by \(6(\eta/r)^{40}\), with \(r=2^{-16}\). The slope at \(Y_{20}\) has modulus at most \(L=768(\eta/r)^{21}\), and the curvature on both segments lies in \([1/8,3/8]\). The replay checks the geometry hypotheses at the dyadic point and evaluates \(Y_{20}\) from the exact coefficients. [Depth-38 analytic estimates](originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/R635-C39-lower.md#uniform-control-at-depth-38) · [Replayed interval bounds](runs/c39-loss-bounds/stdout) · [Replayed exact jets](runs/c39-jets/stdout)

Let \(f,g\) bound the alternate word's distance to \(Y_{20}\) from below and above, let \(b\) bound the original word's distance from above, and let \(T\) be the sum of the transfer and centered-reference errors. For either loss,
\[
D_{\rm alt}-P_{39}\ge f^2/16-Lg-T,\qquad
D_{\rm orig}-P_{39}\le 3b^2/16+Lb+T .
\]
The lower bound and the difference of the two bounds each strictly exceed \(\eta^4/2048\). The degree-39 coefficient is positive, giving the same strict lower bound for \(D_{\rm alt}-P_{38}\). The alternate word therefore fails the closed windows \(|D-P_{38}|\le M\eta^{39}\) for \(0\le M\le 2^{1039}\) and \(|D-P_{39}|\le M\eta^{40}\) for \(0\le M\le 2^{1069}\), including both upper budgets. This falsifies the implication from minimum phase-band length and the compatible reader and suffix conditions to membership in those physical windows. The dyadic proof uses the matched-suffix bounds. The separate all-word C39 ordering theorem applies at defects at most \(1/(2^{30}39^2\,124^{39})\), strictly below \(2^{-30}\). [Counterexample certificate](runs/physical-window/stdout) · [Independent R641 guard](r641/runs/guard/stdout)

## Precise budget extension

R644–R646 extend the common closed budget range for minimum length \(n=6{,}940{,}592{,}359\) to \([3443\cdot2^{-200},56367047507451\,\eta^4/10^{16}]\). For each target and loss, the exact window is \([b_n,b_{<n})\), using the attained error minimum at length \(n\) and the attained minimum over all shorter words. The endpoint enclosures and combined replay include the original theorem and its physical-window counterexample. [Precise duration extension](precise-duration/README.md)

## Eventual physical-loss durations

For fixed sufficiently large \(M\), the archived C38 and C39 results give the following eventual bounds for \(N_d\), the minimum length in \(|D-P_d(\eta)|\le M\eta^{d+1}\) for either loss and \(d=38,39\):
\[
 \liminf_{\eta\downarrow0}\eta N_d=2H,\qquad
 15/2-H\ \le\ \limsup_{\eta\downarrow0}\eta N_d\ \le\ 30+2H .
\]
The lower bounds use the necessary phase localization \(y-Y_d=O(\eta^{(d+1)/2})\) with \(Y_d=Y_{19}\) for C38 and \(Y_d=Y_{20}\) for C39. The matching subsequences use a continuous defect choice for a fixed chronological word at each index. The upper bound uses the archived \(Q-4\) fine schedules. The hypotheses of the sharp phase law require a wider window than this necessary localization. Fine coverage at the first viable counts, the exact dyadic budget endpoints, and the global fixed-retention crossing remain open. [C38 lower](originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/R634-C38-lower.md) · [C38 upper](originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/R634-C38-upper.md) · [C39 lower](originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/R635-C39-lower.md) · [C39 upper](originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/R635-C39-upper.md)

## Reproduce

From this directory run the following with Python 3.11 or later and a fresh output directory.

    python3 -I -B replay.py replay-local

The replay uses the Python standard library and the bundled inputs. It verifies the pinned Lean model's Git blob and SHA-256, the native parser and the C38/C39 coefficient inputs. It runs all seven repaired shortest-duration checks, the R635 bounds used by the envelope, the R642 certificate, and the R643 independent audit. Each command uses the retained stdin and records its invocation, streams and exit. The top-level replay exits 0 after all ten comparisons match byte for byte. The retained R641–R643 completion receipts include their original result envelopes and carrier exits. [Replay program](replay.py) · [Source origins](provenance.json) · [R642 input origins](envelope/inputs/r642/inputs/origins.json) · [R643 completion receipt](receipts/r643-duration-envelope-critic/result.json)

Run the regression directly with the following command.

    python3 -I -B verify.py --require-physical-window

Expected exit **3** records a certified failure of the proposed implication. The command checks the shortest phase-band witness, proves rejection in both closed physical windows at their maximum budgets, and prints the counterexample as JSON. The full replay requires that exit and byte-identical streams, including empty stderr. A computation error fails the replay. [Expected stdout](runs/physical-window/stdout) · [Expected exit](runs/physical-window/exit)

The experiment is staged for the chapter 39 research area in the-omega-institute/trureturing-experiments. The model is pinned in the-omega-institute/trureturing. Book verification uses hosted CI and Pages. [Chapter 39 repository instructions](originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/owner-ch39-AGENTS.md)
