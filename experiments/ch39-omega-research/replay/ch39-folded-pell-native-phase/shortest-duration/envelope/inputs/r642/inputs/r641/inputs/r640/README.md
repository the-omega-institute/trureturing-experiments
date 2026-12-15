# Shortest native Pell phase bands

For Books #8453, this experiment checks the shortest native chronological words in five closed phase bands at defect \(\eta=2^{-30}\) and integrates the R639 asymptotic duration law. At tolerance \(\eta^2/5\) it certifies two words of the same minimum length with identical row counts and winning suffixes. Their physical losses differ strictly. [R639 proof](originals/r639/pell-shortest-audit/AUDIT.md) · [Independent certificate](runs/independent/stdout)

## Model and all-word exclusion

The seed is \(ww^\mathsf T/10\) with \(w=(2,1,1,-2)^\mathsf T\). The reader is \(B=ZZ+ZX+XZ-XX\). Every address uses one of the 64 pinned gates, then coordinate dephasing at the common retention \(1-\eta\), then squaring and trace normalization. Chronological addresses \(g_1,\ldots,g_i\) have cumulative matrix \(G_{g_i}\cdots G_{g_1}\). Each pulled-back step pinches in the row of this cumulative matrix. Rows \(0,1\) are sides with signs \(+1,-1\) and row \(2\) is the center with sign \(0\). The phase \(y=\log(V/U)\) uses the positive plus-block coordinates \(U,V\), with \(y=-H\) at the seed. The archived replay compares ten exact matrix paths, including the address word \((11,16,1,26,8)\) with chronological rows \(20102\) and reverse-address rows \(21202\). [Pinned model](originals/r639/pell-shortest-audit/inputs/pinned-model.lean) · [R639 matrix checks](runs/r639/stdout)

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

## Exact dyadic duration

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

## Physical loss at a shortest length

Let \(D_+=1-S/(2\sqrt2)\) and \(D_{\rm abs}=1-|S|/(2\sqrt2)\) for the physical reader score \(S\). They coincide at the positive reader in both words of this comparison. At \(\tau=\eta^2/5\), start with R639's 6,940,592,359-step word, with 80,847,060 copies of \(F\). Replace \(2^{28}\) of its last \(A\) pairs by \(F\) pairs immediately before the original \(F\) block. Both words have the same \(n,m\), terminal product and last 38 rows. The outward phase intervals in units of \(\eta^2\) are \([-7,7]10^{-9}\) for the original and \([-125000007,-124999993]10^{-9}\) for the modified word. Both fall inside the same minimum-length phase band. [Exact same-length comparison](runs/independent/stdout)

To compare their losses, use the depth-38 pure-inlet reference \(F_s(\eta,y)\) matched to the terminal phase for their common suffix \(s\). In the archived geometry box the physical transfer error is at most \(9\cdot3^{38}\eta^{40}\) per word. At the degree-20 center \(Y_{20}\), the absolute slope is at most \(768(\eta/r)^{21}\) for \(r=2^{-16}\), and on the compared phase segment the curvature lies between \(1/8\) and \(3/8\). The replay checks the hypotheses at the dyadic point and evaluates \(Y_{20}\) from the exact coefficient array. If \(f\) is the lower bound on the modified word's distance to \(Y_{20}\) and \(b\) is the upper bound on the original word's distance, the Taylor quadratic comparison is at least \(f^2/16-3b^2/16\). After the slope and transfer errors the modified word still has strictly greater loss by more than \(\eta^4/2048\), for each of the two loss conventions. This gives a chronological word that attains the shortest phase-band length with a winning suffix and is strictly beaten in physical loss at the same length. [Depth-38 analytic estimates](originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/R635-C39-lower.md#uniform-control-at-depth-38) · [Replayed interval bounds](runs/c39-loss-bounds/stdout) · [Replayed exact jets](runs/c39-jets/stdout)

For fixed sufficiently large \(M\), the archived C38 and C39 results give the following eventual bounds for \(N_d\), the minimum length in \(|D-P_d(\eta)|\le M\eta^{d+1}\) for either loss and \(d=38,39\):
\[
 \liminf_{\eta\downarrow0}\eta N_d=2H,\qquad
 15/2-H\ \le\ \limsup_{\eta\downarrow0}\eta N_d\ \le\ 30+2H .
\]
The lower bounds use the necessary phase localization \(y-Y_d=O(\eta^{(d+1)/2})\) with \(Y_d=Y_{19}\) for C38 and \(Y_d=Y_{20}\) for C39. The matching subsequences use a continuous defect choice for a fixed chronological word at each index. The upper bound uses the archived \(Q-4\) fine schedules. The hypotheses of the sharp phase law require a wider window than this necessary localization. Fine coverage at the first viable counts, the exact dyadic loss-window minimum for a specified budget, and the global fixed-retention crossing remain open. [C38 lower](originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/R634-C38-lower.md) · [C38 upper](originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/R634-C38-upper.md) · [C39 lower](originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/R635-C39-lower.md) · [C39 upper](originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/R635-C39-upper.md)

## Reproduce

From this directory run the following with Python 3.11 or later and a fresh output directory.

    python3 -I -B replay.py replay-local

Each command records its invocation, stdin, stdout, stderr and exit. Four archived computations reproduce their original streams and exits byte for byte. The independent computation checks the original file hashes, model blob, completed R639 receipt, dyadic inequalities, native graph, and the loss comparison. The archive includes 202 original input, source, stream and receipt files. Administrative diagnostic references remain opaque and their sizes are recorded in the provenance manifest. [Replay program](replay.py) · [Source origins and SHA-256](provenance.json) · [Recorded replay](runs/independent/invocation.json)

The experiment is staged for the chapter 39 research area in the-omega-institute/trureturing-experiments. The model is pinned in the-omega-institute/trureturing. Book verification uses hosted CI and Pages. [Chapter 39 repository instructions](originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/owner-ch39-AGENTS.md)
