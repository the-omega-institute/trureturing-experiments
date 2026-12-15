# Books #8453 · Shortest native Pell phase at C38 and C39

At defect \(\eta=2^{-30}\), the shortest native word with \(|y_{\rm end}|\le\eta^2\) has 6,940,592,347 rows. For every band \(|y_{\rm end}|\le\tau\) with \(20\eta^3\le\tau\le\eta^2/8\), the exact minimum is 6,940,592,359 rows. In both cases the same shortest word has pullback \(+B\) and winning terminal suffixes at C38 and C39. The exact cut for the finer loss window remains open. [Exact replay](replay-verified/stdout)

Keep the seed \((2,1,1,-2)/\sqrt{10}\), reader \(B=ZZ+ZX+XZ-XX\), common retention \(1-\eta\), normalized square and 64 chronological addresses pinned at trureturing revision **33b070763fe518b562f133e8d4abe9b2ea54f734**. Write \(H=\log(4/3)\), \(y=\log(V/U)\), \(\ell=\log((1-\eta/2)/(1-\eta))\), \(\Delta=\log(1+\eta^2/[4(1-\eta)])\), \(Q=\lfloor H/\ell\rfloor\) and \(\theta=H/\ell-Q\). For a word of length \(n\) with \(m\) centers, set \(k=n-3m\) and \(s=n-m\). The model and loss conventions match the archived R634 and R635 proofs. [Mass invariant](inputs/R620-invariants.md) · [C38 localization](inputs/R634-C38-lower.md) · [C39 localization](inputs/R635-C39-lower.md)

## Duration bound and signed row correction

R636's obstruction follows from the exact phase increments. A center adds \(\log(1-\eta)\). A side of sign \(e\) adds \(\ell+\log(1+e\eta T/((2-\eta)V))\). For \(n\eta\le7\), \(\eta\le1/20\) and \(|y_{\rm end}|\le\eta^2\), the bound \(-\log(1-\eta)\le(20/19)\eta\) on the absolute step gives \(|y_i|<4\) by measuring from both endpoints. Positivity and \(b+q\le2\eta^2\) then give \(V>1/128\) and \(|T|<3\eta^2\). The log correction is bounded in modulus by \(400\eta^3\) per row. Hence
\[
  |k\ell+m\Delta-H|\le2801\eta^2.
\]
Since \(\ell\ge\eta/2\), dividing gives R636's slack \(5602\eta\) in count units. If \(\theta+5602\eta<1\), it forces \(k\le Q\) and \(m\ge(\ell/\Delta)\max(0,\theta-5602\eta)\). Substituting this in \(n\eta\ge \eta(H-2801\eta^2)/\ell+(3-\Delta/\ell)m\eta\) gives R636's duration bound. It extends to \(n\eta>7\) because its right side is at most \(2H+6<7\). Here \(\ell'=1/((1-\eta)(2-\eta))\) increases, \(\Delta'=\eta\ell'\), and integration gives \(\eta\ell/2\le\Delta\le\eta\ell\). [R636 audit](inputs/R636-AUDIT.md)

The signed correction gives a stronger uniform estimate. Let \(t=T/V\), \(c=1-\eta\) and \(\kappa=\eta/(2-\eta)\). A side acts by
\[
 t'=\frac{q_{\rm pin}}{1-q_{\rm pin}}\frac{t+e\kappa}{1+e\kappa t},
 \qquad q_{\rm pin}=\eta/2+cq.
\]
At a center \(t'=(q/(1-q))t\). These ratios follow from the exact squared mass chart, with \(V>0\) preserved. The side factors have modulus at most \(0.53\eta\) and \(0.52\eta\) if \(|t|\le\eta^2\), \(q\le2\eta^2\) and \(0<\eta\le1/100\). A center gives \(|t'|\le3\eta^4\). Since the seed has \(t=0\), induction proves \(|t|\le\eta^2\) at every cut without a length restriction. The two side factors differ from \(\eta/2\) and \(e\eta/2\) by at most \(3\eta^2\) and \(2\eta^2\). Thus \(t'\) differs from \(e\eta^2/4\) by at most \(3\eta^3\). With \(\epsilon_i=1,-1,0\) on rows \(0,1,2\) and \(\epsilon_0=0\) at the seed, expand \(\log(1+e\kappa t)\) to get
\[
 y_{\rm end}=-H+k\ell+m\Delta+\frac{\eta^3}{8}J+E,\qquad
 J=\sum_{i=1}^n\epsilon_{i-1}\epsilon_i,\qquad |E|\le3n\eta^4 .
\]
For the last estimate use \(|\kappa-\eta/2|\le\eta^2/[2(2-1/100)]\) and \(|\log(1+x)-x|\le x^2/[2(1-|x|)]\). The rational replay checks these inequalities. The lag bound \(|J|\le s\) follows because a center contributes zero. [Original row equations](inputs/R630-phase.md) · [Rational constants and finite certificate](verify.py)

## Exact dyadic defect

The outward logarithms give \(Q=617792545\), \(0.981427701<\theta<0.981427702\) and \(2107599940.099948054<X<2107599940.099948055\), where \(X=\theta\ell/\Delta\). The same arithmetic independently reproduces R636's integer lower bound 6,940,558,754. [Replay stdout](replay-verified/stdout)

For any \(n\le7/\eta\), \(k\ge Q+1\) gives \(y_{\rm end}>\eta^2\) by \(m\Delta\ge0\) and the signed correction bound. For \(k\le Q\), an upper bound is
\[
 U(n,k)=-H+k\ell+(n-k)\Delta/3+(2n+k)\eta^3/24+3n\eta^4 .
\]
It increases in both arguments. The replay bounds \(U(n,Q-1)\) below the negative phase tolerance at each claimed minimum, covering all smaller layers and lengths even when \(k<0\). At \(k=Q\), admissible lengths differ by three. The upper phase at the preceding length is below \(-1.212352629\eta^2\) for the first cut and below \(-0.212352627\eta^2\) for the second. [Integer exclusions](replay-verified/stdout)

The pinned graph has 576 reachable cumulative products. The address pairs \(A=(0,10)\) and \(F=(1,26)\) return to identity with chronological rows \(00\) and \(10\). For positive odd \(b\), \(C_b=[11]A^{(b-1)/2}[16]\) returns to identity with rows \(2^b0\). The replay verifies the self-return of \(A\) at the product reached by address 11, which certifies the compressed center run for arbitrary odd \(b\). The positive-reader attachment \(W=[0]^3[8]^{34}[1,37]\) has one center and both required winning suffixes. With row 0 entering, the \(A\) and \(F\) pairs add lag \(+2\) and \(-2\), respectively. Each pair ends in row 0. The center cluster starts at the seed and also ends in row 0. [Pinned model](inputs/pinned.lean) · [Graph and word certificate](verify.py)

| Phase tolerance at \(\eta=2^{-30}\) | Minimum \(n\) | \(b\) | Exponent of \(A\) after \(C_b\) | Exponent of \(F\) before \(W\) |
| --- | ---: | ---: | ---: | ---: |
| \(\eta^2\) | 6,940,592,347 | 2,107,599,933 | 2,416,496,187 | 0 |
| \(20\eta^3\le\tau\le\eta^2/8\) | 6,940,592,359 | 2,107,599,937 | 2,335,649,131 | 80,847,060 |

For the smaller phase band, keeping the same \(n,m,W\), the all-\(A\) and all-\(F\) arrangements put \(y_{\rm end}\) above \(\eta^2/32\) and below zero, respectively. Substituting \(F\) for \(A\) in the run changes the leading phase by \(-\eta^3/2\) per pair. Rounding the leading phase to zero and adding the certified error bounds the selected word by \(|y_{\rm end}|<20\eta^3\). The larger band's witness has \(y_{\rm end}/\eta^2\) between \(-0.962352675\) and \(-0.962352637\). [Exact witness enclosures](replay-verified/stdout)

## Asymptotic shortest lengths

Let \(N_{\rm ph}\) be the shortest length in the phase band \(|y_{\rm end}|\le\eta^2\). The result holds with a positive reader and a prescribed choice of degree \(d\in\{38,39\}\) whose terminal suffix must win at that degree. Set \(m=\max(1,\lfloor X+1/2\rfloor)\) and \(n=Q+3m\). The two positive attachments \([0]^3[8]^{d-5}[1,37]\) and \([0]^3[8]^{d-4}[1,37]\) both have one center and winning depth-\((d-1)\) suffixes. Choose the attachment of parity \(n\). Put \(m-1\) centers in zero, one, or two positive odd clusters, using zero clusters for \(m=1\). The leftover side count is positive and even for small \(\eta\) and is filled with \(A\) pairs. Uniformly in \(\theta\), \(m\eta=2\theta+O(\eta)\), \(s\eta=2H+4\theta+O(\eta)\), and \(|m-X|\le1\). The signed estimate yields \(|y_{\rm end}|/\eta^2\le1/4+(2H+4)/8+O(\eta)<1\). Consequently \(N_{\rm ph}\eta\le2H+6\theta+O(\eta)\). R636's count bound gives the reverse limiting inequality along \(Q=j^2,\ \theta=1-1/j\), and gives the lower bound \(2H\) on the liminf. The upper construction with \(\theta=0\) achieves that liminf. Hence the coarse band has exact liminf \(2H\) and limsup \(2H+6\). [Attachments checked in replay](verify.py)

For either physical loss, let \(N_d\) be the shortest word with \(|D-P_d|\le M\eta^{d+1}\) for fixed \(M\) sufficiently large to include both the archived uniform witness and the exact matching subsequence. The C38 and C39 localization gives a winning suffix and \(y=Y+O(\eta^{(d+1)/2})\), with \(Y=Y_{19}\) or \(Y_{20}\) respectively and \(Y=O(\eta^3)\). The positive exact-matching words \((0,10)^j W_d\) at defects with \(j\eta=H+O(\eta)\) give \(\liminf\eta N_d=2H\) using the duration bound. The R634 and R635 uniform schedules use \(k=Q-4\), with \(m\eta=8+2\theta+O(\eta)\). They give \(\limsup\eta N_d\le30+2H<31\). The hypotheses and estimates are eventual in the small-defect limit. [C38 exact-matching proof](inputs/R634-C38-lower.md) · [C39 exact-matching proof](inputs/R635-C39-lower.md) · [Uniform counts](inputs/R635-C39-upper.md)

The sharp coarse limsup is too small for the loss cutoff. Fix \(0<\theta_0<(1/2-H)/2\). For arbitrarily large \(Q\) there are defects with \(\theta\to\theta_0\) and \(X=\theta\ell/\Delta\) half-integral. Indeed \(\ell/\Delta=(Q+\theta)/H+1+O(1/Q)\) uniformly in the cell by Taylor expansion, so varying \(\theta\) on \([\theta_0-2H/Q,\theta_0+2H/Q]\) makes the continuous \(X\) span an interval of length tending to four. Consider words with \(\eta n\le8\) and \(y=o(\eta^2)\). The signed phase formula excludes \(k\ge Q+1\) for these defects. In layer \(k=Q\) it forces \(m=X+O(1)\), so \(s\eta=2H+4\theta_0+o(1)\). Dividing by \(\Delta\) now gives
\[
 |m-X|\le H+2\theta_0+o(1)<1/2,
\]
which is impossible for integral \(m\). Thus \(k\le Q-1\) and \(m\eta\ge2(1+\theta_0)+o(1)\). From \(k\ell+m\Delta=H+O(\eta^2)\), one gets \(n\eta\ge2H+6(1+\theta_0)+o(1)\). Words with \(\eta n>8\) already exceed this bound. Taking \(\theta_0\) up to its stated endpoint gives
\[
 \limsup_{\eta\downarrow0}\eta N_d(\eta)\ \ge\ 15/2-H
 \quad\text{for } d=38,39 \text{ and either loss}.
\]

More generally at \(k=Q-j\) for fixed \(j\ge0\), put \(X_j=(j+\theta)\ell/\Delta\). For bounded lengths in units of \(1/\eta\), a necessary condition for \(y=o(\eta^2)\) is \(|m-X_j|\le H+2(j+\theta)+o(1)\). A fixed strict margin inside this bound gives native approach to an \(O(\eta^3)\) phase band. The clusters and attachment cost \(O(1)\) lag relative to the extremes \(\pm s\), and replacing \(A\) by \(F\) tunes the linear expression in steps of \(\eta^3/2\). The unresolved lemma is coverage within the degree-specific \(O(\eta^{(d+1)/2})\) phase window at the first viable counts, with a compatible reader and winning suffix and with quantitative control at cell and lag endpoints. The lag estimate leaves an \(O(\eta^3)\) error at these lengths. The existing fine-bank proof reserves extensive blocks in the \(Q-4\) schedule and supplies no coverage certificate in the shorter layers. At the exact dyadic defect the fine loss minimum likewise needs a separate quantitative certificate. The global fixed-retention crossing remains open. [Fine-bank schedule and scope](inputs/R635-C39-upper.md)

## R637 cross-check and ownership

The two R637 coefficient arrays agree through C41 and retain both full C38 and C39 prefixes. R637's positive witness uses \(Q-4\) and \(n<31/\eta\), consistent with both the stronger lower obstruction and the open first-layer phase coverage. Its fixed-word certified interval is at a different defect near \(0.0002427\). The experiment evidence belongs to **trureturing-experiments**, the frozen model to **trureturing**, and hosted book verification to **trureturing-books**. Root owns tracked delivery. [R637 lower](inputs/R637-C41-lower.md) · [R637 upper](inputs/R637-C41-upper.md) · [Original input hashes and origins](inputs/origins.json) · [Replay invocation](replay-verified/invocation.json)
