# Book #8453 · Strictness at native depth 129

At the archived full accepted fixed-strength depth-tail crossing \(\tau\), every accepted root-0 word of exactly 129 chronological rows has squared Bell score strictly below \(196/25\).

## Inherited localization

Use the definite-sheet seed \(qq^{\mathsf T}/10\) with \(q=(2,1,1,-2)\), all 64 native J.5 addresses, chronological pinching followed by trace-normalized squaring, and the fixed sheet-blind \(ZZ+ZX+XZ-XX\) readout. Fix \(c=1-\eta\) throughout each word. The chart starts at \((R,s,t,h)=(3/4,0,0,0)\). The eligible squared arm is
\[
H(R,s,t)=\frac{4(1+R)^2(1-s^2)}{(1+R^2)(1+t)^2}.
\]
The opposite Bell sign has the same square. The remaining absolute readouts are at most 2.

The inclusive localization used in R555 starts with \(H_w(\tau)\ge196/25\). The bound at fixed terminal ratio gives a strict hit at the earlier strength, which permits the strict signed guide cuts. The resulting necessary conditions are one of 58 pairs of length-74 suffixes and
\[
 R_w(\tau)\in J^+=
 [340812054696626934419691248504601621552,\,
   340812054696626934419691248567679116636]/D,\qquad D=2^{128}.
\]
Those cuts enclose every earlier history and finish at suffix length 74. The depth-129 proof uses that localization and the same closed rational strength bracket. [R555 depth-128 proof](inputs/r555-depth128/PROOF.md) · [Inclusive localization](inputs/r555-depth128/inputs/weak-hit-localization.md) · [Original endpoint proof](inputs/original-endpoint/PROOF.md)

## Two center-count bounds

Write \(M=137/10000\), \(c_{\min}=1-\eta_{\rm hi}\), \(c_{\max}=1-\eta_{\rm lo}\), and \(e_\pm=\eta_{\rm lo,hi}/(2-\eta_{\rm lo,hi})\) with the minus and plus signs indexing the lower and upper endpoints. The verifier checks the chart invariance inequalities on the exact bracket. In the native update with \(u=s^2\), \(z=(1-u)((1-p)a^2+p d^2)\) where \(p=R^2/(1+R^2)\). The inequalities keep \(z\) in \([3/5,5/3]\), so \(s'=(1-z)/(1+z)\) gives \(u'\le1/16\). With \(0\le y=(1-u)p d^2\le z\), the bound \(t'=(j^2+g^2y)/(1+z)\le\max(j^2,g^2)\) gives \(0\le t'\le M\). The same bound on \(j^2,g^2\) gives \(|h'|=|jg|\le M\). On sides it uses \(\phi_{e_+}(M)^2\le M\) for \(\phi_e(x)=(e+x)/(1+ex)\), and on centers it uses \(M^2\le M\). [Native recurrence](inputs/r555-depth128/inputs/depth124/reference-L/sources/ch39-folded-pell-finite-excess.py)

A center multiplies \(R\) by \(c\). A side of sign \(\sigma\) multiplies it by \((1+\sigma e h)/(1-e)\), increasing in \(e\) and \(\sigma h\) on the invariant box. Put
\[
 A=\frac{1-e_-M}{1-e_-},\qquad B=\frac{1+e_+M}{1-e_+}.
\]
For any 129-row word with \(k\) centers, the fixed-strength trajectory satisfies
\[
 \tfrac34 c_{\min}^k A^{129-k}\ \le R_{129}\le\
 \tfrac34 c_{\max}^k B^{129-k}.
\]
Both envelopes decrease in \(k\), since \(0<c_{\min}\le c_{\max}<1<A\le B\). The lower bound for \(k=43\) covers \(k\le43\), and the upper bound for \(k=44\) covers \(k\ge44\). All numbers below are outward numerators on \(D\).

| Total centers | Bound | Bound numerator | Positive gap from \(J^+\) |
|---|---|---:|---:|
| \(k\le43\) | Lower, above the window | 358123019946262953895064943578644872500 | 17310965249636019475373695010965755864 |
| \(k\ge44\) | Upper, below the window | 332480146572007212428710178870717152530 | 8331908124619721990981069633884469022 |

These bounds exclude the entire closed window for every depth-129 row word and every fixed strength in the bracket. Applied at \(\tau\), the inclusive implication yields strictness, including exclusion of a tie. The bounds give enclosures of terminal ratios. An overlap would only have retained a candidate for exact proof, and a positive signed upper would only have meant that the signed screen did not exclude its class. Here zero ratio candidates remain. [Exact receipt](captures/depth129.stdout)

## Native parity and original endpoint replay

Every native row flips DFA parity. The 55-row prefixes from tag 0 reach exactly the odd tags \(\{1,2,3,9,10,11,12,13\}\). The verifier follows both orientations of each length-74 ending on all 16 tags. From every odd cut tag the canonical orientation ending in \(\mathtt{132}\) reaches accepting tag 10, and its exchange ending in \(\mathtt{231}\) reaches rejecting tag 9. The depth-129 admission therefore uses the opposite orientation to depth 128.

The 58 admitted suffix cylinders contain \(58\cdot3^{55}=10118054238528970386127889406\) rooted joins. The center-count bounds put 5309268901795948608960331776 joins above the window and 4808785336733021777167557630 below it. The original endpoint recurrence reproduces its archived depth-123 report, then encloses the depth-129 ratios by center count and trailing three rows. It agrees with the analytic split on each suffix, with 28,188 classes above and 54,810 below. Grouping the suffix multipliers first gives minimum gap numerator 24896184868223182510926397632283000193. Multiplying one row at a time gives 24896184868223182510926397632283000169. [Original endpoint recurrence](inputs/original-endpoint/replay_endpoint.py) · [Exact receipt](captures/depth129.stdout)

## Reproduction

Run the portable verifier from this directory with Python 3.11 or newer.

~~~sh
set -o pipefail
env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS verify_depth129.py | cmp - captures/depth129.stdout
~~~

The archived R555 inputs and captures and the original endpoint input bytes are in the [SHA-256 manifest](SHA256SUMS). The new captures retain stdout, stderr and exit status. The preliminary depth-129 replay retained the earlier depth-127 literal guide as a control. The depth-129 conclusion uses the analytic split and original endpoint screens above. [Capture verification](captures/verification.stdout)
