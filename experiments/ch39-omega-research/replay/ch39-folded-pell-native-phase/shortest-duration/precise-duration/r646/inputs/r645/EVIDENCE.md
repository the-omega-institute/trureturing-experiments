# Budget interval at the fixed dyadic defect

Fix \(\eta=2^{-30}\), \(n=6{,}940{,}592{,}359\), the seed \(ww^{\mathsf T}/10\) for \(w=(2,1,1,-2)^{\mathsf T}\), and the reader \(B=ZZ+ZX+XZ-XX\). Use the 64 pinned native addresses at revision 33b070763fe518b562f133e8d4abe9b2ea54f734, chronological left action, shared retention \(1-\eta\), and normalized squaring. For each \(d\in\{38,39\}\) and \(D\in\{D_+,D_{\rm abs}\}\), the error of a word is \(|D-P_d(\eta)|\). [Pinned model](inputs/pinned-model.lean)

Let \(b_n\) be the minimum error over length-\(n\) words and \(b_{<n}\) the minimum error over shorter words. Both minima are attained by finiteness. With the acceptance condition \(|D-P_d(\eta)|\le b\), the exact budget interval for minimum duration \(n\) is \([b_n,b_{<n})\). At \(b_n\) a length-\(n\) word is available. At \(b_{<n}\) a shorter word is available.

| Quantity | Strict lower bound | Strict upper bound |
| --- | ---: | ---: |
| \(b_n\) for \(P_{38}\), either loss (R644) | \(2^{-(136\cdot 2^n+2378)}\) | \(3443\cdot2^{-200}\) |
| \(b_n\) for \(P_{39}\), either loss (R644) | \(2^{-(136\cdot 2^n+2438)}\) | \(3443\cdot2^{-200}\) |
| \(b_{<n}\) for \(P_{38}\), either loss | \(5636704331\,\eta^4/10^{12}\) | \(5636707633\,\eta^4/10^{12}\) |
| \(b_{<n}\) for \(P_{39}\), either loss | \(5636704331\,\eta^4/10^{12}\) | \(5636707633\,\eta^4/10^{12}\) |

The common certified range is the closed interval \([3443\cdot2^{-200},\,5636704331\,\eta^4/10^{12}]\). Its upper budget is more than \(11.5\) times the previous \(2^{-11}\eta^4\). The exact upper endpoint \(b_{<n}\) remains open and its strict enclosure has width \(3302\eta^4/10^{12}\). [R644 least-budget evidence](inputs/r644-evidence.md) · [Exact replay](runs/certificate/stdout)

## Exclusion for every shorter word

Set \(Y=Y_{20}(\eta)\) and \(u=y-Y\), with \(y\) the phase in the pulled-back row chart. R644's count bound applies at length at most \(n\). For length less than \(n\) and \(k=617{,}792{,}545\), there are at most \(2{,}107{,}599{,}937\) centers. The count guard gives the following outward-rounded bounds.

| Case | Bound on \(y/(\eta^2/10^9)\) |
| --- | ---: |
| \(k<617{,}792{,}545\) | \(\le -536870912254019306\) |
| \(k>617{,}792{,}545\) | \(\ge 9970926787378616\) |
| \(k=617{,}792{,}545\) | \(\le -212352639\) |

The smallest separation of these bounds from \(Y\) gives the positive rational \(\rho\le |u|\) used by the replay, with \(\rho\ge212352639\eta^2/10^9\). For \(|u|\ge\eta^2\), R642's clipped envelope gives \(D-P_{39}\ge\eta^4/32-4096\eta^7\). Incompatible words and compatible words with at most four rows have the R642 loss floors \(1/5\) and \(1/1000\), respectively. The R642 bound \(P_{39}<2^{-24}/128\) gives greater separation in those cases as well. [R644 count guard](inputs/r644-certificate.py) · [R642 envelope and floors](inputs/r642-envelope.md)

For a compatible word with \(\rho\le |u|<\eta^2\), let \(F_s\) be the matched pure reference of its five-row side-ending suffix. R642 bounds \(F_s(\eta,Y)-8F_{s,y}(\eta,Y)^2-P_{39}\) below by \(-(4096-2187)\eta^7\), with \(2187\eta^7\) reserved for physical transfer. Dropping the square when bounding \(F_s(\eta,Y)\) from below and applying Taylor's theorem gives
\[
D-P_{39}\ \ge\ \frac{1/4-E}{2}\rho^2-A\eta^2-4096\eta^7 ,
\]
where \(A\) bounds \(|F_{s,y}(\eta,Y)|\) and \(E\) bounds \(|F_{s,yy}(\eta,y)-1/4|\) on the Taylor segment. For the absolute convention take the sign of the score when checking reader compatibility. The positive exact increment \(P_{39}-P_{38}\) shifts the lower bound for \(D-P_{38}\). [Five-row reference](inputs/r642-envelope.md#five-row-reference-comparison)

## Matched derivatives near the phase center

For each of the 162 side-ending five-row suffixes, the replay uses the exact R643 \(U=1\) trajectory and rational truncated Newton matching. It checks the matched ratio \(\exp(Y)\) through degree seven. The terminal \(y\) derivative is the inlet loss derivative divided by the inlet ratio derivative and multiplied by the terminal ratio. The coefficients through degree two vanish for every suffix. On the complex \(\eta\)-circle of radius \(r=2^{-16}\), R635 gives \(|F_s|\le3\) for \(|y|\le1/64\). A \(y\)-circle of radius \(1/128\) about \(Y(\eta)\) gives modulus at most \(384\) for the composed slope. The omitted slope tail is at most \(768(\eta/r)^8\). The maximum over the evaluated truncations plus that tail is bounded above by \(86121\eta^3/10^6\). [R643 trajectory](inputs/r643-audit.py) · [R635 analytic bounds](inputs/r635-geometry.md#uniform-control-at-depth-38)

The curvature argument applies to any side-ending reference used here. Write \(v=V^2=e^{2y}/(1+e^{2y})\) at zero defect, where the pure plus radius is one, and set \(z=\tanh(y/2)\). Along the matched pure reference, the small plus eigenvalue \(b_+\), minus trace \(q\), and minus imbalance \(T\) entering the last row are \(O(\eta^2)\). The pure inlet has these masses zero, and each row squares the small eigenvalues of the pinched blocks. The last side pinches the plus trace to \(1-\eta/2+O(\eta^2)\) and the plus radius to \(1-\eta(1-v/2)+O(\eta^2)\). It pinches the minus trace and imbalance to \(\eta/2+O(\eta^2)\) and \(\pm\eta V/2+O(\eta^2)\). The square has normalizer \(1+O(\eta)\). The output masses therefore satisfy
\[
b_+=\frac{(1-v)^2}{16}\eta^2+O(\eta^3),\qquad q=\frac{1+v}{8}\eta^2+O(\eta^3).
\]
The compatible loss is \(1-(1-2b_+-q)/\sqrt{1+z^2}\). Its linear \(\eta\) coefficient is zero and its quadratic coefficient as a function of \(y\) is \((2-v+v^2)/(8\sqrt{1+z^2})\). At \(y=0\), \(v=1/2\), \(v'=1/2\), and the second derivative of \((1+z^2)^{-1/2}\) is \(-1/4\). Thus \(F_{s,yy}(\eta,0)\) has constant \(1/4\), zero linear term, and quadratic coefficient \(1/128\). Matched analyticity justifies taking the \(y\) derivatives of the coefficients.

Put \(r_y=1/128\). Cauchy's bound with \(|F_s|\le3\) gives \(6/r_y^2\) for the curvature on the \(\eta\)-circle at \(y=0\), and \(18/r_y^3\) for the third \(y\) derivative along \(|y|\le |Y|+\eta^2\). The replay uses
\[
E=\frac{\eta^2}{128}+\frac{12}{r_y^2}(\eta/r)^3+
\frac{18}{r_y^3}(|Y|+\eta^2)<45/10^9 .
\]
These estimates give the rounded strict lower endpoints in the table. [R635 analytic bounds](inputs/r635-geometry.md#uniform-control-at-depth-38) · [Rational arithmetic](certify.py)

## A shorter native witness

Take \(A=(0,10)\), \(C_j=(11)A^{(j-1)/2}(16)\) for positive odd \(j\), and \(W_{35}=(0,0,0)(8)^{35}(1,37)\). The word is
\[
C_{2107599935}\,C_1\,A^{2416496189}\,W_{35}.
\]
The two \(C_j\) blocks and every \(A\) return the native product to identity. Their rows are \(2^j0\) and \(00\), respectively. The replay evaluates \(W_{35}\) directly and checks its \(+B\) reader and matched depth-38 loss and slope jets. The word has length \(n-3=6{,}940{,}592{,}356\), center count \(2{,}107{,}599{,}937\), and \(k=617{,}792{,}545\). Its interval for \(u\) is contained in \([-212352662,-212352648]\eta^2/10^9\), from the R639 signed phase formula with its uniform per-side remainder. [Block and lag formulas](inputs/r639-phase.md) · [Native checks and phase enclosure](runs/certificate/stdout)

At the depth-38 suffix, the jets give \(P_{39}\) through degree 39 and zero slope through degree 20 at \(Y\). If \([u_-,u_+]\) is the precise interval used in the replay, the phase-square term is at most \((1/4+E)u_-^2/2\). The combined slope, transfer, and analytic tail cost is bounded by
\[
768(\eta/r)^{21}|u_-|+9\cdot3^{38}\eta^{40}+6(\eta/r)^{40}.
\]
The lower curvature and the same cost certify that \(D-P_{39}>0\) for this witness. Adding the exact increment for \(P_{38}\) and rounding up gives the upper endpoints. The compatible signed score is positive, so the losses agree on this witness. [C39 jets](inputs/c39-jets.json) · [Transfer and tails](inputs/r635-geometry.md#uniform-control-at-depth-38)

## Replay

Run `python3 -I -B certify.py` with Python 3.11 or later from this directory. The certificate hashes the exact retained inputs before using them. Successful runs retain the invocation, stdin, stdout, stderr, source snapshot and exit. The initial run used the archived certificate's original input directory layout and failed to locate the pinned model. Its capture and source snapshot are also retained. Root owns tracked delivery. Book validation uses hosted CI and Pages. [Input provenance](inputs/provenance.json) · [First successful run](runs/certificate) · [Repeat run](runs/replay) · [Initial run](runs/failed-input-root)
