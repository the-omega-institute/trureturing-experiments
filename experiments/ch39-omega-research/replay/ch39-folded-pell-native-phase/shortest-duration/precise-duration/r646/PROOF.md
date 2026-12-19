# Lower bounds for the fixed-defect duration budget

Use the pinned seed \(ww^{\mathsf T}/10\) for \(w=(2,1,1,-2)^{\mathsf T}\), the reader \(B=ZZ+ZX+XZ-XX\), and the 64 native addresses at revision 33b070763fe518b562f133e8d4abe9b2ea54f734. Each gate acts chronologically on the left and uses the same retention \(1-\eta\) before normalized squaring. Here \(\eta=2^{-30}\), \(n=6{,}940{,}592{,}359\), and the error is \(|D-P_d(\eta)|\), where \(d\in\{38,39\}\) and \(D\) is either the signed or absolute loss. [Pinned model](inputs/r645/inputs/pinned-model.lean)

Let \(b_n\) be the least error among length-\(n\) words and \(b_{<n}\) the least error among shorter words, including the empty word. For either loss, the exact shape of the minimum-duration budget interval is \([b_n,b_{<n})\) by finiteness and inclusive acceptance. The R645 endpoint replay reproduced stdin, stdout, stderr and exit byte for byte. Its all-word count guard, transfer error and curvature estimate suffice for its claimed strict bounds. The proof below uses the sign of the shorter-word phase displacement, its suffix, and a sharper lag enclosure. It also improves the rational separation at length \(n\). [R645 proof](inputs/r645/EVIDENCE.md) · [R645 replay](runs/r645-replay/stdout)

| Error minimum | Strict lower bound | Inherited strict upper bound |
| --- | ---: | ---: |
| \(b_n\), degree 38 | \(2^{-(1989\cdot2^{n-4}+2379)}\) | \(3443\cdot2^{-200}\) |
| \(b_n\), degree 39 | \(2^{-(1989\cdot2^{n-4}+2439)}\) | \(3443\cdot2^{-200}\) |
| \(b_{<n}\), either degree | \(56367047507451\,\eta^4/10^{16}\) | \(5636707633\,\eta^4/10^{12}\) |

In particular, the common certified closed duration interval is \([3443\cdot2^{-200},\,56367047507451\,\eta^4/10^{16}]\). At budgets at most \(3443\cdot2^{-200}\), every accepted length-\(n\) word has \(m=2{,}107{,}599{,}938\) center rows. It ends in \(01021\), \(11021\) or \(21021\) up to interchanging the two side labels. It has \(|y-Y_{20}|<163\eta^3/1000\) and an integer lag in the table below. The table applies to either loss and either degree. [Exact certificate](runs/certificate-final/stdout)

| Lag \(J\) | Error lower bound in units \(2^{-200}\) |
| ---: | ---: |
| 4,509,604,103 | 221 |
| 4,509,604,104 | Use the strict integral bound above |
| 4,509,604,105 | 77 |
| 4,509,604,106 | 2923 |

## Signed phase intervals

Use the R639 unit-trace chart with plus and minus traces \(p,q\), plus coordinates \(U,V\) and minus imbalance \(T\). Write \(y=\log(V/U)\) and \(t=T/V\). Let \(e_j=1,-1,0\) on rows \(0,1,2\), and \(e_j=0\) at indices \(j\le0\). For \(N\) rows with \(m\) centers, set \(s=N-m\), \(k=N-3m\) and \(J=\sum_j e_je_{j-1}\). Define \(H=\log(4/3)\), \(\ell=\log((1-\eta/2)/(1-\eta))\) and \(\Delta=\log((1-\eta/2)^2/(1-\eta))\). The phase takes the form
\[
 y=-H+k\ell+m\Delta+J\eta^3/8+Q_4\eta^4/32+\mathcal E,\qquad
 |\mathcal E|\le5s\eta^5,
\]
where
\[
 Q_4=6J+\sum_{j:\ e_je_{j-1}e_{j-2}\ne0}
 \left((1+V_{j-3}^2)e_je_{j-1}+2e_je_{j-2}\right).
\]
The subscript on \(V\) is the cut immediately after that many rows. The estimate permits arbitrary chronological row orders. [R639 row recurrences](inputs/r645/inputs/r639-phase.md) · [R644 remainder estimates](inputs/r645/inputs/r644-evidence.md)

For the expansion, consider a side preceded by signs \(a=e_{j-1}\) and \(b=e_{j-2}\). If \(a=0\), the previous center has \(|t_{j-1}|\le3\eta^4\) and the correction \(\log(1+e_j\kappa t_{j-1})\) beyond \(\ell\) has magnitude below \(5\eta^5\), with \(\kappa=\eta/(2-\eta)\). This also holds for the seed. For \(a\ne0\) the R644 factors in the update for \(t_{j-1}\) have the expansions
\[
 A=\eta/2+(1/4+\gamma)\eta^2+O(8\eta^3),\qquad
 B=a\eta/2+(a+b)\eta^2/4+O(4\eta^3),
 \quad
 \gamma=\mathbf1_{b\ne0}(1+V_{j-3}^2)/8.
\]
Here \(O(C\eta^h)\) bounds the magnitude by \(C\eta^h\). The only extra case in the factor bounds is \(b=0\). After a center the pinched minus trace stays \(q\), and the minus trace after squaring is at most \(q^2/(1-3\eta)\le 4\eta^4/(1-3\eta)\le3\eta^3\). This uses \(|T|\le q\) in the unit-trace chart and the R639 invariant. At the seed the minus trace is zero. Thus \(|q_{j-2}-\gamma\eta^2|\le3\eta^3\) in every case. The R644 factor bounds give
\[
 \left|t_{j-1}-a\eta^2/4-\bigl(a(1/4+\gamma/2)+b/8\bigr)\eta^3\right|\le8\eta^4 .
\]
Expanding \(\kappa\) and the logarithm with the same scalar remainders gives the displayed \(Q_4\) and the per-side error \(5\eta^5\). Center increments are exact. The replay also compares the quartic interval with all \(3^5\) exact integral chart trajectories of length five. [Scalar remainder checks and trajectories](certify.py)

For a compact enclosure, \(0\le V^2\le1\) and each adjacent side pair contributes at most 3 to \(|Q_4-7J|\). With \(s>0\) there are at most \(s-1\) adjacent side pairs. A second enclosure uses \(r\) side runs, \(f\) side-sign switches within those runs and \(t_3\) triples entirely within runs. Then \(J=s-r-2f\) and \(s-2r\le t_3\le s-r\). At most \(f\) triples have a negative product of their two latest signs. At most \(2f\) triples have a negative product of their first and last signs. Thus \(Q_4\ge6J+3t_3-11f\ge12J-3s\). At least \(\max(0,f-r)\) triples have a switch between their two latest signs, since the first pair of each run is the only adjacent pair omitted. Hence \(Q_4\le 6J+4(s-r)-3\max(0,f-r)\le(22J+8s)/3\). The last inequality follows from \(4r+3\max(0,f-r)\ge4(r+2f)/3\). For a known suffix \(\sigma\), the suffix alone also gives \(J\le s-r_\sigma-2f_\sigma\). The sums for \(Q_4\) allow a narrower interval whenever a class gives bounds on the signed triple counts or the \(V^2\) terms.

## Physical error for a class

Let \(\sigma\) be a side-ending suffix of length \(j\le38\), the reader sign be compatible, and \(u=y-Y_{20}\) range over an interval \(I\subset[-\eta^2,\eta^2]\). Let \([c_-,c_+]\) and \([a_-,a_+]\) enclose \(F_\sigma(\eta,Y_{20})\) and \(F_{\sigma,y}(\eta,Y_{20})\), where \(F_\sigma\) is the matched pure reference. Take \(C_\pm=1/4\pm E\) with the R645 curvature error \(E\). For each \(u\), define \(a_{\rm lo}(u)=a_-\) for \(u\ge0\) and \(a_+\) for \(u<0\). Define \(a_{\rm hi}\) by interchanging the two endpoints. The interval
\[
 \begin{split}
 L&=c_--P_d(\eta)-9\cdot3^j\eta^{j+2}
     +\min_{u\in I}\bigl(a_{\rm lo}(u)u+C_-u^2/2\bigr),\\
 U&=c_+-P_d(\eta)+9\cdot3^j\eta^{j+2}
     +\max_{u\in I}\bigl(a_{\rm hi}(u)u+C_+u^2/2\bigr)
 \end{split}
\]
contains \(D-P_d(\eta)\), by the curvature and equal-terminal-phase transfer bounds. Its error lower bound is \(\max(0,L,-U)\). The extrema need only the sign-split endpoints and the lower quadratic's vertex when it lies in the interval. Thus a class can combine a count and lag interval with the suffix bounds, or use any separately certified terminal phase interval. For \(|u|\ge\eta^2\) the R642 clipped envelope gives \(D-P_d\ge\eta^4/32-4096\eta^7\). Incompatible signed pullbacks have \(D>1/5\), and lengths at most four have the compatible floor \(1/1000\). In the absolute case use the sign of the terminal score. [Transfer and curvature](inputs/r645/inputs/r635-geometry.md#uniform-control-at-depth-38) · [R645 curvature correction](inputs/r645/EVIDENCE.md#matched-derivatives-near-the-phase-center) · [R642 all-word coverage](inputs/r645/inputs/r642-envelope.md)

The replay encloses the matched pure loss with outward-rounded rational arithmetic. It brackets the pure inlet ratio by checking terminal-ratio signs against a rational exponential enclosure and propagates the entire bracket through the row maps. The bracket is inside the R635 unique matched inlet disk. The two losses at \(Y_{20}\pm h\), with \(h=2^{-180}\), enclose the centered difference quotient. Adding \(3h/16\) in each direction bounds the slope error by the curvature bound \(3/8\). Reflection exchanges rows 0 and 1 and changes the sign of \(T\), preserving the matched reference and its error bounds.

At lengths below \(n\), the R644 count cuts put \(k\ne617{,}792{,}545\) outside the local interval. For the remaining \(k\), the center count is at most \(m-1\). For each five-row suffix, the upper displacement derived from \(J\le s-r_\sigma-2f_\sigma\) and \(|Q_4-7J|\le3(s-1)\) increases with the center count at fixed \(k\). Its maximum at \(m-1\) is negative. The signed quadratic test on that negative phase interval gives the new lower bound on \(b_{<n}\).

At length \(n\) and budget at most \(3443\cdot2^{-200}\), the R642 count and reader conditions apply. The suffix test removes every class outside the three specified length-five endings and their reflections. Their nine depth-six extensions give the phase exclusion \(|u|<163\eta^3/1000\). Inverting the two affine lag bounds and intersecting the results leaves the four listed integers. Applying the same error formula at each lag gives the table. These are necessary conditions for acceptance. Their remaining classes leave the exact least budget and the global fixed-retention crossing open.

## Strict separation for every length-\(n\) word

Use integral coordinates in the pulled-back chart,
\[
 C(p,q,U,V,T)=
 \begin{pmatrix}
 p+V&U&0&0\\ U&p-V&0&0\\0&0&q+T&0\\0&0&0&q-T
 \end{pmatrix},
 \qquad
 \left((p+q)/2,(p-q)/2,U/2,(V+T)/2,(V-T)/2\right)\in\mathbb Z^5 .
\]
The seed can be represented by \((10,0,8,6,0)\) in the coordinates of \(C\). Each row pinching projection preserves the displayed lattice. A center preserves \(p,q,U\) and kills \(V,T\). A side projects \(p,q\) to their common mean, kills \(U\) and projects \(V,T\) to \((V+eT,T+eV)/2\). Squaring preserves the lattice by direct substitution. Thus the pinch times \(2^{30}\), followed by squaring, stays integral. Dividing by the positive gcd of lattice coordinates preserves the normalized state. If \(A=\operatorname{tr}(C)/4\), positive semidefiniteness gives \(A'\le2^{62}A^2\) before any gcd reduction. The replay checks the three projection identities against the pinned matrices and enumerates the \(3^5\) abstract row prefixes, reducing at each step. Their maximum quarter-trace is strictly below \(2^{1927}\). This yields
\[
 A_n < 2^{1989\cdot2^{n-5}-62}.
\]

For a compatible signed reader the unnormalized score numerator is \(z=U+V\in\mathbb Z\) in the representation \(S=z/A_n\). Write \(1-P_d=a_d/h_d\) in lowest terms. For the two degrees the denominators are \(2^{1251}\) and \(2^{1281}\), respectively. Since \(a_d>0\) and \(\sqrt8\) is irrational, \(8a_d^2A_n^2-h_d^2z^2\) is a nonzero multiple of 8. Rationalizing the difference between \(a_d/h_d\) and \(z/(\sqrt8 A_n)\), whose sum is strictly below 2, gives \(|D-P_d|>1/(2h_d^2A_n^2)\). The incompatible cases already obey the stronger reader floor. The same argument can use any verified quarter-trace bound at a prescribed prefix.

## Replay

Run `python3 -I -B certify.py` from this directory. The local evidence includes the exact archived R645 inputs, the rerun of R645, the certificate source, invocation, empty stdin, stdout, stderr and exit, and evidence checksums. The inherited upper bounds come from R644–R645. This replay uses finite row and interval arithmetic in the isolated target. Root owns tracked delivery, and book validation uses hosted CI and Pages. [R644 budget proof](inputs/r645/inputs/r644-evidence.md) · [Final replay](runs/certificate-final) · [Evidence hashes](evidence.sha256)
