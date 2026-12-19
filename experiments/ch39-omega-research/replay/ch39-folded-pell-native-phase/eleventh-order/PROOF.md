# Eleventh-order minimum in the fixed Pell laboratory

For the signed and absolute losses, let (m(\eta)=\inf_{w\text{ finite}}D(w,\eta)). Then
\[
m(\eta)=P_{10}(\eta)+\frac{908470699}{536870912}\eta^{11}+O(\eta^{12})\qquad(\eta\downarrow0).
\]
Here (P_{10}) is the approved tenth-order polynomial
\[
P_{10}(\eta)=\frac7{32}\eta^2+\frac{19}{64}\eta^3+\frac{621}{2048}\eta^4
+\frac{2269}{8192}\eta^5+\frac{15985}{65536}\eta^6+\frac{8147}{32768}\eta^7
+\frac{1436639}{4194304}\eta^8+\frac{19062249}{33554432}\eta^9+\frac{131665715}{134217728}\eta^{10}.
\]
The lower estimate is uniform over all finite words, including the empty word. In particular, for sufficiently small positive \(\eta\), every finite word has \(D(w,\eta)-P_{10}(\eta)\ge(908470699/1073741824)\eta^{11}\). The matching upper estimate uses positive-reader words of length \(O(\eta^{-1})\) for every sufficiently small real \(\eta>0\). The model uses the seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), reader \(B=E_{02}+E_{21}+E_{20}-E_{12}\), shared retention \(1-\eta\), and the 64 pinned chronological gates at commit `33b070763fe518b562f133e8d4abe9b2ea54f734`. [Approved lower comparison][lower] · [Approved finite construction][upper]

## Restrict the lower comparison to ten rows

Write \(P_9\) for the degree-nine truncation. The R592 lower analysis applies on \(D\le P_9+2\eta^{10}\). There the reader is \(+B\) for signed loss and \(\pm B\) for absolute loss. In either case
\[
D=1-(1-q-2b)F(y),\quad F(y)=\frac{1+e^y}{\sqrt{2(1+e^{2y})}},\quad
y=\frac3{16}\eta^3+\frac{15}{64}\eta^4+z\eta^5,\qquad |z|\le C_0.
\]
The variables \(\mu=(b,q,t)\) are the smaller plus-block eigenvalue, the minus-block trace and the minus-block imbalance. They are \(O(\eta^2)\) at every depth by the pinned model's dominant-eigenvalue invariant. Since \(y=\log(v/u)\), the seed angle is \(-\log(4/3)\). Each increment has absolute value at most \(-\log(1-\eta)\). Therefore the window contains only words of length \(\Omega(\eta^{-1})\) for small \(\eta\), and the last ten rows have all angles \(O(\eta)\). [R592 geometry and localization][lower]

Restrict further to \(D\le P_{10}+2\eta^{11}\), which lies in the R592 window for sufficiently small \(\eta\). From the R592 nine-row analysis, with \(z_0=301/2048\),
\[
D=P_9+\eta^{10}\left(A_\sigma^{(10)}+\tfrac18(z-z_0)^2\right)+O(\eta^{11})
\]
uniformly there. The tenth-order gaps imply that \(\sigma\) must be one of `001010120`, `010101021`, `101010120`, `110101021`. Indeed each of the other eight entries exceeds the minimum by a fixed positive amount and the square is nonnegative. It follows that precisely the three one-row extensions of each of these four suffixes suffice for the next comparison. [R592 nine-row table][lower]

For each ten-row suffix, start a pure reference at an inlet angle giving the actual terminal angle. At \(\eta=0\) the terminal angle map for pure inlets is the identity. Its analytic local inverse produces a pure reference with all angles \(O(\eta)\). Both trajectories lie on a common convex box around the pure Bell point, with masses \(O(\eta^2)\), and with \(v\), the plus radius after pinching, and the trace normalizer bounded below. The squared normalized minor coordinates are
\[
\mu'=\frac{1}{Z}\left(\widetilde b^2,\frac{\widetilde q^2+\widetilde t^2}{2},\widetilde q\widetilde t\right).
\]
The pinched minors have size \(O(\eta)\), bounded mass derivatives and angle derivatives \(O(\eta)\), since with \(\eta=0\) they equal the inlet masses. The resulting mass update has derivatives \(O(\eta)\) in mass and \(O(\eta^2)\) in angle on the box. A side increment is \(\log(a/c)+\log(1+s\eta t/(2av))\) with \(s=\pm1\), \(a=1-\eta/2\), \(c=1-\eta\). Its corresponding derivatives are \(O(\eta)\) and \(O(\eta^3)\) by the bound on \(t\). The center increment is \(\log c\).

With \(M_i,Y_i\) the maxima of the mass and angle discrepancies from step \(i\) onward, the common terminal angle gives \(Y_i\le C\eta M_i+C\eta^3Y_i\) by summing at most ten increments backward. Forward mass summation gives \(M_i\le\|\delta\mu_i\|+C\eta M_i+C\eta^2Y_i\). After absorption, \(M_i=O(\|\delta\mu_i\|)\) and \(Y_i=O(\eta\|\delta\mu_i\|)\), so the one-step mass estimate gives \(\|\delta\mu_{i+1}\|\le C'\eta\|\delta\mu_i\|\). Ten steps contract the initial \(O(\eta^2)\) discrepancy to \(O(\eta^{12})\). At equal terminal angles the loss discrepancy is \(F(y)(\delta q+2\delta b)\) and has that same order. The constants are independent of the earlier prefix. As an exact control, adding inlet \((b,q,\sqrt2t)=\eta^2(1/5,1/7,1/11)\) at matched phase changes the nine-row `010101021` reference by \(\eta^{11}/327680\) through degree eleven and the ten-row `0010101021` reference by zero through degree eleven. [Exact control](replay/jets.stdout)

## Exact coefficient and uniform lower bound

Two rational recurrences compute the pure-reference loss through degree eleven. The first iterates normalized minor masses and direction \(x=(v-u)/(v+u)\), and matches the terminal \(x=\tanh(y/2)\). The second iterates the unnormalized block square in \((p,q,U,V,T)=(p,q,\sqrt2u,\sqrt2v,\sqrt2t)\). Use a rational inlet parametrization \((U,V)=(1-2h-h^2,1+2h-h^2)/(1+h^2)\) with \(p=1,q=T=0\). The homogeneous pinches use the block trace \(p+q\) for the isotropic trace increment \(\eta(p+q)/2\) on each side. The square sends the pinched tuple to
\[
\left(\frac{p^2+(U^2+V^2)/2}{2},\frac{q^2+T^2/2}{2},pU,pV,qT\right).
\]
Match the residual \(V-e^yU\) degree by degree by adjusting the inlet \(h\). Its \(h\)-derivative is \(4\) at \(\eta=0,h=0\), so each correction is unique, and the checker substitutes the final inlet to verify the residual through degree eleven. At the endpoint the loss is \(1-(U+V)/(2(p+q))\). The two recurrences agree on all coefficients including the polynomial dependence on \(z\). Analyticity on a common neighborhood for the bounded \(z\) interval gives a uniform Taylor remainder. The ten-row transfer therefore gives the actual word expansion
\[
D=P_{10}+\tfrac{\eta^{10}}8(z-z_0)^2+\eta^{11}\bigl(A_\tau+\alpha(z-z_0)\bigr)+O(\eta^{12}),
\qquad \alpha=-\tfrac{253}{8192},
\]
where \(\tau\) is the last ten rows. [Checker](verify_eleventh.py) · [Exact output](replay/jets.stdout)

| Ten-row suffixes | \(536870912 A_\tau\) |
| --- | ---: |
| `0010101021`, `0101010120`, `1010101021`, `1101010120` | 908470699 |
| `2010101021`, `2101010120` | 908471083 |
| `0001010120`, `0110101021`, `1001010120`, `1110101021` | 908505515 |
| `2001010120`, `2110101021` | 908505899 |

Completing the square in \(d=z-z_0\) gives \(d^2/8+\alpha\eta d=(d+4\alpha\eta)^2/8-2\alpha^2\eta^2\). This yields the lower estimate \(D\ge P_{10}+\eta^{11}\min_\tau A_\tau-O(\eta^{12})\) throughout the window. Outside it, the same bound follows from \(2>\min_\tau A_\tau\). For any fixed \(K\), a word with \(D\le P_{10}+\min A_\tau\,\eta^{11}+K\eta^{12}\) must have a minimizing ten-row suffix and \(z-z_0=O(\eta)\). The finite positive gaps and the completed square give both conclusions.

## Matching finite words

Use the R591 construction independently checked in R592. After the identity-product prefix blocks, append the chronological addresses \((0,0,0,8,8,8,8,8,8,1,37)\). They give the positive-reader tail `00010101021`, whose ten-row ending `0010101021` attains the minimum in the table. The exact tail trace was replayed from the pinned matrices. [Native fold](replay/native.stdout) · [R592 construction][upper]

R592 gives the uniform angle \(y=y_*+O(\eta^6)\) with \(y_*=(3/16)\eta^3+(15/64)\eta^4+(301/2048)\eta^5\). Its coarse-to-medium bracket leaves a phase shortfall between \(\eta^4/64\) and \((17/64)\eta^4+O(\eta^5)\), uniformly inside the fine reserve's range, whose width is at least \((16/51)\eta^4-O(\eta^5)\). Adjacent exchanges within the fine reserve give a bracket of width \(O(\eta^6)\). The bounds use uniform compact-angle tracking and bounded floor errors, so they apply also at fractional phase resets, both parities of the center-count switch and coinciding reserve floors. This gives \(z-z_0=O(\eta)\). In the expanded loss the phase square and its linear correction both cost \(O(\eta^{12})\), which proves the matching upper bound. The word length and positive reader from the construction give the stated \(O(\eta^{-1})\) bound and agreement of the two loss conventions. [Phase construction and margins][upper]

## Evidence and scope

The exact and native replays record their working directories, argument vectors, input hashes, stdout, stderr and exits. Both exited zero with empty stderr. The native replay checks seven retained address words at 110 digits against direct \(4\times4\) gate conjugation, pinching and normalized squaring. The sample includes a phase reset, an approach to a reset, both sides of a center-count jump and both sides of a simultaneous reserve-count switch including equality. The uniform claim follows from the proof and the inherited phase bounds. The global crossing, fixed-retention attainment, certified numerical cutoff and shortest passing lengths remain open. Root owns publication and Book checks use hosted CI. [Replay commands and checksums](evidence.json)

The exact calculation used the SymPy workflow from Timothy Kassis, Vinayak Agarwal, Yuhuan He, Darshil Patel and Aubrey M. Brueckner (2026), *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [arXiv](https://arxiv.org/abs/2609.00065)

[lower]: ../../sshx-r592-tenth-proof-and-model-structure.hgCpAW7v/tenth-order-lower-independent/REVIEW.md
[upper]: ../../sshx-r592-tenth-proof-and-model-structure.hgCpAW7v/tenth-order-upper-independent/REVIEW.md
