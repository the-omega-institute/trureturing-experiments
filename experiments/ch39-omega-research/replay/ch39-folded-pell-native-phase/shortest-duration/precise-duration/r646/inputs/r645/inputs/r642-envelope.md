# Physical-loss phase envelope and shortest native duration

Keep the seed \(ww^{\mathsf T}/10\), \(w=(2,1,1,-2)^{\mathsf T}\), reader \(B=ZZ+ZX+XZ-XX\), and 64 native gates from trureturing revision \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\). Each chronological gate acts on the left. Each step uses the same retention \(1-\eta\), followed by normalized squaring. In the pulled-back row chart the terminal phase is \(y=\log(V/U)\). With physical score \(S\), the losses are \(D_+=1-S/(2\sqrt2)\) and \(D_{\rm abs}=1-|S|/(2\sqrt2)\). Let \(P_{38},P_{39}\) and \(Y=Y_{20}\) be the archived exact loss and phase polynomials. [Pinned model](inputs/r641/inputs/r640/originals/r639/pell-shortest-audit/inputs/pinned-model.lean) · [C39 polynomial and phase coefficients](inputs/r641/inputs/r640/originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/C39-jets/stdout)

For every finite native word, either loss, and \(0\le\eta\le2^{-30}\),
\[
 D\ \ge\ P_{39}(\eta)-4096\eta^7+
       \frac1{32}\min\{(y-Y(\eta))^2,\,2^{-26}\}.
 \tag{1}
\]
This implies the same lower envelope about \(P_{38}\), since \(P_{39}-P_{38}=C_{39}\eta^{39}\) with \(C_{39}>0\).

At \(\eta=2^{-30}\), the minimum length satisfying the closed physical window \(|D-P_d(\eta)|\le b\) is **6,940,592,359** for each \(d=38,39\), either loss, and every \(b\in[2^{-56}\eta^4,\,2^{-11}\eta^4]\). All accepted words of that length have \(2{,}107{,}599{,}938\) centers. In the parametrization \(b=M\eta^{d+1}\), the ranges are \([2^{994},2^{1039}]\) for C38 and \([2^{1024},2^{1069}]\) for C39. [Exact certificate](runs/envelope-verified/stdout)

## Coverage of the reader and phase cases

In unit trace let \(q\) be the minus trace, \(b_+\) the smaller plus eigenvalue, \(R_+=1-2b_+-q=\sqrt{U^2+V^2}\), and \(z=\tanh(y/2)\). The pinned chart has \(U,V>0\), \(R_+\le1-q\), and \(b_++q\le2\eta^2\) for every prefix. The full 576-product graph verifies chronological row labels and the signed reader cases. For absolute loss choose the sign of the terminal score, with either sign allowed at zero. A compatible signed pullback is \(B\) in the pulled-back frame, with \(D=1-R_+/\sqrt{1+z^2}\). Sign-compatible endpoints always have a last row on one of the two sides.

Every incompatible signed pullback has plus contribution at most \(2(1-q)\). For 1,088 signed products the plus block satisfies the matrix bound \(\preceq 2I\). The remaining 48 incompatible plus blocks have the form \(\left(\begin{smallmatrix}a&b\\b&-a\end{smallmatrix}\right)\) with \(|a|=|b|=2\) and \(a+b\le0\). Their plus contribution is \(aV+bU\le 2R_+\) by positivity of \(U,V\). The conjugate reader's minus block has norm at most \(2\sqrt2\), so the total normalized score is at most \(1/\sqrt2+q<4/5\). This gives \(D>1/5\).

Put \(\epsilon=2^{-12}\) and \(r=2^{-16}\). A compatible word with at most four rows has \(V/U\le(3/4)/(1-4\eta)\le6/7\), so \(D\ge1-13/\sqrt{170}>1/1000\). For \(|y|\ge\epsilon\), the compatible formula gives \(D\ge\epsilon^2/64\) using \(|z|\ge\epsilon/4\) and \(1-(1+z^2)^{-1/2}\ge z^2/4\). Each of these floors implies (1) since the coefficient sum bounds \(P_{39}\) above by \(\epsilon^2/128\) and the clipped quadratic is at most \(\epsilon^2/128\). These cases also cover \(\eta=0\), where the pulled-back state stays at the seed. [Mass and phase invariants](inputs/r641/inputs/r640/originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/R620-invariants.md) · [Exact graph checks](certify.py)

## Five-row reference comparison

For the remaining words let \(s\) be the last five chronological rows. The matched pure reference \(F_s(\eta,y)\) starts with a pure positive plus state and is evaluated at the same terminal phase. R635's transfer, real curvature and complex bounds apply to every row sequence of length at most 38 within their stated boxes. At depth five and \(0<\eta\le2^{-30}\) they give
\[
 |D-F_s(\eta,y)|\le 2187\eta^7,\qquad
 \tfrac18\le F_{s,yy}\le\tfrac38\quad (|y|\le \epsilon).
\]
The complex bound is \(|F_s|\le3\) on \(|\eta|\le r,\ |y|\le1/64\). The rational coefficient sum gives \(|Y|\le\epsilon/2\) for \(|\eta|\le r\). A \(y\)-circle of radius \(1/128\) about \(Y\) stays inside that disk, so \(|F_{s,y}(\eta,Y)|\le384\) there. [R635 uniform transfer and analytic bounds](inputs/r641/inputs/r640/originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/R635-C39-lower.md#uniform-control-at-depth-38)

Define \(A_s(\eta)=F_s(\eta,Y(\eta))-8F_{s,y}(\eta,Y(\eta))^2\). Taylor's theorem about \(Y(\eta)\), followed by \(au+u^2/32\ge-8a^2\) with \(a=F_{s,y}(\eta,Y)\) and \(u=y-Y(\eta)\), gives
\[
 D\ \ge\ A_s(\eta)+\frac{u^2}{32}-2187\eta^7 .
 \tag{2}
\]
The phase displacement persists with a single center \(Y\) across all suffixes.

The replay computes \(A_s-P_{39}\) through degree 16 in \(\eta\) for every five-row suffix ending in 1. Interchanging rows 0 and 1 and sending the minus imbalance \(T\) to \(-T\) preserves the matched phase and loss, which covers all 162 side-ending suffixes. The formal Newton procedure matches the inlet ratio \(z_0\) to terminal \(\tanh(Y/2)\). The initial phase Jacobian at zero defect is one. Differentiating the row formulas in \(z_0\) gives the terminal slope by dividing the loss derivative by the terminal \(z\) derivative and multiplying by \((1-z^2)/2\). The replay checks the full truncated terminal phase, loss and both inlet derivatives in plus-half-trace and axis-sum normalizations. [Exact recurrence and arithmetic](certify.py)

Write \(p_{s,j}=[\eta^j](A_s-P_{39})\) and \(\eta_0=2^{-30}\). The 81 representatives have first nonzero degrees \(3,4,5,6,7\) with counts \(54,9,12,4,2\). For each first nonzero degree \(j<7\) the replay verifies
\[
 p_{s,j}>\sum_{i=j+1}^{16}\max(0,-p_{s,i})\eta_0^{i-j}.
\]
Thus its truncation is nonnegative on the entire interval. For the two other suffixes it bounds the truncation below by \(-E_s\eta^7\), where \(E_s=\sum_{i=7}^{16}\max(0,-p_{s,i})\eta_0^{i-7}\). The largest \(E_s\) is less than \(61036/10^9\). The negative degree-seven coefficient for \(01021\) is \(-1/16384\), so the argument keeps the shallow truncation deficit.

On the \(\eta\)-circle of radius \(r\), \(|A_s|\le3+8\cdot384^2\). Its tail after degree 16 is at most \(2(3+8\cdot384^2)r^{-17}\eta^{17}\) by Cauchy and \(\eta\le r/2\). Dividing by \(\eta^7\) gives a bound of \(1179651/134217728\). The omitted part of the finite \(P_{39}\) contributes less than \(10^{-9}\) in these units. For each suffix the sum of these errors, \(E_s\) and the transfer constant 2187 lies below 4096. Equation (2) and the floors prove (1). [Per-suffix bounds and constants](runs/envelope-verified/stdout)

## Duration at the dyadic defect

At \(\eta=2^{-30}\) any word in a window of budget at most \(\eta^4/2048\) satisfies \(D-P_{39}\le\eta^4/2048\) for either center polynomial. Since \(32(2^{-11}+4096\eta^3)<1/49\) and \(\eta^2/7<\epsilon/2\), (1) forces \(|y-Y|<\eta^2/7\). The exact rational evaluation of \(Y\) gives \(|Y|+\eta^2/7<\eta^2/5\). Thus R641's all-word phase count exclusion applies to the physical window. Its cap at \(n_*=6{,}940{,}592{,}359\) permits only \(k=617{,}792{,}545\) and \(m=2{,}107{,}599{,}938\), where \(m\) counts centers and \(k=n-3m\). The subcases \(k<Q\), \(k>Q\), and \(k=Q,\ m<m_*\), with \(Q=\lfloor\log(4/3)/\log((1-\eta/2)/(1-\eta))\rfloor\), lie strictly outside the closed phase band. In particular the last subcase has \(y/\eta^2\le-212352639/10^9\). [R639 signed phase estimate](inputs/r641/inputs/r640/originals/r639/pell-shortest-audit/AUDIT.md#signed-phase-estimate) · [R641 exact count guard](inputs/r641/AUDIT.md#exact-phase-guard)

To attain \(n_*\), use the original R641 near witness. Chronologically it is \(C_{2107599937} A^{2335649131} F^{80847060} W\), where \(A=(0,10)\), \(F=(1,26)\), \(C_j=(11) A^{(j-1)/2}(16)\), and \(W=(0,0,0)(8)^{34}(1,37)\). The matrix checks give positive reader compatibility and the C39-winning depth-38 suffix. Its phase \(y\) lies in \([-7,7]\eta^2/10^9\). For \(v\) the maximum distance from the phase enclosure endpoints to \(Y\), the matched jet, curvature and transfer give
\[
 D-P_{39}\le \tfrac3{16}v^2+768(\eta/r)^{21}v
                         +9\cdot3^{38}\eta^{40}+6(\eta/r)^{40}.
\]
Adding \(C_{39}\eta^{39}\) bounds \(D-P_{38}\) as well. The replay bounds both excesses above by \(11\cdot2^{-60}\eta^4 <2^{-56}\eta^4\). The all-word lower bound gives \(D-P_d\ge-4096\eta^7\) and \(4096\eta^7<2^{-56}\eta^4\). The witness therefore attains the claimed minimum even at the lower endpoint of the budget interval. The R641 alternate still fails both physical windows throughout this interval despite its phase being inside the necessary band. [R641 witness and alternate](inputs/r641/AUDIT.md#physical-loss-propagation-check) · [Exact duration checks](runs/envelope-verified/stdout)

## Scope and replay

Equation (1) is uniform in word length and over its stated real defect interval. Its error is \(O(\eta^7)\), so coefficient-order phase localization in much narrower C38 or C39 windows still uses the eventual small-defect results. The exact physical duration here covers the stated dyadic point and budget interval. The minimum outside that interval and the global fixed-retention crossing remain open.

From this directory run the standard-library replay with Python 3.11 or later.

    python3 -I -B certify.py

The replay verifies 41 retained source hashes and runs the graph, suffix, and duration computations. Fresh runs reproduce the R635 interval and geometry bounds and the R641 phase and matched-loss guard byte for byte in stdout, stderr and exit. The signed-reader check uses the positive chart coordinates for the 48 incompatible cases whose plus blocks do not satisfy the matrix bound. [Input provenance](inputs/origins.json) · [Envelope replay records](runs/envelope-verified) · [R635 bounds replay](runs/r635-bounds) · [R641 guard replay](runs/r641-guard)

The experiment belongs in the chapter 39 research area of the-omega-institute/trureturing-experiments under the shortest-duration replay. Root owns tracked delivery. Book verification stays with hosted CI and Pages.

Evidence appraisal used Timothy Kassis, Vinayak Agarwal, Yuhuan He, Darshil Patel and Aubrey M. Brueckner (2026), *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [arXiv](https://arxiv.org/abs/2609.00065)
