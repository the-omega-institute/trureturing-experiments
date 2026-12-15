# Uniform degree-38 Pell lower bound

Fix the R633 model at revision \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\). It uses seed \(ww^{\mathsf T}/10\), \(w=(2,1,1,-2)^{\mathsf T}\), reader \(B=ZZ+ZX+XZ-XX\), the pinned 64 addresses, and retention \(1-\eta\) shared across normalized squares. For both losses \(D_+=1-S/(2\sqrt2)\) and \(D_{\rm abs}=1-|S|/(2\sqrt2)\), every finite native word satisfies
\[
 D\ \ge P_{38}(\eta)-K_{38}\eta^{39},\qquad
 P_{38}=P_{37}+\frac{47874110822378326792163292602962895571851}{2^{111}}\eta^{38},
\]
for \(0\le\eta\le\eta_*=(2^{30}38^2 124^{38})^{-1}\), with \(K_{38}=9\cdot3^{37}+(6+768^2)2^{624}\). The degree-38 term is sharp along a sequence of positive defects for both losses. A uniform upper bound and the global fixed-retention crossing are separate open claims in this certificate. [All 39 coefficients](coefficients.json) · [R633 C37](../../sshx-r633-finite-gates-and-depth804.x1jVD9tP/c37-uniform-lower/PROOF.md) · [Pinned model](replay/inputs/pinned.lean)

## Exact matched coefficients and phase controls

Use chronological sides \(0,1\) with signs \(+,-\) and center \(2\). Let \(F_s(\eta,y)\) be the loss for suffix \(s\) from a pure positive-plus inlet matched to terminal phase \(y=\log(V/U)\). Write \(z=\tanh(y/2)\). The two rational calculations use normalizers \(h=(U+V)/2\) and the plus half-trace, respectively. In the first chart set \(h=1\), \(k=(V-U)/2=z\). Pure inlets are parameterized by \(p=(1+t^2)/(1-t^2)\), \(k=2t/(1-t^2)\), \(q=T=0\). Pinch using the side or center map and square via
\[
 (p,h,k,q,T)\longmapsto(p^2+h^2+k^2,\,2ph,\,2pk,\,q^2+T^2/2,\,2qT).
\]
The readout is \(1-h/(p+q)\). In the second chart the inlet parameter is \(z\) itself and the pure plus radius is one at plus half-trace one. The outward phase Jacobians at \(\eta=0\), expressed in \(z\), are 2 and 1. Each calculation matches the phase by formal Newton iteration through degree 20 and obtains the terminal \(y\)-gradient by the chain rule. [Two row implementations](replay/inputs/order37.py) · [Plus half-trace chart and pinned matrix check](replay/inputs/native-graph.py) · [Exact matching](replay/check_jets.py)

Every one of the twelve three-symbol prepends to the four R633 winners reproduces \(P_{37}\) at \(Y_{19}\), the R633 critical phase polynomial. All four parents also reproduce their *individual* archived degree-38 loss values and their R633 slope jets. The two calculations agree for both slopes and losses. The slope vanishes through degree 19, and its common degree-20 coefficient on the parents and children is
\[
 a_{20}=-25673557152472516815/2^{56}.
\]
The omitted inlet terms are \(O(\eta^{21})\). The inlet slope at the match is \(O(\eta^{20})\), and curvature is bounded, so a computed loss through degree 40 is valid at \(Y_{19}\). The same argument at \(Y_{18}\) and \(Y_{19}\pm\eta^{19}\), with inlet slope \(O(\eta^{19})\), gives validity through degree 39.

The exact controls on the first sorted winner give the archived shift \(-2a_{19}^2\) at degree 38 from \(Y_{18}\) to \(Y_{19}\), with \(a_{19}=-3581934069476467037/2^{54}\). Each offset \(Y_{19}\pm\eta^{19}\) adds \(1/8\) at degree 38. Recenter at \(Y_{20}=Y_{19}-4a_{20}\eta^{20}\). The replay checks that the gradient now vanishes through degree 20 and the first loss change is \(-2a_{20}^2\) at degree 40. Each \(Y_{20}\pm\eta^{20}\) adds \(1/8\) there. The zero-defect loss is \(1-(1+\tanh^2(y/2))^{-1/2}\), with second derivative \(1/4\) at the origin. The curvature estimate below places the local minimizer \(O(\eta^{20})\) from \(Y_{19}\) for each tested suffix, so its optimized value has the same coefficients through degree 39. [Phase coefficients and controls](coefficients.json) · [Full fixed-phase replay](replay/jets/stdout)

| Degree-38 gap | Count | Prepend and parent |
|---|---:|---|
| \(0\) | 4 | Side, opposite first two sides in the parent |
| \(3/2^{76}\) | 2 | Center, opposite first two sides in the parent |
| \(262141/2^{72}\) | 4 | Side, same first two sides in the parent |
| \(4194259/2^{76}\) | 2 | Center, same first two sides in the parent |

## Independent gap calculation

At equal terminal phase the leading inlet mass from a pure predecessor is \((b,q,T)=(1/64,3/16,\pm1/4)\eta^2\) for a side and \((1/16,0,0)\eta^2\) for a center. The matched phase term in each shared row is \(O(\eta^3\|\delta(b,q,T)\|_\infty)\) by the transfer estimate below. The linear mass derivative multiplies \(b\) by \(\eta/4\) on a side and \(\eta/2\) at a center. The center kills the leading \(q,T\) discrepancy. There are 35 sides and one center in a parent, and the readout weights \(b\) by 2. Thus the two degree-38 increments are \(2^{-76}\) and \(2^{-74}\), and their difference \(3/2^{76}\) certifies the first positive gap independently of the full loss jets.

For the same-side versus opposite-side parents, start at the entrance to the 33 common alternating sides. After the free first side the reflected inlets give equal \(b,q\) at equal phase and opposite leading \(T\). Their actual phases differ by \(O(\eta^3)\) from matched transfer. Since the pure side \(b,q\) derivatives in phase are \(O(\eta^2)\), the actual \(b,q\) differences are \(O(\eta^5)\). Track the leading \(\delta b,\delta q,\delta T\) at degrees \(i+3,i+2,i+2\) after \(i\) shared sides. With common first sign \(+\) the initial coefficients are \((0,0,1/2)\). Differentiating the row at the pure ray gives
\[
 (b',q',T')=\left(b/4+q/16-eT/32,\ q/2+eT/4,\ eq/2+T/2\right)
\]
for sign \(e\) in these degrees. The side terms in the \(b\) row use the next-order leakage \(q/16-eT/32\). At the center this leakage cancels, since its \(q\)-dependence in the leading squared small eigenvalue cancels against the trace normalizer. Its leading minus Jacobian at degree two is \(\left(\begin{smallmatrix}3/16&e/8\\e/4&3/16\end{smallmatrix}\right)\), where \(e\) is the last alternating sign, because the inlet has \((q,T)=\eta^2(3/16,e/4)+O(\eta^3)\). The final side has sign \(-e\). Applying the center and final side gives gap \(b/4+q/32+eT/64\) from the common run's exit coefficients. The exact recurrence in both orientations gives \(262141/2^{72}\) for 33 shared sides. Repeating with 34 shared sides gives the first split of the four degree-38 winners, \(327677/2^{74}\) at degree 39 between same-first-side and opposite-first-side branches of each orientation. The direct jets verify each individual comparison. [Derivation of row Jacobians](../../sshx-r630-order34-and-depth803.JOYcyBxA/alternating-independent/PROOF.md#alternating-pair-calculation) · [Independent transport receipt](replay/jets/stdout)

## Uniform analytic and physical bounds

Use \(\epsilon=2^{-12}\), \(r=2^{-16}\). In unit trace write \(b\) for the smaller plus eigenvalue, \(q\) for the minus trace and \(T\) for the scaled minus imbalance. For compatible signed pullback the loss is \(1-(1-2b-q)/\sqrt{1+z^2}\). The inherited mass invariant \(b+q\le2\eta^2,\ |T|\le\sqrt2 q\) applies to all physical and pure paths, and each phase step has modulus at most \(2\eta\) in \(y\). In particular \(U,V>0\) at every finite length for small positive defect. [Mass, phase and reader bounds](../../sshx-r629-order33-and-depth800.0qu0FUmx/c33-lower/replay/inputs/r620-lower.md)

Set \(x=(b,q,T)/\eta^2\), \(J=\eta x\), and write the scaled real maps as \(x'=\Phi_r(\eta,J,z),\ z'=z+\eta\Psi_r(\eta,J,z)\), where the subscript denotes the row. Exact rational interval differentiation verifies the bound tuple \((2,1,1,2)\) for \((D_J\Phi_r,D_z\Phi_r,D_J\Psi_r,D_z\Psi_r)\) in induced sup norms on \(0\le\eta\le2^{-19}\), \(\|J\|_\infty,|z|\le\epsilon\). For a suffix of length \(d\le37\) matched to \(|y|\le\epsilon\), both trajectories stay in the box by \(\|J\|_\infty\le3\eta\), \(|z_i|\le\epsilon/2+d\eta\). Let \(d_i=\|\delta x_i\|_\infty\), \(M_i=\max_{j\ge i}d_j\) and \(H_i=\max_{j\ge i}|\delta z_j|\) up to the terminal index. Forward mass differencing and backward phase differencing from equal terminal phase give
\[
 d_{i+1}\le2\eta d_i+|\delta z_i|,\qquad
 H_i\le d\eta^2 M_i+2d\eta H_i .
\]
It follows that \(H_i\le2d\eta^2 M_i\) and \(d_j\le3\eta M_i\) for \(j>i\), hence \(M_i=d_i\). In unscaled variables this gives \(|\delta z_i|\le2d\eta\|\delta(b,q,T)_i\|_\infty\). With \(d_0\le3\) for a pure-to-physical comparison and readout weights \(2,1,0\), we obtain
\[
 |D-F_s(\eta,y)|\le9\cdot3^d\eta^{d+2}.
\]
[Exact derivative and depth-37 box check](replay/bounds/stdout)

The \(h=1\) complex chart gives \(|F_s|\le3\) for \(|\eta|\le r,\ |y|\le1/64\), \(d\le37\). Starting at \(|z_0|\le1/16\) with \(p=\sqrt{1+z_0^2}\), \(q=T=0\), the path stays in \(|p-1|,|z|,|q|,|T|\le1/8\). In that box the pinch changes \(p,h,k,q,T\) by at most \(|\eta|\) each. The normalizer \(2p_{\rm pin}h_{\rm pin}\) has modulus \(>1\). Bounds on \(|p'-1|,|q'|,|T'|\) follow from their numerators \((p_{\rm pin}-h_{\rm pin})^2+k_{\rm pin}^2,\ q_{\rm pin}^2+T_{\rm pin}^2/2,\ 2q_{\rm pin}T_{\rm pin}\). The phase increment in \(z\) is bounded by \((1+|z|)|\eta|/(1-|\eta|)<2|\eta|\), hence \(|z|\le1/16+74r<1/8\). On \(|z_0|=1/32\) the difference of the terminal \(z\) from \(z_0\) is bounded by \(74r\). Also \(|\tanh(y/2)|<1/125\) for \(|y|\le1/64\), and \(74r+1/125<1/32\). Rouché's theorem therefore produces a unique simple matched inlet and analytic dependence on \((\eta,y)\). Since \(|p+q|\ge3/4\), the loss has the stated bound.

The absolute coefficient bound for \(Y_{19}\) on \(|\eta|\le r\) is \(<\epsilon/2\). Cauchy's estimate yields for the tested degree-38 children and \(0<\eta\le r/2\)
\[
 |F_s(\eta,Y_{19})-P_{37}-C_{38,s}\eta^{38}|\le6r^{-39}\eta^{39},\qquad
 |F_{s,y}(\eta,Y_{19})|\le L\eta^{20},\quad L=768r^{-20}.
\]
For the four R633 parents the corresponding degree-37 loss remainder is \(6r^{-38}\eta^{38}\), with the same slope bound. For any reference the linear coefficient in \(\eta\) at fixed \(y\) vanishes since the matched pure-reference masses are \(O(\eta^2)\). Cauchy's estimate using the \(y\)-circle of radius \(1/128\) gives the curvature bound
\[
 \left|F_{s,yy}(\eta,y)-\tfrac14\right|
 \le 12\cdot128^2 r^{-2}\eta^2+33792|y|^2,\qquad |y|\le\epsilon,\quad 0\le\eta\le r/2 .
\]
The second term bounds the even zero-defect Taylor tail by using \(|F_s(0,y)|\le3\) on \(|y|=1/4\). At \(\eta\le2^{-29}\) the total bound is at most \(81/16384<1/8\). In addition, \(|F_{s,y}(\eta,0)|\le384r^{-2}\eta^2<\epsilon/8\). Strict convexity then puts the unique critical point \(y_s^*\) inside the box. Its value \(G_s(\eta)\) continues the critical value at the origin. [Analytic and scalar inequalities](replay/check_bounds.py)

## Explicit localization from R633

Let \(M=C_{38}+1\), \(K_{37}=9\cdot3^{36}+(6+768^2)r^{-38}\), \(g=4^{-38}\), and \(\eta_{\rm loc}=\min(\eta_*,g/(2(M+K_{37})))\). Consider the inclusive cutoff \(D\le P_{37}+M\eta^{38}\) at \(0<\eta\le\eta_{\rm loc}\). Its right-hand side is \(<\epsilon^2/64\) by the rational coefficient sum at \(2^{-29}\). An incompatible signed reader has loss \(>1/5\). For at most 36 rows the upper phase-ratio bound \((3/4)/(1-36\eta)\le6/7\) gives loss \(\ge1-13/\sqrt{170}>1/1000\) on a compatible reader. If \(|y|\ge\epsilon\), the compatible loss is \(\ge\epsilon^2/64\), because \(\tanh(\epsilon/2)\ge\epsilon/4\) and \(1-1/\sqrt{1+z^2}\ge z^2/4\) for \(|z|\le1\). Thus a cutoff word has a compatible reader, at least 37 rows and \(|y|<\epsilon\). The 576-product graph gives four terminal products of each side label with reader \(+B\), and the same for \(-B\). In particular the terminal 36 rows \(s\) are side-ending.

For a length-36 suffix outside the four formal C37 winners, the R631 first-losing-substring comparison has a first losing depth \(j\le36\). Its leading normalized gap is at least \(4^{-(j+1)}/2\) and its total normalized error, including all restored prefixes, is at most \(4^{-(j+1)}/4\). Applying this to the critical value gives
\[
  G_s-G_{s_{36}}\ge 4^{-(j+2)}\eta^{j+1}\ge g\eta^{37},
\]
where \(s_{36}\) is the fully alternating depth-36 reference with matching terminal side. R633's critical-value bound for this reference plus the depth-36 physical transfer error gives \(D\ge P_{37}-K_{37}\eta^{38}+g\eta^{37}\). This exceeds the cutoff by the choice of \(\eta_{\rm loc}\). The terminal 36 rows therefore belong to the exact inherited four, and the terminal 37 rows belong to the twelve tested prepends. [Quantitative rank margin at the first losing substring](../../sshx-r631-order35-and-depth804.8cU2kBLW/alternating-analytic-series/PROOF.md#pointwise-ranking-at-positive-defect)

Put \(\Delta=y-Y_{19}(\eta)\). At the depth-36 parent, the curvature lower bound gives a quadratic contribution at least \(\Delta^2/16\). The slope cost is at most \(L\eta^{20}|\Delta|\le\Delta^2/32+8L^2\eta^{40}\). Using the parent's loss remainder and transfer,
\[
 |\Delta|\le A\eta^{19},\qquad
 A^2>32\big(M+9\cdot3^{36}+(6+2\cdot768^2)r^{-38}\big),
\]
where the replay takes \(A\) to be the smallest integer with the displayed strict bound. In particular this resolves the critical-phase localization on the closed cutoff without an unspecified inherited remainder.

At the depth-37 suffix \(s\), let \(B_0=A+\sum_{j=3}^{19}|[\eta^j]Y_{19}|r^{j-3}\). Every \(y\) on the terminal Taylor segment has modulus at most \(B_0\eta^3\). The curvature error there is bounded by \(C\eta^2\), with \(C=12\cdot128^2r^{-2}+33792B_0^2\). Taylor's theorem and transfer give the localized expansion
\[
 D=P_{37}+C_{38,s}\eta^{38}+\Delta^2/8+E,\qquad
 |E|\le \big(9\cdot3^{37}+6r^{-39}+LA+CA^2/2\big)\eta^{39}.
\]
Write \(E_0\) for the displayed remainder factor. In the tighter cutoff \(D\le P_{38}+N\eta^{39}\) for \(N>0\), this applies at \(0<\eta\le\min(\eta_{\rm loc},1/N)\). Below \(3/(2^{76}(N+E_0))\) all four degree-38 winners are the only possible suffixes, and \(|\Delta|\le\sqrt{8(N+E_0)}\eta^{39/2}\). For \(D=P_{38}+o(\eta^{38})\), the analogous necessary conditions are a compatible reader, a winning suffix, and \(\Delta=o(\eta^{19})\). They are also sufficient by the same Taylor and transfer estimates. [Exact cutoff and remainder constants](replay/bounds/stdout)

## All-word bound and sharpness

For \(0<\eta\le\eta_*\), the incompatible, short-word and out-of-phase cases already clear the lower bound by the preceding floors. Each other word has a side-ending suffix of length 37. R631's pointwise rank theorem gives the fully alternating reference and its reflection as the exact depth-37 minimizers of \(G_s\). Both are in the degree-38 minimum class. The real curvature bound shows that their critical value is at least \(F_s(\eta,Y_{19})-4L^2\eta^{40}\) by minimizing the quadratic lower estimate over \(\Delta\). Since \(\eta\le r/4\), the last cost is at most \(768^2r^{-39}\eta^{39}\). Combining this with the degree-38 Taylor remainder and physical transfer proves the asserted lower bound for every word. At \(\eta=0\) the state in the pulled-back frame stays at the seed, whose best compatible loss is \(1-7/(5\sqrt2)>0\). [Pointwise rank theorem](../../sshx-r631-order35-and-depth804.8cU2kBLW/alternating-analytic-series/PROOF.md#pointwise-ranking-at-positive-defect)

For sharpness take the positive-reader attachment \(A_*=[0]^3[8]^{33}[1,37]\). The pinned graph checks its C38-winning terminal 37 rows and that the pair \((0,10)\) returns the gate product to identity with rows \(00\). Thus \((0,10)^N A_*\) has the same attachment and positive reader. Put \(H=\log(4/3)\). On \(\eta\in[H/(2N),2H/N]\) phase stays in a compact interval, since each step changes it by at most \(2\eta\). The mass invariant keeps the plus radius bounded below, so \(V\) is uniformly bounded below on that interval. The side ratio multiplier is \((1-\eta/2+e\eta T/(2V))/(1-\eta)\) with \(T=O(\eta^2)\), hence the \(y\) change per prefix row is \(\eta/2+O(\eta^2)\), uniformly. The fixed attachment costs \(O(\eta)\), so the terminal phase is \(-H+N\eta+O(\eta)\). Continuity gives an \(\eta_N\) between the endpoints with terminal phase \(Y_{19}(\eta_N)\). Transfer and the exact jet give \(D_+=D_{\rm abs}=P_{38}(\eta_N)+O(\eta_N^{39})\). Positive-reader compatibility and the uniform bound then imply \(\liminf_{\eta\downarrow0}(I(\eta)-P_{37}(\eta))/\eta^{38}=C_{38}\) for each finite-word infimum \(I\). [Native lifts and attachment](replay/jets/stdout)

## Replay

Both completed mathematical checks use standard-library exact rational arithmetic and exited zero with empty stderr. The initial jet check compared degree 40 for off-center matches whose precision certifies degree 39. Its exit and raw streams are retained alongside the corrected replay. The completed checks record their invocations, source and input hashes, stdin, stdout, stderr, and exit. Books verification uses hosted CI and Pages. [Jet invocation](replay/jets/invocation.json) · [Bounds invocation](replay/bounds/invocation.json)
