# Sharp uniform degree-39 Pell lower bound

Fix the seed \(\rho_0=ww^{\mathsf T}/10\) for \(w=(2,1,1,-2)^{\mathsf T}\), the CHSH reader \(B=ZZ+ZX+XZ-XX\), and the 64 native addresses at trureturing revision \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\). Each chronological step applies its addressed orthogonal gate, pinches in the prescribed basis with retention \(1-\eta\), and squares and trace-normalizes the resulting state. In the pulled-back frame the step is
\[
 \rho\longmapsto \frac{M_a(\rho)^2}{\operatorname{tr}(M_a(\rho)^2)},\qquad
 M_a(\rho)=(1-\eta)\rho+\eta\Pi_a(\rho),
\]
where \(a\) is the cumulative gate product's row and \(\Pi_a\) is diagonal pinching in that row's vertex frame. The same real \(\eta\) is shared by the whole word. With native readout \(S=\operatorname{tr}(B\rho_{\rm out})\) use \(D_+=1-S/(2\sqrt2)\) and \(D_{\rm abs}=1-|S|/(2\sqrt2)\). [Pinned model](replay/inputs/pinned.lean) · [R634 degree-38 certificate](replay/inputs/r634-proof.md)

Let \(P_{39}=P_{38}+C_{39}\eta^{39}\), where
\[
 C_{39}=\frac{158984891195930975439251103025669447645305}{2^{111}}.
\]
For either loss and every finite native word,
\[
 D\ge P_{39}(\eta)-K_{39}\eta^{40}
 \qquad(0\le\eta\le\eta_{39}),\qquad
 \eta_{39}=\frac{1}{2^{30}39^2\,124^{39}},\quad
 K_{39}=9\cdot3^{38}+(6+768^2)2^{640}.
\]
For either finite-word infimum \(I\),
\(\liminf_{\eta\downarrow0}(I(\eta)-P_{38}(\eta))/\eta^{39}=C_{39}\).
The sharpness conclusion uses a sequence of positive defects tending to zero. A uniform upper estimate at this degree and the global fixed-retention crossing are outside this lower-bound conclusion. [All 40 reduced rational coefficients](coefficients.json)

## Exact loss jets and phase

Write \(0,1\) for sides of respective sign \(+,-\), and \(2\) for the center. Let \(F_s(\eta,y)\) be the loss from a pure positive-plus inlet after suffix \(s\), matched to terminal phase \(y=\log(V/U)\), and write \(z=\tanh(y/2)\). In the first chart normalize by \(h=(U+V)/2\). Its pure inlet has \(p=(1+t^2)/(1-t^2)\), \(z=2t/(1-t^2)\) and \(q=T=0\). With \(h=1\), \(k=(V-U)/2=z\), and half-traces \(p,q\), the unnormalized square takes
\[
 (p,h,k,q,T)\longmapsto(p^2+h^2+k^2,\,2ph,\,2pk,\,q^2+T^2/2,\,2qT).
\]
The loss in this chart is \(1-1/(p+q)\). The second chart normalizes by plus half-trace and starts with unit plus radius and pure inlet phase \(z\). The terminal phase Jacobians at \((\eta,z)=(0,0)\) are 2 and 1 in the two inlet parameters. In each chart, solve the terminal \(z=\tanh(Y/2)\) equation by rational Newton iteration modulo \(\eta^{21}\). For inlet parameter \(a\), the matched terminal \(y\) derivative is the inlet derivative of the loss divided by \(\partial_a z\), times \((1-z^2)/2\).

All four R634 winners and their twelve one-row chronological prepends reproduce \(P_{38}\) at both \(Y_{19}\) and \(Y_{20}\). The two charts agree coefficient by coefficient through degree 40 for losses and 20 for slopes. The \(Y_{19}\) slope first appears at degree 20 with coefficient \(a_{20}=-25673557152472516815/2^{56}\). Set \(Y_{20}=Y_{19}-4a_{20}\eta^{20}\). The slope at \(Y_{20}\) is zero through degree 20. At zero defect the loss is \(1-(1+\tanh^2(y/2))^{-1/2}\), and its curvature at zero is \(1/4\). This accounts for the degree-40 recentering cost \(-2a_{20}^2\) and the increment \(1/8\) at \(Y_{20}\pm\eta^{20}\). The two rational calculations also verify these offsets and their degree-20 slopes \(\pm1/4\). The unmatched inlet error is \(O(\eta^{21})\) and the inlet loss derivative at the match is \(O(\eta^{20})\) or smaller in these evaluations. Taylor's theorem with bounded curvature makes the loss error \(O(\eta^{41})\). [Exact rational replay](replay/jets/stdout)

| Degree-39 gap | Count | Prepend and parent |
|---|---:|---|
| \(0\) | 4 | Side prepend to an opposite-first-side parent |
| \(3/2^{78}\) | 2 | Center prepend to an opposite-first-side parent |
| \(327677/2^{74}\) | 4 | Side prepend to a same-first-side parent |
| \(5242835/2^{78}\) | 2 | Center prepend to a same-first-side parent |

The four winners have the form \(aA2\bar e\), where \(A\) has 35 alternating sides, \(e\) is its last side, \(\bar e\) is the opposite side, and \(a\) is a free side. At degree 40 the cost of matching \(a\) to the first side of \(A\) is \(524285/2^{76}\) in each orientation. This split concerns the pure reference values.

## Independent transport recurrence

Use unit trace and write \(b\) for the smaller plus eigenvalue, \(q\) for the minus trace, \(T\) for the scaled minus imbalance, and \(m=(b,q,T)\). At \(z=O(\eta)\) the leading mass triples from a pure inlet are \(\eta^2(1/64,3/16,e/4)\) on a side of sign \(e\), and \(\eta^2(1/16,0,0)\) at a center. When comparing at equal terminal \(z\), the physical transfer estimate below has the refinement \(|\delta z_i|=O(\eta\|\delta m_i\|_\infty)\) for any fixed depth. Indeed \(\Psi\) is independent of \(J\) at \(\eta=0\), since the entries \(p,q,T\) and the plus radius depend on \(J\) through \(\eta J\). Its derivative \(D_J\Psi\) is therefore \(O(\eta)\) in a fixed box, by the exact analytic row formula. Using this bound in the backward phase inequality gives \(H_i=O(\eta^3 d_i)\) in the scaled variables. Also \(D_zm'=O(\eta^2)\), so the phase correction in a transported mass difference is \(O(\eta^3\|\delta m_i\|_\infty)\).

The leading plus-mass multiplier is \(\eta/4\) at a side and \(\eta/2\) at a center. Minus discrepancies at their leading order acquire an extra factor of \(\eta\) at the center and cannot contribute to the first prepend increment. The 37-row parent consists of 36 sides and one center. The compatible loss has weights \(2,1,0\) in the three masses at zero phase. Thus at degree 39 the increment is \(4^{-36}/64=2^{-78}\) for a side and \(4^{-36}/16=2^{-76}\) for a center. The smaller archived parent value can be recovered directly from its degree-39 matched loss, giving \(C_{39}=\min_{\text{C38 parents}}[\eta^{39}]F_s(\eta,Y_{19})+2^{-78}\).

For the same-side cost compare reflected first-side inlets followed by \(n\) common alternating sides. At equal phase the reflected inlets have equal \(b,q\) and opposite \(T\). The actual phase discrepancy is \(O(\eta^3)\) by the refinement, and the pure single-side mass derivatives in \(z\) are \(O(\eta^2)\), so this discrepancy contributes \(O(\eta^5)\) to the initial masses. Track \((B_i,Q_i,T_i)\) as the coefficients of the differences in degrees \(i+3,i+2,i+2\) after \(i\) common sides. If the common first sign is \(e_0\), the initial vector is \((0,0,e_0/2)\). At side \(e=e_0(-1)^i\) it updates by
\[
 (B,Q,T)\longmapsto
 \left(B/4+Q/16-eT/32,\ Q/2+eT/4,\ eQ/2+T/2\right).
\]
Here the second-order \(q,T\) derivatives in the plus row account for the staggered degree of \(B_i\). At the center the plus multiplier is \(1/2\) in the next degree and the leading minus block, two degrees later, is
\(\left(\begin{smallmatrix}3/16&e/8\\ e/4&3/16\end{smallmatrix}\right)\)
at the common last-side masses of sign \(e\). The center's potential order-two derivative of the plus output in \(q\) vanishes. At \(b=T=0\) its leading squared plus deficit and its leading normalizer scale with the same factor \((1-q)^2\). The order-two derivative in \(T\) vanishes as well. These leading derivatives are continuous in the common phase and may be evaluated at \(z=0\). The final side has sign \(-e\), giving the leading loss gap \(B_n/4+Q_n/32+eT_n/64\) at degree \(n+5\). Both orientations give \(262141/2^{72}\), \(327677/2^{74}\), and \(524285/2^{76}\) for \(n=33,34,35\). The rational matrix recurrence verifies all comparisons independently of the full loss jets. The symbolic check differentiates the normalized squared eigenvalue and minus trace/imbalance directly. [Transport and comparison data](replay/jets/stdout) · [Symbolic Jacobian replay](replay/symbolic/stdout)

## Uniform control at depth 38

Put \(\epsilon=2^{-12}\), \(r=2^{-16}\). The inherited physical invariant gives \(b+q\le2\eta^2\), \(|T|\le\sqrt2 q\), and a phase step of at most \(2\eta\) in \(y\) for physical and pure paths. In a compatible signed frame the loss is \(1-(1-2b-q)/\sqrt{1+z^2}\). Set \(x=m/\eta^2\), \(J=\eta x\). The row maps have form \(x'=\Phi(\eta,J,z)\), \(z'=z+\eta\Psi(\eta,J,z)\). Exact interval differentiation gives sup-norm bounds \(2,1,1,2\) for \(D_J\Phi,D_z\Phi,D_J\Psi,D_z\Psi\) when \(0\le\eta\le2^{-19}\) and \(\|J\|_\infty,|z|\le\epsilon\). For \(d\le38\) matched rows and terminal \(|y|\le\epsilon\), the two real paths stay in this box by \(\|J\|_\infty\le3\eta\) and \(|z_i|\le\epsilon/2+d\eta\).

Let \(d_i=\|\delta x_i\|_\infty\), \(M_i=\max_{j\ge i}d_j\), and \(H_i=\max_{j\ge i}|\delta z_j|\). Forward mass comparison gives \(d_{i+1}\le 2\eta d_i+|\delta z_i|\). Backward phase comparison gives \(H_i\le d\eta^2 M_i+2d\eta H_i\) from the equal terminal phase. Hence \(H_i\le 2d\eta^2 M_i\) and \(d_j\le3\eta M_i\) for \(j>i\), so \(M_i=d_i\). Iterating and applying the readout weights gives
\[
 |D-F_s(\eta,y)|\le9\cdot3^d\,\eta^{d+2}.
\]
The initial scaled mass difference in a pure-to-physical comparison is at most 3. [Physical invariant and prior transfer](replay/inputs/r634-proof.md#uniform-analytic-and-physical-bounds) · [Depth-38 interval and box replay](replay/bounds/stdout)

The inherited complex-chart argument extends to \(d=38\) with the same radii. On \(|\eta|\le r\), initially \(|z_0|\le1/16\), and \(|p-1|,|q|,|T|,|z|\le1/8\) throughout. The pinch changes the five entries before squaring by at most \(r\), and the square's axis-sum normalizer has modulus greater than one. The explicit squared numerators preserve the box and each phase step has modulus at most \(2r\). On \(|z_0|=1/32\) the terminal phase differs from \(z_0\) by at most \(76r\). For \(|y|\le1/64\), \(76r+1/125<1/32\) and \(|\tanh(y/2)|<1/125\). Rouché's theorem gives the unique simple matched inlet, with \(|F_s|\le3\) on this bidisk. Since the fixed-phase mass has no linear term in \(\eta\), Cauchy's bound gives
\[
 |F_{s,yy}(\eta,y)-1/4|\le12\cdot128^2 r^{-2}\eta^2+33792|y|^2.
\]
This is below \(1/8\) on the real box for \(\eta\le 2^{-29}\). Also \(|F_{s,y}(\eta,0)|\le384r^{-2}\eta^2<\epsilon/8\), placing the unique minimum \(G_s(\eta)\) in the box. [Complex-chart and curvature derivation](replay/inputs/r634-proof.md#uniform-analytic-and-physical-bounds)

The coefficient sum of \(Y_{20}\) on \(|\eta|\le r\) is below \(\epsilon/2\). For the twelve calculated suffixes, on \(0\le\eta\le r/2\), Cauchy's estimate gives
\[
 |F_s(\eta,Y_{20})-P_{38}-C_{39,s}\eta^{39}|\le 6r^{-40}\eta^{40},
 \qquad |F_{s,y}(\eta,Y_{20})|\le L\eta^{21},\quad L=768r^{-21}.
\]
The slope bound follows by using a \(y\)-circle of radius \(1/128\) and the exact slope zeros. Curvature at least \(1/8\) implies that \(G_s\ge F_s(\eta,Y_{20})-4L^2\eta^{42}\), by minimizing the quadratic lower estimate. It also gives \(|y_s^*-Y_{20}|\le8L\eta^{21}\), so the optimized coefficients through degree 40 coincide with the centered matched coefficients.

## All-word comparison

An incompatible signed reader has loss above \(1/5\) by the inherited reader bound. A compatible word with at most 37 rows has \(V/U\le(3/4)/(1-37\eta)\le6/7\), hence \(D\ge1-13/\sqrt{170}>1/1000\). For a compatible word with \(|y|\ge\epsilon\), use \(\tanh(\epsilon/2)\ge\epsilon/4\) and \(1-(1+z^2)^{-1/2}\ge z^2/4\) for \(|z|\le1\), giving \(D\ge\epsilon^2/64\). The rational coefficient sum for \(P_{39}\) at \(2^{-29}\) lies below all these floors. At \(\eta=0\) the best compatible seed loss is \(1-7/(5\sqrt2)>0\). [Reader and phase floors](replay/inputs/r634-proof.md#explicit-localization-from-r633) · [Scalar replay](replay/bounds/stdout)

Every remaining word has a side-ending suffix of length 38. The graph gives four terminal products for each side and each sign of \(B\). The R631 pointwise rank theorem applied with \(D=38\) gives the two fully alternating references as the real critical-value minimizers for \(0<\eta\le\eta_{39}\). The rational replay identifies both as degree-39 winners. Combining their Cauchy and curvature bounds with the uniform physical error proves the displayed lower bound, since \(4L^2\eta^{42}\le768^2r^{-40}\eta^{40}\) for \(\eta\le r/2\). [Pointwise rank theorem](replay/inputs/r631-rank-proof.md#pointwise-ranking-at-positive-defect)

## Phase localization and sharpness

Under the inclusive cutoff \(D\le P_{38}+N_0\eta^{39}\) with \(N_0=C_{39}+1\), the explicit R634 localization applies for all sufficiently small positive \(\eta\). Put \(E_{38}\) equal to the archived \(O(\eta^{39})\) error factor in that localization. With
\[
 \eta_{\rm loc}=\min\{\eta_{39},\eta_{{\rm loc},38},1/N_0,
                3/(2^{77}(N_0+E_{38}))\},
\]
the cutoff forces the last 37 rows into the four C38 winners and \(|y-Y_{19}|\le\sqrt{8(N_0+E_{38})}\,\eta^{39/2}\). The short-word floor now ensures at least 38 rows. Set \(\Delta=y-Y_{20}\). The same phase bound holds for \(\Delta\) with an added \(|[\eta^{20}]Y_{20}|\) in its prefactor. Along the Taylor segment \(y=O(\eta^3)\), so the curvature differs from \(1/4\) by \(O(\eta^2)\). The transfer and Taylor estimates at the depth-38 suffix then yield, uniformly on this cutoff,
\[
 D=P_{38}+C_{39,s}\eta^{39}+\Delta^2/8+O(\eta^{40}).
\]
For example, with \(A>\sqrt{8(N_0+E_{38})}+|[\eta^{20}]Y_{20}|\), let \(B_0=A+\sum_{j=3}^{20}|[\eta^j]Y_{20}|r^{j-3}\). An error constant is
\(9\cdot3^{38}+6r^{-40}+LA+\tfrac12(12\cdot128^2 r^{-2}+33792B_0^2)A^2\).
The smallest positive gap \(3/2^{78}\) and the phase-square term give the necessary conditions for \(D=P_{39}+o(\eta^{39})\): an eventually compatible reader, at least 38 rows with a C39-winning suffix, and \(\Delta=o(\eta^{39/2})\). They are sufficient by applying the same transfer and Taylor estimates directly. [Exact constants](replay/bounds/stdout)

For native sharpness take the positive-reader address attachment \([8,1]\,[8]^{35}[1,32]\). The pinned graph checks its winning depth-38 suffix, and checks that \((0,10)\) returns the gate product to identity with side rows \(00\). Thus \(W_N=(0,10)^N[8,1][8]^{35}[1,32]\) always ends with the same positive reader and attachment. Start from \(y=-H\), where \(H=\log(4/3)\), and vary \(\eta\) in \([H/(2N),2H/N]\). The row phase bound keeps \(y\) in a compact interval independent of \(N\). Positivity of the plus radius and the mass invariant bound \(V\) away from zero there. For a side, the ratio multiplier is
\[
 \frac{1-\eta/2+e\eta T/(2V)}{1-\eta},
\]
so the phase change is \(\eta/2+O(\eta^2)\) uniformly. Including the fixed attachment, the terminal phase is \(-H+N\eta+O(\eta)\). The endpoint signs of \(y-Y_{20}(\eta)\) are opposite for large \(N\), and continuity gives \(\eta_N\) in the interval at which the terminal phase equals \(Y_{20}(\eta_N)\). The exact loss jet and physical transfer at depth 38 give \(D_+=D_{\rm abs}=P_{39}(\eta_N)+O(\eta_N^{40})\). Together with the lower bound this proves the liminf claim for each loss. [Positive-reader lifts](replay/jets/stdout)

## Replay

The capture records retain byte-identical R634 inputs, original scripted streams and exits, replay invocations, source hashes, and the new raw stdin, stdout, stderr, and exits. The coefficient and interval replays use Python's standard library. The Jacobian cross-check uses SymPy 1.14.0 and mpmath 1.3.0, installed in the isolated target. Tracked delivery belongs to root. The model source is owned by trureturing and Books verification uses hosted CI and Pages. [Jet invocation](replay/jets/invocation.json) · [Bounds invocation](replay/bounds/invocation.json) · [Jacobian invocation](replay/symbolic/invocation.json)

Software workflow reference. Timothy Kassis, Vinayak Agarwal, Yuhuan He, Darshil Patel, and Aubrey M. Brueckner (2026), *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [arXiv:2609.00065](https://arxiv.org/abs/2609.00065)
