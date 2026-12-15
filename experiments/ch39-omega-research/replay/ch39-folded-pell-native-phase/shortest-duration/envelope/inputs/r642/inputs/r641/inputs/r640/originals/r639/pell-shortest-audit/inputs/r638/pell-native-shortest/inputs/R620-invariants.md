# Degree-26 all-length lower bound for trureturing-books #8453

Use model commit 33b070763fe518b562f133e8d4abe9b2ea54f734, the pure seed \((2,1,1,-2)/\sqrt{10}\), the pinned reader \(B\), the 64 pinned gates, a common retention \(1-\eta\) at each pinch, and normalized squaring. Write \(D_+=1-S/(2\sqrt2)\) and \(D_{\lvert\cdot\rvert}=1-\lvert S\rvert/(2\sqrt2)\). There exist common \(K,\eta_0>0\) such that for either loss and every finite native word \(w\),
\[
 D(w,\eta)\ \ge\ P_{26}(\eta)-K\eta^{27},\qquad 0\le\eta<\eta_0.
\]
The polynomial extends the R618 lower polynomial \(P_{25}\) by \(C_{26}\eta^{26}\), where
\[
 C_{26}=\frac{381729128261329194155258345}{2^{75}}.
\]
The cutoff argument uses the R618 order-25 candidate localization. The arithmetic replay recomputes the coefficients and the full branching at the new row. [R618 lower input](replay/inputs/r618_lower_proof.md) · [Exact polynomial and rankings](replay/stdout)

## Localization to the final 25 rows

In the pulled-back unit-trace chart let \(b\) be the smaller plus eigenvalue, \(q\) the minus trace, \(T\) the scaled minus imbalance, \(R=1-2b-q\), \(y=\log(V/U)\), and \(z=\tanh(y/2)\). The mass invariant \(b+q\le2\eta^2\) holds at every length for \(0\le\eta\le1/20\). The pinch dominates \((1-\eta)\) times the inlet in positive semidefinite order. Thus its largest plus eigenvalue is at least \((1-\eta)(1-2\eta^2)>1/2\). The other eigenvalues have sum at most \(\eta+2\eta^2\). After squaring and normalization, their sum is bounded by \((48400/35721)\eta^2<2\eta^2\) for positive \(\eta\). Positivity gives \(|T|\le\sqrt2q\). These arguments also apply to a pure plus reference near zero phase.

The seed has \(U>0\) and \(V>|T|\), and the pinches preserve these inequalities. On a side they scale \(V+T,V-T\) by \(1,1-\eta\) in one order, while a center scales both by \(1-\eta\). Squaring multiplies \(U,V\) by the same positive factor and \(T\) by a smaller factor since the pinched plus trace exceeds the minus trace. Each step multiplies \(V/U\) by a factor in \([1-\eta,(1-\eta)^{-1}]\) and changes \(y\) by at most \(2\eta\). The signed loss uses the computed \(+B\) pullback when compatible. The absolute loss uses the sign attaining \(|S|\), so either \(+B\) or \(-B\) is compatible in the original pullback. At compatibility the loss is
\[
 D=1-\frac{R}{\sqrt{1+z^2}}.
\]
Every incompatible signed pullback has score at most \(2(1-q)+2\sqrt2q\) by the pinned matrix check and positivity. This implies \(D>1/5\) on the mass range. A zero score gives loss one. [Frozen chart and reader derivation](replay/inputs/r617_lower_review.md) · [Matrix and scalar checks](replay/stdout)

For any \(n\le25\) and \(0\le\eta\le1/200\), Bernoulli's inequality bounds \(V/U\le(3/4)/(1-n\eta)\le6/7\). The compatible score factor \((1+r)/\sqrt{2(1+r^2)}\) increases for \(0\le r\le1\) and \(R\le1\). This gives \(D\ge1-13/\sqrt{170}>0\), also valid for incompatible readers. The empty word has loss \(1-7/(5\sqrt2)>0\). At \(\eta=0\) the pulled-back state stays at the seed for every length, so the same loss floor applies and \(P_{26}(0)=0\).

Fix any real \(M\) and consider the closed cutoff \(D\le P_{25}+M\eta^{26}\). For any fixed \(M_{25}>C_{25}\), with \(C_{25}=6602135370126709463648755/2^{70}\), this enters the R618 cutoff \(D\le P_{24}+M_{25}\eta^{25}\) for small positive \(\eta\). Use the R618 expansion there, writing \(a\) for the last 24 rows, \(y_a^*\) for their matched critical phase and \(\kappa>0\) for a uniform lower bound on the quadratic coefficient. It gives
\[
 (C_{25,a}-C_{25})\eta^{25}+\kappa(y-y_a^*)^2
 \ \le\ (M+K_{25})\eta^{26}.
\]
Its three positive gaps \(3/2^{50}\), \(2557/2^{46}\), and \(40915/2^{50}\) exclude the eight other 24-row endings. Its four minima all have \(y_a^*=Y_{13}+O(\eta^{14})\), so the window has \(y-Y_{13}=O(\eta^{13})\) and \(y=O(\eta^3)\). The fixed length floor supplies a predecessor. Every possible final 25 rows is among the twelve chronological one-row extensions of the four minimizing parents. The restriction to these groups holds also at equality in the cutoff. [R618 cutoff and phase](replay/inputs/r618_lower_proof.md)

## Uniform transfer at a matched terminal phase

For each fixed suffix \(s\) of depth \(d=25\) let \(f_s(\eta,y)\) be the compatible loss of a pure plus inlet whose terminal phase is the physical \(y\). The pure phase map has derivative one at \(\eta=y=0\), so the analytic implicit function theorem gives a unique local match. Both paths have phase \(O(\eta)\) over the suffix when the terminal phase is \(O(\eta^3)\). This follows by the ratio step bound for the physical and pure paths.

Set \(x=(b,q,T)/\eta^2\) and \(J=\eta x\). In each row the scaled step reads \(x'=\Phi(\eta,J,z)\), \(z'=z+\eta\Psi(\eta,J,z)\). To see the analytic continuation at \(\eta=0\), write \(dp,dU,dV,dT\) for the pinching increments divided by \(\eta\), with \(p=1-q\). Put
\[
 \Delta=U\,dU+V\,dV+\frac{\eta}{2}\big((dU)^2+(dV)^2\big),\qquad
 R_p=\sqrt{R^2+\eta\Delta}.
\]
Then
\[
\begin{split}
 B_p&=J_b+\tfrac12(dp-\Delta/(R_p+R)),\\
 Q_p&=J_q-dp,\qquad L_p=J_T+dT,\\
 \Phi&=N^{-1}\bigl(B_p^2,(Q_p^2+L_p^2/2)/2,Q_p L_p\bigr),\\
 \Psi&=\frac{(1-z)dV-(1+z)dU}{U+V+\eta(dU+dV)},
\end{split}
\]
where \(N\) is the total trace after squaring the pinched state. At \(\eta=0\), \(N=1\) and \(U,V=(1\mp z)/\sqrt{1+z^2}\). On a side of sign \(\epsilon=1-2\,\mathrm{row}\), \((B_p,Q_p,L_p)=(J_b-\tfrac14+U^2/4+V^2/8,J_q+\tfrac12,J_T+\epsilon V/2)\). For a center they equal \((J_b+V^2/4,J_q,J_T)\). The phase increment \(\Psi(0,J,z)\) is \((1-z^2)/4\) on a side and \(-(1-z^2)/2\) in the center. Hence the sup norm derivative bounds at the origin for \(D_J\Phi,D_z\Phi,D_J\Psi,D_z\Psi\) are respectively \((1,1/4,0,0)\) on either side and \((1/2,1/4,0,0)\) in the center. Positive denominators and continuity give common bounds \((2,1,1,2)\) on a fixed convex neighborhood. Both paths and their joining segments are inside it uniformly as \(\eta\to0^+\), since \(\|x\|_\infty\le3\) and \(z=O(\eta)\).

For a pair of such suffix paths write \(d_i=\|\delta x_i\|_\infty\), \(M_i=\max_{i\le j\le d}d_j\), and \(H_i=\max_{i\le j\le d}|\delta z_j|\). The forward mass step gives \(d_{j+1}\le2\eta d_j+|\delta z_j|\). The phase increment differences telescope backward from \(\delta z_d=0\), giving
\[
 H_i\le25\eta^2 M_i+50\eta H_i.
\]
At \(\eta\le1/200\) within the neighborhood, \(H_i\le50\eta^2 M_i\). Consequently
\[
 M_i\le\max\{d_i,(2\eta+50\eta^2)M_i\},\quad
 M_i=d_i,\quad d_{i+1}\le3\eta d_i.
\]
These bounds also apply at a fixed smaller depth, with 25 as an upper bound. At depth 25 and equal terminal phase, the difference of compatible losses obeys
\[
 |D-f_s(\eta,y)|\le3\eta^2 d_{25}
 \le 18\cdot3^{25}\eta^{27}=15251194969974\,\eta^{27}.
\]
Only the length-independent mass invariant enters the comparison at the start of the suffix. [Absorption checks](replay/stdout)

## Exact ranking and phase optimization

At \(\eta=0\), \(f_s(0,y)=1-(1+\tanh^2(y/2))^{-1/2}\), with curvature \(1/4\) at zero. The exact derivative at \(Y_{12}\) is
\[
 f_{s,y}(\eta,Y_{12})=-A\eta^{13}+O(\eta^{14}),\qquad
 A=350116602777/2^{36},
\]
for every replayed suffix. By the implicit function theorem applied to \(f_{s,y}\), the critical phase is \(y_s^*=Y_{13}+O(\eta^{14})\), where \(Y_{13}=Y_{12}+4A\eta^{13}\). Taylor expansion about \(Y_{12}\) gives a common change in the degree-26 coefficient of \(-2A^2=-122581635540107604111729/2^{71}\). At \(Y_{13}\), the critical-value error is \(O(\eta^{28})\) by the vanishing critical derivative and bounded curvature. Thus the coefficient at \(Y_{13}\) is the optimized degree-26 coefficient \(C_{26,s}\).

The two rational-series algorithms independently match the pure inlet to \(Y_{12}\) and \(Y_{13}\) in unit trace with a Cayley inlet and in plus-trace-one with the ratio \(U/V\). In the first algorithm secant corrections double the precision, and in the second the inlet coefficients are solved one at a time. Working modulo \(\eta^{28}\), both match the full terminal phase and agree on every loss coefficient for the 12 parents and all 36 children. In each gauge a displacement at order 14 gives the phase derivative through order 13 by the chain rule. Dividing by the displacement leaves an error beginning at order 14. All 24-row degree-25 groups are reproduced. This is an exhaustive finite coefficient calculation on these suffixes. [Scripts and input hashes](replay/invocation.json) · [Complete group and coefficient data](replay/stdout)

| Degree-25 gap | \(2^{75}C_{26,s}\) | Number of extensions |
| --- | ---: | ---: |
| 0 | 381729128261329194155258345 | 4 |
| 0 | 381729128261329194180424169 | 2 |
| 0 | 381729128261329743508419049 | 4 |
| 0 | 381729128261329743533584873 | 2 |
| \(3/2^{50}\) | 381729128261328808216375785 | 4 |
| \(3/2^{50}\) | 381729128261328808266707433 | 2 |
| \(2557/2^{46}\) | 381729128261431416625050089 | 4 |
| \(2557/2^{46}\) | 381729128261431416650215913 | 2 |
| \(2557/2^{46}\) | 381729128261433338757132777 | 4 |
| \(2557/2^{46}\) | 381729128261433338782298601 | 2 |
| \(40915/2^{50}\) | 381729128261431202283532777 | 4 |
| \(40915/2^{50}\) | 381729128261431202333864425 | 2 |

The degree-25 coefficient takes precedence in the comparison. Within the zero-gap degree-25 group, the four degree-26 classes are

| Degree-26 gap | Chronological final 25 rows |
| --- | --- |
| 0 | 0010101010101010101010120, 0101010101010101010101021, 1010101010101010101010120, 1101010101010101010101021 |
| \(3/2^{52}\) | 2010101010101010101010120, 2101010101010101010101021 |
| \(4093/2^{48}\) | 0001010101010101010101021, 0110101010101010101010120, 1001010101010101010101021, 1110101010101010101010120 |
| \(65491/2^{52}\) | 2001010101010101010101021, 2110101010101010101010120 |

The predecessor increments also follow directly from the transfer law. At the origin the derivative \(A_r=D_J\Phi(0,0,0)\) for a side \(r\) and for the center is
\[
 A_r=\begin{pmatrix}
 1/4&0&0\\
 0&1/2&\epsilon/4\\
 0&\epsilon/2&1/2
 \end{pmatrix},\qquad
 A_2=\operatorname{diag}(1/2,0,0).
\]
The phase bound \(H_i=O(\eta^2 d_i)\) and \(D_J\Phi=A_r+O(\eta)\) give \(\delta x_{i+1}=\eta A_r\delta x_i+O(\eta^2 d_i)\) at a matched terminus. Compare the path started from pure and run through the extra inlet row to the independently matched pure parent at the same terminal phase \(Y_{13}\). Their scaled mass discrepancy at the start of the common 24 rows is \((1/64,3/16,\epsilon/4)+O(\eta)\) if the extra row is a side, or \((1/16,0,0)+O(\eta)\) if it is a center. The leading product of the 24 mass derivatives annihilates the two minus variables since each parent contains at least one center. For a parent with \(c\) centers it multiplies the first component by \((1/4)^{24-c}(1/2)^c\). Multiplying by \(2\eta^2\) in the loss gives the degree-26 increments \(2^{-(53-c)}\) for either side and \(2^{-(51-c)}\) for a center. All four eligible parents have \(c=1\), with increments \(2^{-52}\) and \(2^{-50}\), respectively.

## Uniform remainder and matching conditions

Combine the equal-phase transfer with Taylor expansion about \(y_s^*\). For compatible words ending in an eligible \(s\) and at \(y=O(\eta^3)\), uniformly,
\[
 D=P_{25}+C_{26,s}\eta^{26}
   +\bigl(\tfrac18+O(\eta)\bigr)(y-y_s^*)^2+O(\eta^{27}).
\]
The finite set of suffixes makes the critical-value Taylor error uniform and the second derivative uniform on the segment from \(y_s^*\) to \(y\). The physical transfer constant is independent of all prefix lengths. Take \(C_{26}=\min_s C_{26,s}\) over the eligible suffixes. Inside the cutoff for any fixed \(M>C_{26}\), the displayed expansion and its nonnegative quadratic term give the asserted lower bound. Outside the cutoff, \(D>P_{25}+M\eta^{26}>P_{26}\). The short length and reader bounds include the remaining endpoints.

For fixed \(M<C_{26}\) the cutoff is eventually empty. For an eligible class with \(C_{26,s}>M\) the cutoff excludes it for sufficiently small positive \(\eta\). When \(C_{26,s}=M\), membership requires \(y-Y_{13}=O(\eta^{27/2})\), with the phase square and the remainder controlling the boundary. When \(C_{26,s}<M\), membership requires \(y-Y_{13}=O(\eta^{13})\).

A family has \(D=P_{26}+O(\eta^{27})\) exactly when it eventually uses a compatible reader and a minimizing eligible ending, and \(y-Y_{13}=O(\eta^{27/2})\). For \(D=P_{26}+o(\eta^{26})\), the corresponding phase condition is \(y-Y_{13}=o(\eta^{13})\). Necessity follows from the gaps and the positive phase square. Sufficiency follows by applying the uniform expansion to the specified ending and phase.

The selected R618 attachment \([0]^3[8]^{20}[1,37]\) has gap \(4093/2^{48}\). Any compatible family using this ending and the R618 phase bound has \(D\ge P_{26}+(4093/2^{48})\eta^{26}-O(\eta^{27})\). The alternative R618 attachment \([0]^3[8]^{21}[1,37]\) supplies a minimizing ending with positive reader. The archived seventh-bank estimate gives only a uniform \(O(\eta^{13})\) phase deficit, leaving a possible contribution at degree 26. Sharp native attainment and the global crossing remain open in this proof. [R618 seventh-bank precision](replay/inputs/r618_upper_proof.md) · [Address checks](verification/stdout)

## Replay

The standalone arithmetic invocation uses the R618 snapshot of the model source and its two arithmetic gauges. The receipt archives the exact script, the copied inputs with origin paths and SHA-256 hashes, the argv, and the input and output streams and exit status. Book validation uses hosted CI. [Script](replay/check.py) · [Invocation](replay/invocation.json) · [Stdin](replay/stdin) · [Stdout](replay/stdout) · [Stderr](replay/stderr) · [Exit](replay/exit)
