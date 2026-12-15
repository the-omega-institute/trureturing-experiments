# Degree 41 of the finite-word Pell infima

Fix the seed \((2,1,1,-2)^{\mathsf T}/\sqrt{10}\), reader \(B=ZZ+ZX+XZ-XX\), and chronological 64-address alphabet at trureturing revision `33b070763fe518b562f133e8d4abe9b2ea54f734`. Use shared retention \(1-\eta\) before every normalized square. Let \(D_+=1-S/(2\sqrt2)\) and \(D_{\rm abs}=1-|S|/(2\sqrt2)\) for reader score \(S\). The next term is

\[
C_{41}=-\frac{143473694151704119729884050427571689533162435}{2^{120}},
\qquad P_{41}=P_{40}+C_{41}\eta^{41}.
\]

For every sufficiently small real \(\eta>0\), there is a positive-reader addressed word of length \(n<31/\eta\) with \(D_+=D_{\rm abs}=P_{41}(\eta)+O(\eta^{42})\), uniformly in \(\eta\). Both infima over finite words have the same expansion. The fixed-retention global crossing remains open. [Pinned model](inputs/pinned.lean) · [Full coefficient array](coefficients.json)

## Exact jets and minimizing suffixes

Let \(F_s(\eta,y)\) be the pure plus reference loss through a chronological suffix \(s\), matched to its terminal phase \(y=\log(V/U)\). At \(\eta=0\) the phase map is the identity and \(F_s(0,y)=1-(1+\tanh^2(y/2))^{-1/2}\). The analytic match exists near \((0,0)\), and its curvature there is \(1/4\). The positive and lower R636 records agree on \(P_{40}\) and on its four winning depth-39 suffixes. Prepend each of the three row labels to each winner. [R636 positive jets](inputs/r636-positive/exact/stdout) · [R636 lower jets](inputs/r636-lower/exact/stdout)

The new computation uses formal Newton matching in the plus-half-trace and unit-trace recurrences with the rational Cayley target \(\tanh(Y_{20}/2)\). The target is formed independently by a truncated exponential and by \(E'=Y_{20}'E\). The differentiated first recurrence gives \(F_{s,y}(\eta,Y_{20})=O(\eta^{21})\) on all sixteen references. The loss error from matching through degree 21 is \(O(\eta^{43})\) by this slope and bounded curvature. Both gauges return identical rational loss coefficients through degree 41, and each reference agrees with \(P_{40}\) through degree 40. On the chosen suffix the exact degree-21 slope is \(-15638322821597365078387/24211351596743786496\). Correcting \(Y_{20}\) by minus four times this coefficient times \(\eta^{21}\) cancels the degree-21 slope and leaves the degree-41 loss array unchanged. The true critical phase stays within \(O(\eta^{21})\) of \(Y_{20}\) by positive curvature. Thus the centered and critical jets agree through degree 41. [Exact replay](runs/exact-verified/stdout)

At equal terminal phase, a new row produces a leading plus small-eigenvalue mass \(\eta^2/64\) on either side or \(\eta^2/16\) at the center. The parent has 38 sides with leading transfer \(\eta/4\) and one center with leading transfer \(\eta/2\), with an extra-order delay for the minus mass at the center. The plus loss weight is two. The degree-41 increments are therefore \(2^{-82}\) and \(2^{-80}\), respectively, as confirmed by subtracting the replayed jets. The two parent orientations with their first two sides equal already incur the degree-41 gap \(655357/2^{78}\). [Transfer and parent gap](inputs/r636-lower/PROOF.md#chronological-ranking) · [Twelve child jets](runs/exact-verified/stdout)

| Degree-41 gap above the minimum | Suffix count |
| --- | ---: |
| \(0\) | 4 |
| \(3/2^{82}\) | 2 |
| \(655357/2^{78}\) | 4 |
| \(10485715/2^{82}\) | 2 |

There is one minimum coefficient class, with four suffixes forming two orbits under the reflection \(0\leftrightarrow1\). Its members are a free first side, 37 alternating sides, a center, and a last side opposite the side preceding the center. At fixed sufficiently small positive defect the pointwise pure critical value has a unique minimizing orbit, the two suffixes that alternate throughout the initial side run. R631 gives this distinction at depth 40, including a positive next-order gap for the other orbit. Its formal ranking and transfer estimates exclude other depth-40 side-ending suffixes from the degree-41 minimum. [Pointwise pure ranking](inputs/R631-rank.md#pointwise-ranking-at-positive-defect) · [Suffix lists and graph lifts](runs/exact-verified/stdout)

## Positive lift and length bound

Use \(\mathcal A=[0]^3[8]^{37}[1,37]\). Its last 40 chronological rows are \((01)^{19}20\), one of the two pointwise pure minimizers. Forward least-prefix search and backward viability on the pinned 576-product graph give the same shortest positive lift for this orientation. Choose this orientation to preserve the even attachment length and single center of the R636 count construction. It has 41 sides, one center and entering lag \(-34\). The terminal product pulls back \(B\) to \(+B\), and the prefix blocks return to identity. In the seed chart \(U>0\) and \(V>|T|\), so the compatible readout is positive. [Native lifts](runs/exact-verified/stdout) · [Prefix and terminal checks](runs/phase/stdout)

Let \(c=1-\eta\), \(H=\log(4/3)\), \(\ell=\log((1-\eta/2)/c)\), and \(\Delta=\log(1+\eta^2/(4c))\). Set

\[
Q=\lfloor H/\ell\rfloor,\quad \theta=H/\ell-Q,\quad
X=(4+\theta)\ell/\Delta,\quad k=\lfloor X\rfloor,\quad
m=k+((42-Q-k)\bmod2),\quad n=Q-4+3m.
\]

These formulas give the strict length bound directly. Since \(\eta/2\le\ell\le\eta/(2c)\) and \(\Delta\ge\eta^2/(4c+\eta^2)\), we have \(Q\eta\le2H\) and \(m\le X+1<10/\eta+5\eta/(2c)+1\). Hence for valid counts and \(0<\eta\le1/16\),

\[
n\eta < 30+2H-\eta+\frac{15\eta^2}{2c}
\le 30+2H-\eta/2 < 92/3 <31.
\]

Write \(N=\lfloor5/(8\eta)\rfloor\) and \(K=\lfloor1/(68\eta)\rfloor\). Partition \(m-7\) into one positive odd cluster if odd, or two positive odd clusters \(1,m-8\) if even. For \(p\) clusters the free side-pair budget is \(2h=n-m-14-41-p-8N-136K\). This is even by \(p\equiv m-1\bmod2\) and the even \(n\). It is positive for all sufficiently small \(\eta\) since \(2h\eta=2H+9+4\theta+O(\eta)\), uniformly for \(0\le\theta<1\). Define address blocks \(A=(0,10)\), \(F=(1,26)\), \(J=(8,0,1,58)\) and \(J'=(11,16,11,16)\). A cluster with \(b\) centers is \([11]A^{(b-1)/2}[16]\). Put the clusters first, then \(A(JA)^g(J'A)^{3-g}A^{h-j}F^j\) for \(0\le g\le3\), \(0\le j\le h\). Follow these by \(N\) medium blocks with alternatives \(AFAF,AAFF\), by \(K\) fine slots, and by \(\mathcal A\). Fine slots with parameter \(a\) use the alternatives \(A^{36-a}F^{32}A^a,A^aF^{32}A^{36-a}\). Each slot uses 136 sides, returns to identity, and has lag eight. The resulting word has length \(n\) and exactly \(m\) centers at every setting. [Coarse and reset replays](runs/phase/stdout)

## Uniform phase selection

Use the R636 phase banks with the same target \(Y_{20}\). The attachment change adds two side rows, reduces \(h\) by one and changes the attachment lag from \(-32\) to \(-34\). Parity, nominal phase \(\Delta(m-X)\), and the one-unit successive lag differences at coarse carries are preserved. In units \(8y/\eta^2\) the nominal offset is bounded by \(2+O(\eta)\) in absolute value and the lag contributes \(\eta(2h-4j+8+g+8K-34)+O(\eta)\). Thus the coarse high and low endpoints still have a positive lower and negative upper bound in those units. The coarse step is \((1/8+O(\eta))\eta^3\), and the medium span is \((5/32+O(\eta))\eta^3\). Reserve the fine banks before coarse selection, and use lower-predecessor crossings at the coarse and medium target \(Y_{20}-\eta^4/64\). The fine deficit is then between \(\eta^4/64\) and \((17/64+o(1))\eta^4\). The reserved slots cost \(O(\eta^{13/3})\) phase at mixed contacts and leave a fine span of at least \((16/51-o(1))\eta^4\). All these margins survive uniformly across the phase cell and parity resets. [R636 coarse and medium brackets](inputs/r636-positive/PROOF.md#coarse-counts-and-inherited-phase-brackets) · [R635 phase estimates](inputs/R635-upper.md)

For each cut \(\beta\in\{4,6,8,10\}\) in slot \(i\), the backward leading coefficient of the remaining nominal drift is \(68(K-i)-\beta/2+41/2-1\), at least \(165/2\) for \(K-i\ge1\). The interior grid is still \(x_i=-1+i/K+O(\eta)\), uniformly over switch settings after medium selection. This follows by summing the leading drift and the \(O(\eta^2)\) per-row errors for at most \(31/\eta\) rows. The prior terminal sign conditions and fixed separated interior anchors therefore apply, and all reservations occupy \(o(K)\) slots. Each bank uses the same internal address contacts and actual successor guard. The common-continuation estimates hold for the new suffix because both alternatives traverse the same continuation, its length is \(O(1/\eta)\), and all phases are in a fixed compact strip by the inherited bounded row increments. The stages before bank fifteen give \(0\le Y_{20}-y_{\rm end}=O(\eta^{20})\) with bank fifteen initially fixed. Banks twelve through fourteen were replayed with the new attachment. [Phase replay](runs/phase/stdout) · [Physical continuation estimates](inputs/R635-upper.md)

At bank fifteen use the size-five slots with common 21-row cuts and the chronological recursion \(U_{j+1}=U_jV_j\), \(V_{j+1}=V_jU_j\). The rational fifth-order base law is \(f_5(x)=52\operatorname{sech}^2 x\). For \(M=2^{15}\) slots per tile the terminal switch has phase increment \(-2^{105}68^{15}\eta^{20}f_5^{(15)}(x)+O(\eta^{21})\). The replay certifies a simple root \(x_*\) of \(f_5^{(15)}\) in \(\tanh x_*\in(-143/500,-57/200)\) with \(f_5^{(16)}(x_*)<0\). At tile start offset \(d\) to the right of \(i_*=\lfloor K(1+x_*)\rfloor\), the actual switch gain is \(a_*d\eta^{21}+O(\eta^{21}+d\eta^{22}+d^2\eta^{22})\), with \(a_*=2^{105}68^{16}|f_5^{(16)}(x_*)|>0\). [Bank fifteen proof](inputs/r636-positive/PROOF.md#bank-fifteen) · [Exact replay of the slot law and root isolation](runs/phase/stdout)

Reserve \([i_*+B,i_*+2B)\) for the successive floored halvings of \(B_0=\lfloor\eta^{-2/3}\rfloor\) down to a fixed sufficiently large cutoff \(D\ge32M\). In each window place two guards around \(\lfloor(B-2)/M\rfloor\) tiles and fill the unused slots. Every upward step in that window lies in \([a_*B\eta^{21}/2,3a_*B\eta^{21}]\) once \(D\) is large and \(\eta\) small. The first span is at least \(a_*B_0^2\eta^{21}/(4M)\), of order \(\eta^{59/3}\), which covers the incoming \(O(\eta^{20})\) deficit. For \(B'=\lfloor B/2\rfloor\ge D\), the integer inequality \(B'^2>12M(2B'+1)\) makes the next span exceed the previous maximum step. Keep a hit or the lower predecessor at each crossing in the physical word. The final radius is below \(2D\), yielding \(0\le Y_{20}-y_{\rm end}\le6a_*D\eta^{21}\). This selection is valid at every sufficiently small real \(\eta>0\) by the uniform estimates and the specified floors. [Exact packing and reset arithmetic](runs/phase/stdout)

## Loss transfer and the infima

At the last 40 rows match a pure inlet to the physical terminal \(z=\tanh(y_{\rm end}/2)\). The two paths have \(z=O(\eta)\) on this fixed suffix. Their scaled masses \((b,q,T)/\eta^2\) obey the R636 local derivative bounds. Write \(d_i\) for their sup-norm difference and \(M_i,H_i\) for the remaining maxima of \(d_j,|\delta z_j|\). Forward mass and backward phase differences give

\[
d_{i+1}\le2\eta d_i+|\delta z_i|,\qquad
H_i\le40\eta^2 M_i+80\eta H_i.
\]

For \(\eta\le1/320\) inside the derivative neighborhood this gives \(H_i\le80\eta^2M_i\), and each later \(d_j\) is at most \(3\eta M_i\). Thus \(M_i=d_i\), and the inlet mass bound \(d_0\le3\) gives \(d_{40}\le3(3\eta)^{40}\). In the readout \(D=1-(1-2b-q)/\sqrt{1+z^2}\), the fixed-phase error is bounded by \(3\eta^2d_{40}\le9\cdot3^{40}\eta^{42}\). Taylor expansion at \(Y_{20}\) costs \(O(\eta^{21}|y_{\rm end}-Y_{20}|+|y_{\rm end}-Y_{20}|^2)=O(\eta^{42})\). Together with the centered jet this proves the positive witness. [Local derivative bounds](inputs/r636-lower/PROOF.md#uniform-comparison-over-finite-words) · [Exact transfer arithmetic](runs/exact-verified/stdout)

For either finite-word infimum, R631 at depth 40 gives the lower estimate \(P_{41}-E_{40}^{\rm alt}-9\eta^2(31\eta)^{40}\) when \(0<\eta\le(2^{30}41^2 124^{41})^{-1}\). Its remainder satisfies \(E_{40}^{\rm alt}\le 7200\cdot40(12288\cdot40)^{40}\eta^{42}\). This lower estimate plus the positive witness proves the stated expansions. [R631 uniform comparison](inputs/R631-rank.md#remainder-about-the-selected-polynomial)

## Rational interval certificate

The fixed word \(A^{1167}\mathcal A\) has length 2376 and positive pullback. Use a closed defect interval of radius \(2^{-7500}\) around the rational center in the replay. Outward dyadic arithmetic at 7800 bits in both gauges gives throughout this interval

\[
S/(2\sqrt2)>99/100,\qquad n\eta<31,\qquad
97/300 < (Y_{20}-y_{\rm end})/\eta^{21} < 103/300,
\]
\[
-1388355372\le (D_+-P_{41})/\eta^{42}=(D_{\rm abs}-P_{41})/\eta^{42}
\le -1388355371 .
\]

The secant iteration selects the rational center. The certificate evaluates the entire interval and bounds the phase by the positive series for \(2\operatorname{atanh}z\) with a geometric upper tail. [Defect interval, word and outward enclosures](runs/interval/stdout)

## Reproduction

The isolated evidence retains the exact recurrences, pinned input, archived R636 streams and exits, and each new replay's input snapshot, hashes, raw streams and exit. The first exact replay retained a failed selection assertion because the shorter reflected lift has two centers. The verified replay selects the orientation that preserves parity and one center. Tracked delivery belongs to root for trureturing-books #8453. Book verification uses hosted CI and Pages. [Verified exact invocation](runs/exact-verified/invocation.json) · [Phase invocation](runs/phase/invocation.json) · [Interval invocation](runs/interval/invocation.json)
