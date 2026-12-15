# Sharp uniform degree-41 Pell lower bound

Use the seed \(ww^{\mathsf T}/10\), \(w=(2,1,1,-2)^{\mathsf T}\), the CHSH reader \(B=ZZ+ZX+XZ-XX\), and the 64 addresses at trureturing commit `33b070763fe518b562f133e8d4abe9b2ea54f734`. The cumulative gate product determines the chronological pinch. Each row uses the same retention \(1-\eta\), followed by squaring and trace normalization. Write \(D_+=1-S/(2\sqrt2)\), \(D_{\rm abs}=1-|S|/(2\sqrt2)\), and \(I_+,I_{\rm abs}\) for their infima over finite words. [Pinned model](inputs/r636-lower/replay/inputs/lower/replay/inputs/pinned.lean)

For either loss and every finite word,
\[
 D\ge P_{41}(\eta)-K_{41}\eta^{42}\qquad (0\le\eta\le\eta_{41}),
\]
where
\[
 \begin{split}
 P_{41}&=P_{40}+C_{41}\eta^{41},\qquad
 C_{41}=-\frac{143473694151704119729884050427571689533162435}{2^{120}},\\
 \eta_{41}&=(2^{30}41^2 124^{41})^{-1},\qquad K_{41}=9\cdot3^{40}+7\cdot2^{672}.
 \end{split}
\]
For both infima, \(liminf_{\eta\downarrow0}(I(\eta)-P_{40}(\eta))/\eta^{41}=C_{41}\). The sharpness statement uses a sequence of positive defects. The global fixed-retention crossing remains open. [Exact array from degree 0 through 41](coefficients.json)

## Degree 41 from the C40 winner split

Use chronological row labels \(0,1\) for sides of signs \(+,-\) and \(2\) for the center. In the unit-trace chart let \(b\) be the smaller plus eigenvalue, \(q\) the minus trace, \(T\) the scaled minus imbalance, and \(R=1-2b-q\). Write \(y=\log(V/U)\), \(z=\tanh(y/2)\), and
\[
 (U,V)=\frac{R(1-z,1+z)}{\sqrt{1+z^2}}.
\]
For a compatible signed reader the loss is \(1-R/\sqrt{1+z^2}\). Define \(F_s(\eta,y)\) by feeding a pure plus inlet into the rows \(s\) in order, matching its terminal phase to \(y\). Write \(G_s(\eta)\) for its interior critical value near \(y=0\).

The replay reproduces the original R636 lower stdout byte for byte. Its exact \(P_{40}\), all 16 reference jets through degree 40, and the four gap classes also agree with the original positive-reader replay. Each of the four degree-40 winners has the form \(aA2\bar e\), with \(A\) an alternating run of length 36, \(e\) its last side and \(a\) a free first side. The minimal degree-41 parent value is
\[
 c_{\rm par}=-\frac{143473694151704119729884050427571964411069379}{2^{120}}.
\]
It is attained in both orientations when \(a\) is opposite to the first side of \(A\). Its same-first-side competitor costs \(655357/2^{78}\). Independently, start at \((B_0,Q_0,T_0)=(0,0,e_0/2)\) and use the leading equal-terminus mass difference recurrence on the common run, with \(e_i=e_0(-1)^i\):
\[
 (B_{i+1},Q_{i+1},T_{i+1})=(B_i/4+Q_i/16-e_iT_i/32,\ Q_i/2+e_iT_i/4,\ e_iQ_i/2+T_i/2).
\]
The center and last opposite side give the loss gap \(B_{36}/4+Q_{36}/32+e_{35}T_{36}/64\). The replay evaluates both orientations and obtains the same positive gap. The phase adjustment in the transported mass difference contributes at least three powers of \(\eta\) beyond its input order. This follows from the backward phase estimate with \(D_J\Psi=O(\eta)\) and the forward \(D_z(b',q',T')=O(\eta^2)\), as in the retained R630 mass calculation. [Leading Jacobians and alternating gap formula](inputs/analytic/r630-gap.md#alternating-pair-calculation)

Prepending one row produces leading smaller-plus mass \(\eta^2/64\) on a side and \(\eta^2/16\) at a center. The parent has 38 sides and one center. The leading mass derivative transports the smaller-plus mass with factors \(\eta/4\) and \(\eta/2\), respectively. The center kills the leading minus discrepancy and the loss weights the smaller-plus mass by 2 at zero phase. The degree-41 increments are therefore \(2^{-82}\) and \(2^{-80}\), giving \(C_{41}=c_{\rm par}+2^{-82}\). The replay subtracts the full jets for each of the twelve children to check each increment.

| Degree-41 gap | Count | Parent and prepend |
|---|---:|---|
| \(0\) | 4 | Alternating parent, side prepend |
| \(3/2^{82}\) | 2 | Alternating parent, center prepend |
| \(655357/2^{78}\) | 4 | Same-first-side parent, side prepend |
| \(10485715/2^{82}\) | 2 | Same-first-side parent, center prepend |

The new winners have the same form with an alternating run of length 37. The extra free-first-side split in degree 42 is \(H(37)=1048573/2^{80}\), by the same recurrence. The two fully alternating winners are the strict pure minimizers at positive defect in the range proved below. The physical degree-41 equality criterion admits all four. [Exact branch jets and transport comparisons](replay/verified/stdout)

## Exact phase centering

The replay uses two rational projective charts. One divides by \(h=(U+V)/2\) and uses the pure inlet parameter \(t\) with \(z_0=2t/(1-t^2)\) and plus half-trace \((1+t^2)/(1-t^2)\). The other divides by the plus half-trace and uses \(z_0\) as the pure inlet parameter. The terminal \(z\) Jacobians in the parameters at zero are 2 and 1. Each chart Newton-matches \(\tanh(Y/2)\) modulo \(\eta^{23}\) and obtains the terminal \(y\) slope by dividing the inlet loss derivative by the inlet terminal \(z\) derivative and multiplying by \((1-z^2)/2\). Reflection exchanges 0 and 1 and sends \(T\) to \(-T\), preserving the matched phase and loss. The two charts agree on the slope through degree 22 and the loss through degree 42. The matching error is \(O(\eta^{23})\) in the inlet, the slope at the true match is \(O(\eta^{21})\), and the quadratic error is \(O(\eta^{46})\). These orders certify the computed loss through degree 42. [Two-chart checker](check_c41.py)

All sixteen references at the R636 phase \(Y_{20}\) have zero terminal slope through degree 20 and common degree-21 slope
\[
 a_{21}=-\frac{15638322821597365078387}{24211351596743786496}.
\]
Since the zero-defect curvature at \(y=0\) is \(1/4\), moving to \(Y_{21}=Y_{20}-4a_{21}\eta^{21}\) cancels that slope and shifts degree 42 by \(-2a_{21}^2\). Both charts check this shift and verify that \(Y_{21}\pm\eta^{21}\) preserve the loss through degree 41, add \(1/8\) in degree 42, and give degree-21 slopes \(\pm1/4\). The analytic bounds below compare the centered value to the critical value. [Phase polynomials](coefficients.json)

## Physical and chronological support

On \(0\le\eta\le1/20\), a physical or pure-inlet run preserves \(b+q\le2\eta^2\) and \(|T|\le\sqrt2q\le3\eta^2\). Indeed, the pinch dominates \(1-\eta\) times the state, so its largest plus eigenvalue is at least \((1-\eta)(1-2\eta^2)>1/2\). The largest eigenvalue is also at least \(189/200\) throughout this range. The sum of the other eigenvalues is at most \(\eta+2\eta^2\). Squaring and normalizing bounds the sum of the other eigenvalues by \((48400/35721)\eta^2<2\eta^2\). The minus imbalance bound is positivity of that block. The seed has \(U>0\), \(V>|T|\), and \(V/U=3/4\). A side pinch scales \(V+T,V-T\) by \(1,1-\eta\) in one order and scales \(U\) by \(1-\eta\). A center scales \(V,T\) by \(1-\eta\). The square multiplies \(U,V\) by the same positive factor and \(T\) by one at most as large, since the pinched plus trace exceeds the minus trace. Thus the ratio multiplier is between \(1-\eta\) and \((1-\eta)^{-1}\). The phase changes by at most \(2\eta\) per row, including on a real matched pure path. [Pinned chart and row formulas](inputs/analytic/r630-gap.md#row-projections-and-phase)

The graph check enumerates all 576 gate products and 36,864 addressed transitions, verifies the pinch projections on the five chart coordinates, and checks both signed pullbacks at every product. Compatibility means the signed pullback equals \(B\). There are four compatible terminal products of each side and sign, all side-ending. For the absolute loss take the sign of \(S\), with \(S=0\) giving loss one. For the signed loss take sign \(+1\). On each of the 1,136 incompatible signed pullbacks, write its plus-block score as \(c(1-q)+dV+eU\). The exact matrix check verifies \(c\le2\) and \((2-c)^2\ge(d_+)^2+(e_+)^2\), where \(x_+=\max(x,0)\). Since \(U,V>0\) and \(R\le1-q\), this score is at most \(2(1-q)\). The minus-block score is at most \(2\sqrt2q\) by \(B^3=8B\). Consequently any incompatible loss exceeds \(1/5\). A word of length at most 39 has \(V/U\le(3/4)/(1-39\eta)\le6/7\) by Bernoulli's inequality at \(\eta\le2^{-19}\). At compatibility this gives \(D\ge1-13/\sqrt{170}>1/1000\). For compatible words with \(|y|\ge\epsilon=2^{-12}\), the estimates \(\tanh(\epsilon/2)\ge\epsilon/4\) and \(1-(1+z^2)^{-1/2}\ge z^2/4\) for \(|z|\le1\) give \(D\ge\epsilon^2/64\). The coefficient sum of \(P_{41}+\eta^{41}\) at \(2^{-29}\) bounds this cutoff polynomial in absolute value below all three floors. [Reader, length and phase inequalities](replay/verified/stdout)

The graph check also verifies one incoming predecessor of each row label at every product and reachability from identity in at most four addresses. For every child in the table, forward dynamic programming starts from identity, tries increasing exact prefix lengths, then enforces all 40 rows in chronological order. It provides the shortest lift to each of the four terminal products of each sign, with lexicographic tie-breaking. All 96 lifts are traced again to check those exact rows and signed products. This also supplies the attained positive attachment for the sharpness argument. [Address lists and terminal products](replay/verified/stdout)

## Uniform comparison and loss remainder

Put \(x=(b,q,T)/\eta^2\) and \(J=\eta x\). The exact scaled row maps \(x'=\Phi(\eta,J,z)\), \(z'=z+\eta\Psi(\eta,J,z)\) have derivative norm bounds \(2,1,1,2\) for \(D_J\Phi,D_z\Phi,D_J\Psi,D_z\Psi\) on \(0\le\eta\le2^{-19}\), \(\|J\|_\infty,|z|\le\epsilon\), as verified by rational interval differentiation on all three rows. If two paths match at terminal \(|y|\le\epsilon\), their last \(d\le40\) states stay in the box by \(3\eta<\epsilon\) and \(epsilon/2+d\eta<\epsilon\). With \(d_i=\|\delta x_i\|_\infty\), let \(M_i,H_i\) be the maxima of \(d_j,|\delta z_j|\) for \(i\le j\le d\). The forward mass inequality is \(d_{j+1}\le 2\eta d_j+|\delta z_j|\). Backward summation from \(delta z_d=0\) gives \(H_i\le d\eta^2 M_i+2d\eta H_i\), hence \(H_i\le2d\eta^2M_i\). Since \(2+2d\eta\le3\) and \(3\eta<1\), every later \(d_j\) is at most \(3\eta M_i\) and \(M_i=d_i\). Iteration with \(d_0\le3\) and the loss weights gives
\[
 |D-F_s(\eta,y)|\le 9\cdot3^{40}\eta^{42}
\]
at depth 40, independently of the physical prefix length.

The pure matches for every depth at most 40 are holomorphic on the bidisk \(|\eta|\le r=2^{-16}, |y|\le1/64\) and satisfy \(|F_s|\le3\). In the axis-sum chart the complex inlet has \(p=\sqrt{1+z_0^2}\) and \(q=T=0\). Starting at \(|z_0|\le1/16\), the box \(|p-1|,|q|,|T|,|z|\le1/8\) is preserved over 40 rows. Each pinch changes \(p,h,k,q,T\) by at most \(r\), where \(h=1,k=z\) before pinching. With tildes denoting pinched quantities, the normalizer \(2\tilde p\tilde h\) has modulus \(>1\). The numerators of \(p'-1,q',T'\) are \((\tilde p-\tilde h)^2+\tilde k^2\), \(\tilde q^2+\tilde T^2/2\), and \(2\tilde q\tilde T\). Their moduli are below \(1/8\). The \(z\) step is at most \(2r\), since \(|\delta k-z\delta h|\le(9/8)r\) and \(|\tilde h|\ge1-r\). On \(|z_0|=1/32\) the target and drift give a total perturbation bounded by \(1/125+80r<1/32\). Rouché's theorem gives a unique simple match, real for real data by conjugation. The loss \(1-1/(p+q)\) has the stated modulus bound.

The mass terms have zero \(\eta\)-linear coefficient, so at fixed terminal phase \(F_s(\eta,y)-F_s(0,y)\) starts at degree two in \(\eta\). Cauchy's bound on a \(y\)-circle of radius \(1/128\) and the even zero-defect loss \(1-(1+\tanh^2(y/2))^{-1/2}\) give
\[
 |F_{s,yy}(\eta,y)-1/4|\le12\cdot128^2r^{-2}\eta^2+33792|y|^2,qquad
 |F_{s,y}(\eta,0)|\le384r^{-2}\eta^2.
\]
For the zero-defect term use the bound 3 on \(|y|=1/4\), the even Taylor expansion, and \(9216/(1-8\epsilon)<33792\) for the differentiated tail after factoring \(|y|^2\). The first inequality is below \(1/8\) when \(|y|\le\epsilon,\eta\le2^{-29}\), and the second is below \(epsilon/8\). Thus the critical point is real, unique and interior in this interval. It coincides with the critical branch from the origin. The \(Y_{21}\) coefficient sum is below \(epsilon/2\) on \(|\eta|\le r\). Write \(L=768r^{-22}\). For each of the twelve children, Cauchy gives
\[
 |F_{s,y}(\eta,Y_{21})|\le L\eta^{22},\qquad
 |F_s(\eta,Y_{21})-P_{40}-C_{41,s}\eta^{41}|\le6r^{-42}\eta^{42}.
\]
Curvature at least \(1/8\) gives \(|y_s^*-Y_{21}|\le8L\eta^{22}\) and
\[
 0\le F_s(\eta,Y_{21})-G_s(\eta)\le 4L^2\eta^{44}
 \le (9/256)r^{-42}\eta^{42}\quad(\eta\le2^{-29}).
\]
These estimates justify optimizing in phase before comparing degree 41 and give the stated \(K_{41}\) after physical transfer. [Exact phase and complex-disk inequalities](replay/verified/stdout)

## Ranking at positive defect

The retained R629 and R630 comparison lemmas give a critical-value disk of radius \([4096(1+H_s+\sqrt{|s|})]^{-1}\), where \(H_s\) is the largest absolute nominal drift over terminal substrings. They also give \(|G_{as}-G_s|\le16h^2(31h)^{|s|}\) for \(h=|\eta|\) inside the disk of \(as\). Use \(R_j=(12288j)^{-1}\) for lengths at most \(j\), since \(H_s\le |s|\) and \(1+2j\le3j\). For each fixed final side, at the first losing terminal length \(2\le j\le40\), the first nonzero coefficient of the difference from the alternating reference is at degree \(j+1\) and at least \(4^{-(j+1)}/2\). The small-depth comparisons have minimum gaps \(1/128,3/256,3/128\) for \(j=2,3,4\). Thereafter the lower bound follows from the center-prepend gap \(3\,4^{-(j+1)}\) and the same-first-side gap \(H(j-4)\) from the mass recurrence. The candidate and reference share their final \(j-2\) rows for \(j\ge3\). For \(j=2\) they share the final row. [Formal ranking and base cases](inputs/analytic/r630-gap.md#base-induction-and-degree-34) · [Critical-value disks](inputs/analytic/r629-complex.md) · [Complex prepend bound](inputs/analytic/r630-complex-transfer.md)

Telescoping up to two prepends on each path bounds their difference on the disk by \(64\cdot31^{j-2}h^j\). For \(j=2\), the two one-row prepends cost \(32\cdot31h^3\le64h^2\). Cauchy on the removable quotient by \(\eta^{j+1}\) bounds its deviation from the leading coefficient by \(128\cdot31^{j-2} R_j^{-2}\eta\) when \(\eta\le R_j/2\). Restoring rows on both branches to depth 40 costs at most an additional \(64\cdot31^j\eta\) in the quotient by the geometric prepend bound, using \(31\eta\le1/2\). For every \(j=2,\ldots,41\) the replay checks \(64\cdot31^2\le R_j^{-2}\) and
\[
 129\cdot31^{j-2}R_j^{-2}\eta_{41}<4^{-(j+2)}.
\]
Thus every first-losing comparison retains a gap of at least \(4^{-(j+2)}\eta^{j+1}\). The remaining free-first-side pair at depth 40 is covered at \(j=41\), with 39 common rows, gap \(H(37)\) and zero restoration cost. This leaves the fully alternating suffix and its reflection as the pure critical-value minimizers. Every physical word surviving the floors has a side-ending depth-40 suffix. Transfer to that suffix and comparison with the minimum prove the claimed bound. At \(\eta=0\) the reader norm gives nonnegative loss and \(P_{41}(0)=0\). [Independent rank inequalities for every depth](replay/verified/stdout)

For additional localization, consider the inclusive cutoff \(D\le P_{41}+\eta^{41}\). Below
\[
 \eta_{\rm loc}=\min\{\eta_{41},4^{-41}/4,1/K_{41},1/(8L)\}
\]
the floors apply. If the final 39 rows are outside the C40 winners, the first losing length is at most 39. The retained rank gap at depth 40 is at least \(4^{-41}\eta^{40}\), which exceeds \(\eta^{41}+K_{41}\eta^{42}\) by the checked radius. This excludes the word even at equality in the cutoff. For each surviving child the curvature lower bound now gives
\[
 D\ge P_{41}-K_{41}\eta^{42}+(y-y_s^*)^2/16.
\]
Hence \(|y-Y_{21}|\le 7\eta^{41/2}\), using \(|y_s^*-Y_{21}|\le8L\eta^{22}\). Along this segment \(|y|\le B_0\eta^3\), with \(B_0=7+\sum_{j=3}^{21}|[\eta^j]Y_{21}|r^{j-3}\). Taylor expansion gives, uniformly on the cutoff,
\[
 D=P_{40}+C_{41,s}\eta^{41}+(y-Y_{21})^2/8+O(\eta^{42}).
\]
A factor for the remainder is \(9\cdot3^{40}+6r^{-42}+7L+(49/2)(12\cdot128^2r^{-2}+33792B_0^2)\). Thus a family has \(D=P_{41}+o(\eta^{41})\) exactly when it eventually has a compatible signed reader, a winning depth-40 suffix and \(y-Y_{21}=o(\eta^{41/2})\). Sufficiency follows by the same transfer and Taylor estimates for the specified phase and suffix. [Exact cutoff constants](replay/verified/stdout)

## Subsequence sharpness

The graph replay gives the shortest positive-reader attachment among the four degree-41 winners as \(\mathcal A=[0]^3[8]^{36}[1,37]\), with length \(m=41\). Its last 40 rows have equal first sides and lie in the zero-gap class at degree 41. The prefix pair \(A=(0,10)\) returns to identity with rows \(00\), so \(A^N\mathcal A\) has the same terminal reader and depth-40 suffix for every \(N\). Fix \(H=\log(4/3)\) and vary \(\eta\) in \([H/(2N),2H/N]\). For \(N\ge m\) the phase-step bound keeps \(|y|\le13H<5\) and positivity and the mass bound give \(V>1/1024\) there. The latter follows from \(R\ge1/2\), \(V\ge R\min(V/U,1)\), and \(e^5<3^5\).

On the prefix the side phase increment is
\[
 \log\frac{1-\eta/2}{1-\eta}+\log\left(1+\frac{\eta T}{(2-\eta)V}\right).
\]
Its distance from \(\eta/2\) is at most \(3\eta^2\) at \(\eta\le1/6144\). Indeed the nominal log series tail is at most \(2\eta^2\), and the correction is at most \(6144\eta^3\). As \(H\le1/3\), the \(2N\) prefix rows contribute accumulated error at most \(4\eta\). The attachment adds at most \(2m\eta\). The phase target obeys \(|Y_{21}|\le\eta\) by its coefficient sum on the defect disk. Consequently
\[
 |y_{\rm end}(\eta)-Y_{21}(\eta)-(-H+N\eta)|\le(2m+5)\eta .
\]
For \(N\ge8(2m+5)\) this error is at most \(H/4\) throughout the bracket. Take \(N\) also large enough for its upper endpoint to be below \(eta_{41}\). The endpoint signs are opposite. Continuity selects \(eta_N\to0\) with exact phase match in the bracket. The compatible reader there has \(S>0\), and transfer and the centered jet give \(D_+=D_{\rm abs}=P_{41}(\eta_N)+O(\eta_N^{42})\). The all-word lower bound now gives the claimed liminf for both infima. [Exact lift and phase bracket constants](replay/verified/stdout)

## Replay and delivery

The standalone Python checks preserve the pinned input, original R636 proofs, source and mathematical replay streams, and record the new invocations, input and source hashes, stdin, stdout, stderr and exits. The initial graph attempt applied a full plus-block bound and used two addresses for graph coverage. The next attempt corrected the graph check and caught an equality assertion that used the sharper eigenvalue minimum with the coarser invariant constant. The completed check verifies the physical positive quadrant, graph coverage through four addresses and the stated rational invariant. The mathematical evidence is for trureturing-books #8453 and uses the model owned by trureturing. Root owns tracked delivery. Book verification uses hosted CI and Pages. From this directory, rerun the checker with `python3 -I -B check_c41.py`. [R636 replay invocation](replay/r636/invocation.json) · [C41 invocation](replay/verified/invocation.json) · [C41 exit](replay/verified/exit) · [Initial check](replay/c41/stderr) · [Second check](replay/c41-complete/stderr)
