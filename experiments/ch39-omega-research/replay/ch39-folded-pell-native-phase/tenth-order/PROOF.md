# Tenth-order minimum in the pinned Pell laboratory

Let \(P_9\) be the polynomial below and \(A=131665715/134217728\). For both signed and absolute loss,
\[
\inf_{w\text{ finite}} D(w,\eta)
  =P_9(\eta)+A\eta^{10}+O(\eta^{11})\qquad(\eta\downarrow0).
\]
The lower remainder is uniform over all finite depths, including the empty word. The matching positive-reader words have length \(O(\eta^{-1})\) for every sufficiently small real \(\eta>0\). The upper remainder and length bound are uniform across fractional phases, center-count choices and reserve-count floor changes. In particular the exact ninth-order budget fails at every depth for all sufficiently small positive \(\eta\), with uniform margin \(D-P_9\ge (A/2)\eta^{10}\).

The model is the fixed seed \(ww^{\mathsf T}/10\) for \(w=(2,1,1,-2)^{\mathsf T}\), the 64 chronological native gates at commit `33b070763fe518b562f133e8d4abe9b2ea54f734`, the reader \(B=E_{02}+E_{21}+E_{20}-E_{12}\), and retention \(c=1-\eta\) shared by every row. Each step performs gate conjugation, laboratory diagonal pinch, square and trace normalization. The losses are \(1-S/(2\sqrt{2})\) and \(1-|S|/(2\sqrt{2})\), respectively, with \(S=\operatorname{tr}(B\rho)\). On a winning reader the loss is \(D=1-(1-q-2b)F(y)\), where \(y=\log(v/u)\) and \(F(y)=\cosh(y/2)/\sqrt{\cosh y}\). The coefficients inherited from the ninth-order proof give
\[
P_9(\eta)=\frac7{32}\eta^2+\frac{19}{64}\eta^3+
 \frac{621}{2048}\eta^4+\frac{2269}{8192}\eta^5+
 \frac{15985}{65536}\eta^6+\frac{8147}{32768}\eta^7+
 \frac{1436639}{4194304}\eta^8+\frac{19062249}{33554432}\eta^9 .
\]
[R589 proof](originals/r589/PROOF.md) · [R590 lower review](originals/r590/lower/REVIEW.md) · [R590 upper review](originals/r590/upper/REVIEW.md)

## All-depth lower bound

Restrict to \(D\le P_9+2\eta^{10}\). For small \(\eta\) this lies in the R589 window \(D\le P_7+\eta^8\), where \(P_7\) is the truncation of \(P_9\) at degree seven. The inherited localization gives a winning reader and bounded \(\lambda\) in \(y=3\eta^3/16+\lambda\eta^4\). The ninth comparison is uniform and has the form
\[
D=P_7+A_\sigma\eta^8+(B_\sigma+\alpha\beta)\eta^9
   +\frac{\eta^8}{8}(\lambda-\beta+4\alpha\eta)^2+O(\eta^{10}),
\qquad \alpha=-301/8192,\quad\beta=15/64.
\]
Here \(\sigma\) is the last eight rows. A positive eighth-order gap rules out every nonminimal eighth-order coefficient because the ninth coefficients are bounded and the square is nonnegative. Among the eighth-order minimizers, a positive centered ninth-order gap rules out all but `00101021`, `01010120`, `10101021`, and `11010120`. In this set the square is \(O(\eta^{10})\). Thus
\[
y=\frac3{16}\eta^3+\frac{15}{64}\eta^4+z\eta^5,\qquad |z|\le C.
\]
The seed angle \(-\log(4/3)\) and uniform step bound \(|\Delta y|\le-\log(1-\eta)\) require at least nine rows for small \(\eta\) and place the last nine inlets at angles \(O(\eta)\). The depth-independent mass invariant gives \(\mu=(b,q,t)=O(\eta^2)\) there. [R589 localization](originals/r589/PROOF.md) · [R590 localization review](originals/r590/lower/REVIEW.md)

For each nine-row suffix, start a pure reference inlet with its terminal angle matched to the actual angle. At \(\eta=0\) the terminal angle map on pure inputs is the identity, so the analytic inverse exists and the pure inlet has angle \(O(\eta)\). Both trajectories lie in the same local box. The derivatives of a mass step in \((\mu,y)\) are \((O(\eta),O(\eta^2))\) and those of a phase increment are \((O(\eta),O(\eta^3))\), by the squared minor coordinates and the side correction \(\log(1\pm\eta t/(2av))\) with \(a=1-\eta/2\). These are the R590 estimates on the whole box. For the largest remaining mass and angle differences \(M_i,Y_i\), backward summation from equal terminal angles gives \(Y_i\le C\eta M_i+C\eta^3Y_i\). Forward summation gives \(M_i\le\|\delta\mu_i\|+C\eta M_i+C\eta^2Y_i\). The number of summands is at most nine in both estimates. Absorption and the one-step mass bound give \(\|\delta\mu_{i+1}\|\le C'\eta\|\delta\mu_i\|\). Nine applications to the \(O(\eta^2)\) inlet difference give \(O(\eta^{11})\) in the matched terminal loss. An exact control on `00101021` with inlet masses \((b,q,\sqrt{2}t)=\eta^2(1/5,1/7,1/11)\) gives a nonzero matched degree-ten loss difference of \(1/81920\). [Exact prefix control](replay/tenth.stdout)

Two exact rational recurrences agree for each of the twelve nine-row extensions through degree ten. They use normalized mass and direction \((v-u)/(v+u)\) in one calculation and unnormalized homogeneous squares with a rational pure inlet in the other. Both match the specified terminal angle coefficient by coefficient. The loss for each suffix has the form
\[
D=P_9(\eta)+\eta^{10}\left(A_\sigma^{(10)}
                     +\frac18(z-301/2048)^2\right)+O(\eta^{11}).
\]
The analytic Taylor remainder is uniform for bounded \(z\) and over this finite set of suffixes. The matched comparison transfers it uniformly over all prefixes. The exact numerators of \(A_\sigma^{(10)}\) over \(134217728\) are as follows. [Exact recurrences](verify_tenth.py) · [All twelve outputs](replay/tenth.stdout)

| Nine-row suffixes | Numerator |
| --- | ---: |
| `001010120`, `010101021`, `101010120`, `110101021` | 131665715 |
| `000101021`, `011010120`, `100101021`, `111010120` | 131692339 |
| `201010120`, `210101021` | 131666099 |
| `200101021`, `211010120` | 131692723 |

Dropping the square gives the lower estimate inside the window. Outside it, \(2>A\) gives the estimate directly.

## A minimizing positive-reader tail

The eleven addresses \((0,0,0,8,8,8,8,8,8,1,37)\) give rows `00010101021` and have terminal product \(P\) with \(P^{\mathsf T}BP=B\) when entered from the identity. Its last nine rows are `010101021`. The exact search folds each allowable next gate by left multiplication, labels its pulled-back frame and retains one address prefix per exact product. It checks the reader condition on the final products. The four minimizing nine-row strings each had zero positive-reader products when the search started from identity and used exactly nine addresses. The two additional initial side rows give four allowable positive-reader products for the chosen eleven-row string. The R589 tail `000101021` has the second numerator in the table. [Exact search and products](replay/tail.stdout)

Replace the old tail of nine rows by this tail in the R588 construction. The tail still has one center row and has two more sides, so remove one pair from the free coarse strip. All other blocks have identity product, and the same \(n,m,N,K\) formulas apply. In the notation of the R588 review the free length is now \(2h=s-24-p-8N-136K\). It remains even and has \(2h\eta=T+9+4\theta+O(\eta)\), with \(T=2\log(4/3)\) and \(\theta\) the fractional phase. Including the incoming positive sign, the new tail's lag-one contribution is \(-3\) and the previous tail's was \(-1\). Thus the baseline sum is \(J=2h-4j+g+5+8K\). The coarse endpoints still have the opposite leading signs from R588, and the exact sequence decreases \(J\) by one at every step. In the bounded-horizon equation \(y=B_{n,m}+\eta^3J/8+\eta^4 C+O(\eta^4)\), the weighted sum \(C\) changes by \(O(1)\) on each coarse step because only a bounded number of rows change and their replaced slots have equal nominal increments. The coarse step remains \(-\eta^3/8+O(\eta^4)\). The finite change of tail leaves the uniform medium and fine increment estimates valid by their common-suffix bounds. [R581 bounded-horizon equation](originals/r590/upper/originals/r581-phase-proof.md) · [R588 reserve construction](originals/r590/upper/originals/r588/REVIEW.md) · [R590 phase review](originals/r590/upper/REVIEW.md)

## Uniform phase resolution by exchanging adjacent fine blocks

Use the target \(y_*=(3/16)\eta^3+(15/64)\eta^4+(301/2048)\eta^5\). Run the coarse and medium stages against the smaller phase \(y_* - \eta^4/64\), with all fine blocks in choice \(V'\). The leading coarse and medium bounds cover this shifted target. In detail, the first coarse word below the shifted target has shortfall at most \(\eta^3/8+O(\eta^4)\), while the medium span is \((5/32)\eta^3+O(\eta^4)\). Choosing the last medium phase at or below the shifted target makes the remaining shortfall to \(y_*\) between \(\eta^4/64\) and \((17/64)\eta^4+O(\eta^5)\).

Index the \(K=\lfloor 2/(136\eta)\rfloor\) fine slots by \(i=0,\dots,K-1\) in chronological order. Their choices \(U',V'\) both have 136 sides and identical nominal increments. For every configuration of the other fine slots, replacing \(V'\) by \(U'\) in slot \(i\) increases the terminal phase by
\[
\eta^5 f(t_i)+O(\eta^6),\qquad
 f(t)=\frac{256e^{2t}}{(1+e^{2t})^2},\qquad t_i=-1+\frac{i}{K}.
\]
Indeed the actual inlet angle is \(-136(K-i)\ell+O(\eta)\), where \(\ell=\log(a/c)\). This follows from the nominal endpoint \(B_{n,m}=O(\eta^2)\), the fixed tail of eleven rows, and the uniform \(O(\eta^2)\) nominal tracking bound obtained by summing the side corrections \(O(\eta^3)\) over \(O(\eta^{-1})\) rows. Since \(136K\ell=1+O(\eta)\), the actual inlet is \(t_i+O(\eta)\). The uniform terminal single-block increment of R590 is \(\eta^5f(y_i)+O(\eta^6)\) at that inlet. Smoothness of \(f\) gives the claimed estimate. The uniformity over other choices follows from the common-suffix bound in the inherited proof, which uses the scaled length and the compact-angle invariant. [R590 single-block estimate](originals/r590/upper/REVIEW.md)

Write \(L_r\) for the terminal angle when the first \(r\) slots are \(U'\), and \(R_r\) for the angle when the last \(r\) slots are \(U'\). The increments are positive and uniformly \(O(\eta^5)\). The full span is at least \((16/51)\eta^4-O(\eta^5)\) because \(f(t)\ge256/12\) on \([-1,0]\). The shortfall over \(L_0\) lies uniformly in the interior of this span, by \(1/64>0\) and \(17/64<16/51\). Let \(r\) be the largest integer with \(L_r\le y_*\). The two margins and the uniform \(O(\eta^5)\) per-slot upper bound imply \(r\ge\varepsilon K\) and \(K-r\ge\varepsilon K\) for some fixed \(\varepsilon>0\) and all small \(\eta\). For the first inequality use \(y_*-L_0<L_{r+1}-L_0\), and for the second use \(L_K-y_*\le L_K-L_r\).

Starting from zero selected slots and summing the increment estimate for each subset gives
\[
R_r-L_r
=\eta^5\sum_{i=0}^{r-1}\bigl(f(t_{i+K-r})-f(t_i)\bigr)
 +O(K\eta^6).
\]
The function \(f\) is strictly increasing on \([-1,0]\), so \(f(u)-f(t)\) has a positive minimum on \(-1\le t\le u\le0\) with \(u-t\ge\varepsilon\). Each summand is at least that minimum. It follows that \(R_r-L_r\ge c_1\eta^4\) for some \(c_1>0\) and all small \(\eta\). Also \(0\le y_*-L_r<L_{r+1}-L_r=O(\eta^5)\), which gives \(R_r\ge y_*\).

Move the \(r\) selected slots from the left end to the right end by adjacent exchanges \(U'V'\to V'U'\). Compare each pair of configurations against the common configuration with \(V'\) at both sites. Their terminal angles differ by \(\eta^5(f(t_{i+1})-f(t_i))+O(\eta^6)=O(\eta^6)\), because \(t_{i+1}-t_i=1/K=O(\eta)\). The finite path starts at \(L_r\) and ends at \(R_r\). An equality or a consecutive sign bracket gives a terminal phase \(y=y_*+O(\eta^6)\). This uses only the endpoint signs and the bound on the absolute step. The length of the address word is unaffected by the number of exchanges because they only choose the order of the reserves.

All margins and bounds depend on fixed constants and the same \(O(1)\) integer floor errors as in R588. They apply simultaneously at resets, on approach to the next reset, both parities at integer center-count choices and each change of the reserve counts. The length is \(O(\eta^{-1})\) and the terminal pullback is \(+B\). The resulting \(z=301/2048+O(\eta)\) makes the phase square in the loss cost \(O(\eta^{12})\). Applying the nine-row transfer proves the upper estimate for both losses. [Retained native word replays](replay/finite.stdout)

## Evidence and scope

The two symbolic recurrences and exact tail search use the pinned model and the retained R589 and R590 inputs. The replay folds twelve native words with 108-digit decimal arithmetic using the full laboratory matrix update. The samples cover three values of \(Q\), phase resets, approach to the next reset, and both sides of center-count switches. The binary inputs are the native gate addresses in chronological order. The phase bounds and uniformity follow from the argument above. [Replay entry point](replay-checks.sh) · [Original paths and source digests](original-sources.json) · [Original inputs](inputs.sha256) · [Output checksums](outputs.sha256)

The R589 replay returned zero and its ninth-order stdout matched the archived bytes. The replay driver above uses system Python and SymPy 1.14.0 from the inherited `/tmp/tt-fourth-sympy` installation. The native search and matrix fold read the pinned Git objects from `/home/heca/trureturing`. [Original R589 replay exit](replay/r589-original.exit) · [Ninth-order byte comparison](replay/r589-byte-comparison.exit)

~~~bash
sha256sum -c inputs.sha256
sha256sum -c outputs.sha256
bash replay-checks.sh replay-new
cmp replay/tenth.stdout replay-new/tenth.stdout
cmp replay/tail.stdout replay-new/tail.stdout
cmp replay/finite.stdout replay-new/finite.stdout
~~~

The first exact run assumed the old native tail was tenth-minimal and failed its assertion. The corrected calculation exposes its positive gap. The first tail search assumed the target could be entered from identity using nine addresses and found no positive-reader product. The extended search supplied the eleven-address tail. Both initial inputs and exact receipts are preserved. [First exact receipt](failed-assumption/tenth.stderr) · [First tail receipt](failed-tail/tail.stderr)

This written proof concerns the fixed Pell laboratory as \(\eta\downarrow0\). A numerical certified cutoff, fixed-retention attainment, shortest passing lengths, and the global crossing remain open. Book verification is assigned to hosted CI and publication to Root.

The exact algebra used the SymPy workflow in Timothy Kassis, Vinayak Agarwal, Yuhuan He, Darshil Patel and Aubrey M. Brueckner (2026), *Scientific Agent Skills*, arXiv version 2. [Paper](https://doi.org/10.48550/arXiv.2609.00065)
