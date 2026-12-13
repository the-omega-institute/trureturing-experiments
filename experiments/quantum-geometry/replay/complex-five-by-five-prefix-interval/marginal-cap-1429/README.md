# Physical marginal bounds at trial 14.29

A finite-radius phase estimate bounds the leading rank-two traces of both physical marginals in the same complex pencil. It excludes the closed box
\[
 y\in[59/200,61/200],\quad z\in[11/200,13/200],\quad
 x_2\ge9999/10000,\quad x_4,x_5\in[3/25,137/1000].
\]
Here \(z\) is the marked trace surplus defined below. The exact directed margin exceeds \(7/1000\). A second comparison on a smaller box uses only the phase and scalar Haar bounds. [Central proof and earlier exact checks](../low-eigenline-1429/README.md)

The [Hermitian dilation replay](shared-phase.md) strengthens the comparison on the same closed box.
The [wide-tail replay](wide-tail.md) excludes the same latitude, trace and tail box for every admissible second singular square.
The [latitude and fifth-square extension](wide-tail-extension.md) enlarges the latitude range and lowers the necessary fifth-square cutoff.

## Hypotheses and notation

Let a Hermitian PSD operator on complex \(\mathbb C^5\otimes\mathbb C^5\) have expectation at most one on every complex unit product. Assume its leading-five eigenvalue sum, with multiplicities, satisfies \(\tau\ge \tau_0=1429/100\). Keep one PSD top-five truncation and factor and pad it into a complex \((5,5,5)\) trilinear contraction. Fix a least-spread coefficient slot \(i\), including ties, before selecting any direction. The three single-slot marginals \(H_i,H_L,H_R\) have trace \(\tau\), mean \(m=\tau/5\), and centered squared Frobenius norms \(h_s=\|H_s-mI\|_F^2\). Set \(m_0=\tau_0/5,\ y^2=4h_i/5,\ \Delta=h_L+h_R-2h_i\). The fixed pencil satisfies \(\|P(v)\|_{\rm op}\le\|v\|_2\).

For a unit \(w\), choose any matching left and right singular frames so \(D=P(w)=\operatorname{diag}(\sqrt{x_1},\dots,\sqrt{x_5})\) with \(1\ge x_1\ge\cdots\ge x_5\ge0\). Set \(T=\sum_i x_i\) and \(z=T-(m_0-y)\). Choose one orthonormal basis \(v_\alpha\) of \(w^\perp\), four vectors, and put \(A_\alpha=P(v_\alpha)\). Set \(b_{ab}=\sum_\alpha |(A_\alpha)_{ab}|^2,\ n_{ab}=b_{ab}+b_{ba}\) for \(a<b\), and \(\delta_a=1-x_a-b_{aa}\ge0\). Let \(q=x_1+x_2\) and \(I=\sum_{a,b\le2}b_{ab}\). The left and right leading-two traces in these frames are
\[
L=q+I+\sum_{i\le2<j}b_{ij},\qquad R=q+I+\sum_{i\le2<j}b_{ji}.
\]
These formulas come from the marginals \(\sum A_\alpha A_\alpha^*+DD^*\) and \(\sum A_\alpha^*A_\alpha+D^*D\), with optional transposes preserving the coordinate traces. Set \(\bar L=(L+R)/2\).

For each pair use \(U_{ab}=K(x_a,x_b)-2\pi_{ab}\) with
\[
K(a,b)=2-2\big(\sqrt{ab}-\sqrt{(1-a)(1-b)}\big)_+.
\]
The rectangle inequality gives \(n_{ab}\le U_{ab}\). Here an assigned \(\pi_{ab}\) can be zero or any known nonnegative lower bound for the actual loss. For \(c_{ab}=((A_\alpha)_{ab})_\alpha\) the actual loss is
\[
\left(\left|\sqrt{x_a x_b}+\langle c_{aa},c_{bb}\rangle\right|-\sqrt{\delta_a\delta_b}
+|\langle c_{ab},c_{ba}\rangle|\right)_+
-\left(\sqrt{x_a x_b}-\sqrt{(1-x_a)(1-x_b)}\right)_+ .
\]
The all-radius complex rectangle bound gives the first positive part at most \(\sqrt{(1-b_{ab})(1-b_{ba})}\le1-n_{ab}/2\). Reverse triangle and Cauchy–Schwarz applied to \((\sqrt{b_{aa}},\sqrt{\delta_a})\) and \((\sqrt{b_{bb}},\sqrt{\delta_b})\) give nonnegativity of the loss. In particular \(I\le I_{\max}=2-q+U_{12}\).

## Variable inequality with both marginal constraints

For every \(h>0\) put
\[
u_{ij}=\frac{1+h}{1+h-x_j},\quad v_{ij}=\frac{x_i}{1+h-x_j},\quad
H=8+\frac{4(2-q)}h\qquad(i\le2<j).
\]
The phase inequalities hold separately for each leading index and for each row or column. For the column at index \(i\) and a unit perpendicular coefficient direction \(v_\alpha\), write \(A=A_\alpha\). Test the contraction \(D+\sqrt h\,\zeta A\) on \(e_i+\sqrt h\,d\) over the four phases \(1,-1,\mathrm i,-\mathrm i\), with \(d\) depending on the phase and supported on \(j>2\):
\[
d_j=\frac{\zeta\sqrt{x_j}A_{ji}+\bar\zeta\sqrt{x_i}\,\overline{A_{ij}}}{1+h-x_j}.
\]
The squared cap is \((1+h)(1+h\|d\|^2)\). On expanding the output norm, the terms odd under \(\zeta\mapsto-\zeta\) average to zero. The terms of order \(h\) linear in \(d\), minus the \((1+h-x_j)|d_j|^2\) term from the cap and \(D\), leave the phase average of \(|\zeta\sqrt{x_j}A_{ji}+\bar\zeta\sqrt{x_i}\overline{A_{ij}}|^2/(1+h-x_j)\). This equals \((x_j|A_{ji}|^2+x_i|A_{ij}|^2)/(1+h-x_j)\). Drop the nonnegative term \(h^2\|A d\|^2\). Summation over \(\alpha\) yields
\[
\sum_{p\le2} b_{pi}+\sum_{j>2}\big(u_{ij}b_{ji}+v_{ij}b_{ij}\big)
\le 4(1+(1-x_i)/h).
\]
Apply the same test to \(D+\sqrt h\,\bar\zeta A^*\) to get the row inequality with \(b_{pi},b_{ji},b_{ij}\) transposed. This uses the full complex norm cap. The denominators are positive even at \(x_j=1\) and the proof includes singular-value ties and zeros. The averaged coefficient \(c_{ij}=(1+h+x_i)/(2(1+h-x_j))\) lies above the earlier central comparison first-order-in-\(h\) coefficient when \(x_j<1\), by the identity \(1/(d+h)=1/d-h/d^2+h^2/[d^2(d+h)]\) with \(d=1-x_j\).

For \(s\in[0,1]\), let \(a_{ij}=s u_{ij}+(1-s)v_{ij}\) and \(d_{ij}=(1-s)u_{ij}+s v_{ij}\). Add the two leading-index bounds in each orientation and take the row weight \(s\) and column weight \(1-s\). This yields \(I+\sum_{i\le2<j}(a_{ij}b_{ij}+d_{ij}b_{ji})\le H\). For any \(\lambda_L,\lambda_R\ge0\) the corresponding variable bound is
\[
\lambda_L(L-q)+\lambda_R(R-q)
\le H+(\lambda_L+\lambda_R-1)_+ I_{\max}
+\sum_{i\le2<j} \max(0,\lambda_L-a_{ij},\lambda_R-d_{ij})\,U_{ij}.
\]
Indeed the difference in objective is linear with internal coefficient \(\lambda_L+\lambda_R-1\), and each cross-pair residual is bounded by its largest nonnegative coefficient times its pair cap. The same-frame constraints separately give
\[
L\ge 2m-\sqrt{6h_L/5},\qquad R\ge 2m-\sqrt{6h_R/5},
\]
because the centered rank-two projectors have squared Frobenius norm \(6/5\). Thus a variable spectral necessity is that the right-hand side of the variable bound be at least \((\lambda_L+\lambda_R)(2m-q)-\sqrt{6/5}(\lambda_L\sqrt{h_L}+\lambda_R\sqrt{h_R})\). This uses the two traces without assuming equal marginals.

For the numerical boxes take \(s=1/2\) and \(\lambda_L=\lambda_R=c\ge1/2\). The variable inequalities specialize to
\[
2m-\sqrt{(3/2)y^2+(3/5)\Delta}\ \le\ \bar L\
\le q+\frac{H+(2c-1)I_{\max}+\sum_{i\le2<j}(c-c_{ij})_+U_{ij}}{2c}.
\]
The left-hand bound is Cauchy–Schwarz on the two square roots. The proof keeps the least-spread slot fixed and uses the base pencil only.

## Independently computed box margins

Both boxes use \(y\in[59/200,61/200]\) and \(z\in[11/200,13/200]\). The one-cell box uses \(x_2\ge99999/100000,\ x_4,x_5\in[3/25,13/100]\) and \(h=3/1000\). The larger box uses \(x_2\ge9999/10000,\ x_4,x_5\in[3/25,137/1000]\) and \(h=1/125\). Every endpoint is included. Both contain the earlier central comparison shifted band strictly in each guard that was widened.

On a cell write \(r\) for the lower endpoint for \(x_2\), and let \(\ell_j,u_j\) for \(j=3,4,5\) be the directed lower and upper square bounds. Specifically \(T_\ell=m_0-y_h+z_\ell,\ T_h=m_0-y_\ell+z_h,\ \ell_3=T_\ell-2-u_4-u_5,\ u_3=T_h-2r-\ell_4-\ell_5\). For the upper marginal envelope use \(c_j=(1+h+r)/(2(1+h-\ell_j))\), the pivot \(c=c_3\), \(H_h=8(1+(1-r)/h)\), \(Z_0=4(1-r)\) by \(K(r,r)=4(1-r)\), and \(V_j=2K(r,\ell_j)\) rounded up. Since \(q+I_{\max}\le2+Z_0\), a cell upper bound is
\[
U=2+Z_0+\frac{H_h+\sum_{j=3}^5(c_3-c_j)V_j}{2c_3}.
\]
All numerical rectangle losses are set to zero, so any positive losses can only tighten the bound.

Put \(F=2e_2-4T+6\) and \(B(y)=25((71/125)^2-y^2)/24\). The Haar formula in the [crossing-localization replay](../low-eigenline-1429/README.md) and latitude quadrature give \(F(w)\le25\mathbb EF\le B(y)-(5/6)\Delta\) for every unit \(w\). Here \(m\le3\) follows from the nonnegative expected \(\operatorname{tr}(P^*P-(P^*P)^2)\). At the new \(y\) endpoints, evaluating the symmetric multiaffine \(F\) at the six vertex types of \([21/100,1]^5\) gives a strict minimum reserve \(6139/320000\) above \(B(y_\ell)\) for the full latitude range. Thus every direction has \(x_5<21/100\). Likewise the vertex check on \([0,1]^5\) gives \(F\ge2e_4-4e_5\). Since \(e_5/e_4=1/(\sum_j1/x_j)\) for positive squares, this implies \(F\ge\gamma e_4\) with \(\gamma=71/46\), and continuity covers zero squares. The fourth-exterior Haar coefficient weights from PR3690 give
\[
S(x)+\beta\mathcal D_4+(5/6)\Delta\le B(y),\qquad
S=F+(\gamma/54)e_4,\quad\beta=5\gamma/216.
\]
The first-order squared norm is \(\mathcal D_4=\sum_\alpha\|[t]\Lambda^4(D+tA_\alpha)\|_F^2\). The ignored Haar terms are nonnegative. At fixed trace \(S\) is Schur-concave, since balancing a pair increases its product with coefficient \(2+(\gamma/54)e_2\) of the other three. The ordered packet \((1,1,T-2-\ell_4-\ell_5,\ell_4,\ell_5)\) majorizes the cell spectra by its four prefix sums. Its score increases with \(T\) since its trace slope is \(2(\ell_4+\ell_5)+(\gamma/54)(\ell_4+\ell_5+2\ell_4\ell_5)>0\). Evaluate at \(T_\ell\) to get \(S_\ell\).

For the one-cell box set the derivative credit to zero. For the larger box retain the following derivative floor in each cell. The off-diagonal weights in \(\mathcal D_4\) are \(W_{ab}=\prod_{k\notin\{a,b\}}x_k\). For the principal minors, set \(J=x_2x_3x_4x_5\). Their squared norm is bounded below by \(\sum_a (J/x_a)b_{aa}\) because all five principal weights are at least \(J\) and \(\sum_k\|\sum_{a\ne k}c_{aa}/\sqrt{x_a}\|^2=\sum_a\|c_{aa}/\sqrt{x_a}\|^2+3\|\sum_a c_{aa}/\sqrt{x_a}\|^2\). All spectra in the cells are positive. Set
\[
 \omega=r^2\ell_5,\quad w_{12}=\ell_3\ell_4\ell_5,\quad
 (w_3,w_4,w_5)=(r\ell_4\ell_5,r\ell_3\ell_5,r\ell_3\ell_4),\quad a_j=\omega-w_j .
\]
The tail-only pairs have weights at least \(\omega\). Cross weights and principal weights for indices \(3,4,5\) are bounded below by the corresponding \(w_j\). Since \(\sum_{a<b}n_{ab}=\tau-5+\sum_a\delta_a\), the baseline \(\omega\sum_a\delta_a\) covers the principal deficit debits \(w_j\delta_j\). The replay checks \(\omega\ge w_j,w_{12}\). Writing \(N_j=\sum_{i\le2}n_{ij}\), we have \(N_j\le V_j\) and \(\sum c_jN_j\le H_h\). For any \(\eta\ge0\), the maximum possible saving \(\sum a_j N_j\) is at most \(\eta H_h+\sum_j(a_j-\eta c_j)_+V_j\). The exact certificate minimizes this expression over \(0,a_3/c_3,a_4/c_4,a_5/c_5\). The three positive ratios are its possible breakpoints. Therefore
\[
D_\ell=\omega(\tau_0-5)-(\omega-w_{12})Z_0+\sum_jw_j(1-u_j)
-\min_{\eta}\big(\eta H_h+\sum_j(a_j-\eta c_j)_+V_j\big)
\]
is a valid floor. The floor includes every matching frame.

The replay forms \(A_{\rm rem}=B(y_\ell)-S_\ell-\beta D_\ell\) or uses zero derivative credit for the one-cell primary calculation. If \(A_{\rm rem}<0\) the Haar inequality already excludes the cell. Otherwise \(\Delta\le(6/5)A_{\rm rem}\). The directed lower marginal bound is \(2m_0-\sqrt{(3/2)y_h^2+(18/25)\max(0,A_{\rm rem})}\), rounded down. It compares this with \(U\) through both a directed square-root calculation and the independent squared comparison with \(2m_0-U>0\). The larger box is divided into eight equal closed subintervals in each of \(y,z,x_4,x_5\). The replay retains equality faces when intersecting with \(x_4\ge x_5\), giving 2752 cells. It recomputes all data from rational endpoints with directed radicals and uses no inherited numerical margins.

## Exact scalar controls

At \(y=3/10,z=5967/100000\) each control uses \(x_1=x_2=1,\ x_4=x_5=f,\ x_3=T-2-2f\), saturated diagonal entries \(b_{ii}=1-x_i\), and \(b_{ij}=b_{ji}=n_{ij}/2\). The result includes the exact masses, the two matching-frame trace values and their admissible spreads. If a side spread exceeds its diagonal contribution, a single symmetric off-diagonal pair in a Hermitian marginal matrix can supply the discrepancy, and the replay checks positivity of such a matrix. These controls pertain to scalar relaxations of the tensor constraints.

The control at \(f=3/25\) belongs to the larger box. Both leading marginal traces are \(134/25\), with \(h_L=h_R=9/80\) and \(\Delta=0\). It passes the two charged rectangle ceilings with assigned loss \(1/1000\) on \(14,25\), the remaining pair ceilings, the total identity, both marginal floors and the Haar comparison using the principal-plus-off-diagonal derivative lower objective. Its reserve is \(4570499503/828000000000\). Its finite-radius pooled left side at \(h=1/125\) is \(1289833027/155481400>8\), violating each oriented leading-index phase inequality by symmetry. This disproves exclusion from those weaker constraints alone.

The control at \(f=1/1000\) keeps the same \(y,z,x_1,x_2\) and has both leading traces \(267/50\). It passes the same scalar tests with assigned loss \(1/200\) on \(14,25\) and Haar reserve \(301272845837/36800000000000\). The supremum of its pooled phase left sides over positive radii is the limit \(2733760/345897<8\) at zero radius, since at \(x_1=x_2=1\) the coefficients decrease with \(h\). Thus even retaining the oriented leading-two phase tests and both marginal floors leaves room in this scalar relaxation when the tail guard is dropped. The spectra and masses in both controls specify obstructions to implications between relaxations. Actual low-tail realization and full central or whole-trial exclusion remain open here.

An asymmetric bridge gives an all-trace exclusion and two central exclusions that include \(x_5=0\). Five exact overlaps connect the new regions to the R452 asymmetric box and both R452 low-fifth panels. The rational replay certifies 418 closed cells. [Asymmetric bridge proof and replay](asymmetric-connected-bridge.md)

Three actual coefficient Gram rows and one pooled physical-trace row extend the low-fifth panels and asymmetric bridge to the first upper latitude endpoint. Four positive-volume spectral overlaps connect the rows, and the exact replay certifies 71,068 passing cells. [Central-to-outer proof and replay](central-outer-connected-guard.md)

## Exact replay

Run the [standard-library replay](replay.py) with assertions enabled from this directory.

    python3 -IBS replay.py

It checks the directed margins and the spectra used to test which assumptions each inequality needs.

The [pooled physical marginal trace bound](pooled-trace.md) uses the physical-slot principal-minor bound to constrain the leading three directions on the extended latitude. Run the [pooled replay](pooled-trace.py) with python3 -IBS from this directory.

The [charged three-plane comparison](charged-three-plane.md) excludes a closed central box with both tail squares between \(17/200\) and \(19/200\). Its exact arithmetic is in the [charged replay](charged-three-plane.py).

The [closed tail union](closed-tail-union.md) gives an all-head fifth-square cap of \(113/1000\) and six more exclusions at large second square. It includes a scalar comparison at zero tail squares.

The [saturated double-zero exclusion](saturated-double-zero.md) uses the full complex pencil cap to rule out the reported zero-tail spectral face. Its [exact replay](saturated-double-zero.py) checks the second-minor identities and rational gap.

The four closed double-zero boxes impose separate ceilings on \(1-x_2\), \(x_4\), and \(x_5\) at every slice trace under the least-spread hypotheses. The exact replay uses 194 closed intervals. [Proof and replay](least-spread-double-zero-coupled.md)

R449 extends the central exclusion through two low-tail boxes and five strips that meet the closed tail union. Its mixed second-minor inequality continues the #3709 double-zero argument into positive tails and unsaturated heads. The proof records the overlaps and the residual of the combined cover, and the replay checks 5,942 closed cells with exact rational bounds. [Proof and replay](adjacent-central-continuity.md)

The actual coefficient Gram also bounds the mixed first-minor error and excludes a closed 2,096-cell panel inside the previous residual, with margin at least \(1001/100000\) on the \(15A_C\) scale. [Gram bound and replay](actual-coefficient-gram-panel.md)

Two more closed panels extend the cover at low positive fifth square, with second square at least \(99999/100000\) and \(9999/10000\), respectively. The exact replay certifies 9,873 cells, and the proof gives the portions added to the earlier cover. [Low fifth-square panels and replay](central-remaining-connected-guard.md)

The [transverse cross-block cap](transverse-cross-block-cap.md) sharpens the uniform \(2\times3\times4\) mass ceiling to \(6-2\sqrt{3/7}\) and excludes four further closed regions using the actual coefficient Gram.
