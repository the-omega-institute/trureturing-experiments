# Sharp two-wing compatibility with a common herald

For Book #8453, consider the normalized complex four-slot Pell code, independent uniform product probes, and one accepted branch committed before the terminal settings. If a four-sign parent gives the actual joint laws, the pooled probability of both matched signs being correct is at most
\[
q^2=\frac{3+2\sqrt2}{8},\qquad q=\frac{2+\sqrt2}{4}.
\]
A fixed pre-setting instrument with two local record registers attains this ceiling with all 16 parent assignments active and three distinct positive yields. A rational member of the same instrument family gives pooled success \(25/36\).

## Product axes and probes

In quaternion order \(1,i,j,k\), let \(L_r\) and \(R_r\) denote left and right multiplication by the unit \(r\), and let \(\mathrm i\) denote the complex scalar. The signed axes are
\[
A_Z=-\mathrm i L_k,\quad A_X=\mathrm i L_j,\qquad
B_Z=-\mathrm i R_k,\quad B_X=\mathrm i R_i.
\]
Write contexts in left-then-right order throughout this proof and replay. In that order the products for \(ZZ,ZX,XZ,XX\) are \(-L_kR_k,L_kR_i,L_jR_k,-L_jR_i\). The original #3751 context labels use the right wing first. [#3751, operators and context labels](https://github.com/the-omega-institute/trureturing-experiments/blob/6c91990e2737f95108fb6b56e56dcccf6f3405a6/experiments/ch39-omega-research/replay/ch39-pell-real-readout-obstruction.md#L6-L28)

Let \(Z=\operatorname{diag}(1,-1)\) and let \(X\) exchange the basis vectors. Put \(a_Z=-Z,\ a_X=X,\ b_Z=Z,\ b_X=-X\). The coordinate change from the quaternion basis to \(00,01,10,11\) is
\[
U=\frac1{\sqrt2}\begin{pmatrix}
0&\mathrm i&1&0\\
1&0&0&-\mathrm i\\
\mathrm i&0&0&-1\\
0&-1&-\mathrm i&0
\end{pmatrix}.
\]
Multiplication of these matrices using the quaternion table gives \(U^\dagger U=I\), \(UA_i=(a_i\otimes I_2)U\), and \(UB_j=(I_2\otimes b_j)U\). The two local pairs are traceless Hermitian anticommuting involutions. With
\[
P_i^s=(I_2+s a_i)/2,\qquad Q_j^t=(I_2+t b_j)/2,
\]
the matched input \(\rho_{ijst}=P_i^s\otimes Q_j^t\) is rank one, and its ideal joint law at context \((i,j)\) is the point mass at \((s,t)\). There are 16 inputs and \(\sum_{ijst}\rho_{ijst}=4I\), since the four products at each of the four contexts resolve the identity. The replay verifies all four single-axis intertwinings and all four quaternion product signs.

## Acceptance, joint laws, and the score

The referee draws \((i,s)\) and \((j,t)\) independently and uniformly. The apparatus receives the prepared state, with the labels held by the referee. One nonzero completely positive trace-nonincreasing map \(\mathcal E\) describes the accepted branch. Its rule uses the upstream record and commits acceptance before the referee draws independent uniform settings \((x,y)\). The settings are drawn also on failed trials. For \(H=\mathcal E^*(I)\), the yield on input \(\rho\) is \(p_\rho=\operatorname{tr}(H\rho)\), with \(0\le H\le I\). Acceptance may depend on the input and correlate the two wings.

Let \(J^A_u,J^B_v\) be local four-outcome POVMs, with \(u=(u_Z,u_X), v=(v_Z,v_X)\) and entries in \(\{\pm1\}\). If their algebras commute, \(T_{uv}=J^A_u J^B_v\) is a POVM. Its \((u_x,v_y)\) marginal equals the product of the local binary effects. Assume this marginal gives the actual joint readout at \((x,y)\). The argument also applies to any supplied global parent \(T_{uv}\) of these four joint laws. In finite dimensions, when only the local parents' existence and cross-wing commutation of the terminal effects are given, one can place each parent in its wing's generated unital algebra. Average its effects over the compact unitary group of the commutant of that algebra. This preserves positivity, normalization and the specified marginals. The averaged effects belong to the double commutant, which equals the generated algebra. The two resulting parent algebras commute.

Define \(G_{uv}=\mathcal E^*(T_{uv})\). The \(G_{uv}\) are positive and sum to \(H\). At positive yield the conditional law is
\[
\Pr(a,b\mid \rho,x,y,\mathrm{accepted})
=\frac{\sum_{u_x=a,\,v_y=b}\operatorname{tr}(G_{uv}\rho)}
       {\operatorname{tr}(H\rho)} .
\]
At zero yield every accepted outcome has zero weight, so the conditional law is undefined and the cell contributes zero to both pooled sums. The matched event contributes a common prior factor \(1/64\) for each probe and its matched context. With \(n_{ijst}=\sum_{u_i=s,\,v_j=t}\operatorname{tr}(G_{uv}\rho_{ijst})\), the score therefore satisfies
\[
\begin{aligned}
S&=\frac{\sum_{ijst}n_{ijst}}{\sum_{ijst}\operatorname{tr}(H\rho_{ijst})}
  =\frac{\sum_{uv}\operatorname{tr}(G_{uv} W_{uv})}{\operatorname{tr}H},\\
W_{uv}&=\frac{P_Z^{u_Z}+P_X^{u_X}}2\ \otimes\
        \frac{Q_Z^{v_Z}+Q_X^{v_X}}2 .
\end{aligned}
\]
The first numerator regroups by \((u,v)\), producing \(4\sum_{uv}\operatorname{tr}(G_{uv}W_{uv})\). The yield sum equals \(4\operatorname{tr}H>0\). This is the yield-weighted mean of the positive-yield matched conditional scores.

A common success effect alone would allow setting-dependent accepted maps. For example, an upstream device chooses two uniform axes, measures them sharply and records their axes and signs. Filtering for agreement of the stored axes with the later settings gives \(H_{xy}=I/4\) at each context and perfect accepted matched scores. Those setting-dependent filters produce different accepted maps and violate the pre-setting commitment.

## Spectrum and equality

Let \(C_u=u_Za_Z+u_Xa_X\) and \(D_v=v_Zb_Z+v_Xb_X\). Each squares to \(2I_2\) and has trace zero. The two local factors of \(W_{uv}\) are \(I_2/2+C_u/4\) and \(I_2/2+D_v/4\), with spectrum \(\{q,1-q\}\) each. The product spectrum, with multiplicities, is \(\{q^2,1/8,1/8,(1-q)^2\}\). Positivity of \(\operatorname{tr}[G_{uv}(q^2I-W_{uv})]\) gives \(S\le q^2\). The pooled miss probability is at least \((5-2\sqrt2)/8\), and some positive-yield matched cell has at least this miss probability.

The trace gap vanishes exactly when every \(G_{uv}\) is supported in the kernel of \(q^2I-W_{uv}\). Indeed for positive matrices \(G,B\), \(\operatorname{tr}(GB)=\|B^{1/2}G^{1/2}\|_{\mathrm{HS}}^2\). Define the rank-one projections
\[
R_u^A=(I_2+C_u/\sqrt2)/2,\quad R_v^B=(I_2+D_v/\sqrt2)/2,\quad
R_{uv}=R_u^A\otimes R_v^B .
\]
Then equality holds exactly when \(G_{uv}=\lambda_{uv}R_{uv}\) with \(\lambda_{uv}\ge0\), including zero effects. For a prescribed nonzero \(H\le I\) and free choice of map and apparatus, equality is possible exactly when \(H=\sum_{uv}\lambda_{uv}R_{uv}\). Sufficiency follows by measuring those effects together with \(I-H\) for rejection and placing the two accepted labels in separate local registers. For \(H=R_{++,++}\) and the sole accepted record \((++,++)\), the distinct yields are \(q^2,1/8,(1-q)^2\), and the pooled score equals \(q^2\). For any scalar \(H=hI\), \(0<h\le1\), use \(G_{uv}=hR_{uv}/4\). The normalized parent has factor effects \(R_u^A/2,\ R_v^B/2\), whose binary marginals have Pauli coefficient \(1/\sqrt2\). Every matched cell then has yield \(h\) and conditional score \(q^2\).

If only one wing is compatible, winning both signs still requires winning that wing. For a compatible left wing, sum over the four right probe states to give \(2I_2\) on the right. The resulting score for the left sign is a positive parent average of the operators \((P_Z^{u_Z}+P_X^{u_X})/2\otimes I_2\), each bounded by \(qI\). The right-wing case uses the corresponding right operators. A scalar-success channel followed by the indicated noisy parent on the compatible wing and sharp readout on the other gives score \(q\) in every matched cell. Thus \(S>q^2\) rules out simultaneous compatibility, and \(S>q\) rules out compatibility of either wing, under the stated joint-law and timing hypotheses.

## A correlated instrument with positive yields in all cells

Take \(0\le c\le 1/\sqrt2\). The upstream parents
\[
L_u=(I_2+cC_u)/4,\qquad R_v=(I_2+cD_v)/4
\]
are positive, with eigenvalues \((1\pm c\sqrt2)/4\), and each sums to \(I_2\). Measure their product and accept with probability \(w_{uv}=(2+u_Zv_Z)/4\). An upstream draw of two fair bits realizes both possible values \(1/4,3/4\). The input effects of acceptance and rejection are \(G_{uv}=w_{uv}L_u\otimes R_v\) and \((1-w_{uv})L_u\otimes R_v\). Their sum over both branches and all records is \(I\). The accepted map is
\[
\mathcal E(\rho)=\sum_{uv}\operatorname{tr}(G_{uv}\rho)|u,v\rangle\langle u,v|.
\]
For each eigenpair \((g,e)\) of \(G_{uv}\), the Kraus operator \(\sqrt g|u,v\rangle\langle e|\) contributes to this map. The Kraus Gram sum is \(H=\sum_{uv}G_{uv}\le I\). The output space is \(\mathbb C^4\otimes\mathbb C^4\), and its two local register basis measurements have commuting projectors whose products are the \(|u,v\rangle\langle u,v|\). Terminals report \(u_x,v_y\) from their own registers. Thus the map, herald and parent implement the full joint readout with acceptance committed upstream.

Summation over record signs gives
\[
H=\frac12I+\frac{c^2}{4}a_Z\otimes b_Z,\qquad
\operatorname{tr}(G_{uv}\rho_{ijst})
= w_{uv}\frac{(1+c s u_i)(1+c t v_j)}{16}.
\]
The latter follows from \(\operatorname{tr}(a_i a_k)=2\delta_{ik}\) and its right-wing counterpart. Put \(q_c=(1+c)/2\). For matched wins the restrictions \(u_i=s,v_j=t\) fix the two factors and leave four assignments. Their average of \(u_Zv_Z\) equals \(st\) for \(ZZ\) and zero for the other contexts. Hence the unnormalized win weight is \((2+st)q_c^2/4\) for \(ZZ\), and \(q_c^2/2\) otherwise. The yield is \(1/2+c^2st/4\) for \(ZZ\), and \(1/2\) otherwise. The minimum yield is at least \(3/8\). Summing gives total yield \(8\), total accepted win weight \(8q_c^2\), and pooled score \(q_c^2\). In particular the unconditional probability of a matched accepted trial is \(8/64=1/8\).

| Matched input | Count | Yield at \(c=2/3\) | Conditional win at \(c=2/3\) | Yield at \(c=1/\sqrt2\) | Conditional win at \(c=1/\sqrt2\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(ZZ,\ st=+1\) | 2 | \(11/18\) | \(75/88\) | \(5/8\) | \(6q^2/5\) |
| \(ZZ,\ st=-1\) | 2 | \(7/18\) | \(25/56\) | \(3/8\) | \(2q^2/3\) |
| \(ZX,XZ,XX\) | 12 | \(1/2\) | \(25/36\) | \(1/2\) | \(q^2\) |

At \(c=1/\sqrt2\), \(G_{uv}=(w_{uv}/4)R_{uv}\) with every \(w_{uv}>0\), so the equality criterion holds on all 16 assignments. The \(ZZ\) same-sign cells can individually score above the pooled ceiling. At \(c=2/3\), all output probabilities are rational, and the unweighted mean of the matched conditional wins is \(2525/3696\), compared with the pooled \(25/36\). For the \(XX++\) probe, the accepted \(Z\) records on both wings have zero individual means and product expectation \(1/2\). The raw \(Z\) records are fair and independent on this probe, so reweighting by \(w_{uv}\) generates this correlation.

## Pinned scope and exact replay

#3751 proves a per-context worst-case total-variation bound of \(1/2\) for quaternion-real POVMs on the normalized complex code. Complex conjugation exchanges the two opposite-sign matched probe states in each pair, which share a real POVM's law but have distinct ideal point masses. Parity plus a fair sign attains \(1/2\) and gives the full ideal law on real input states. The compatibility theorem here allows complex effects and pools the matched accepted results over all four contexts. The two-register attainer's input effects can distinguish conjugate probes, even though its output records are classical. [#3751, original real-readout bound and replay](https://github.com/the-omega-institute/trureturing-experiments/blob/6c91990e2737f95108fb6b56e56dcccf6f3405a6/experiments/ch39-omega-research/replay/ch39-pell-real-readout-obstruction.md#L30-L49)

#3754 uses a common accepted map on the same code to prove scalar success under exact conditional reproduction of one nonconstant effect on all full-rank inputs, sharpened to intertwinings for the sharp local effects. Its three-input midpoint inequality is attained at error \(1/32\). The present instrument has unequal yields and only aims to attain the pooled compatibility ceiling on the matched probes. [#3754, original common-map and midpoint scope](https://github.com/the-omega-institute/trureturing-experiments/blob/774b8c2f96c0c4a029143b19ef58cc37b37e41a5/experiments/ch39-omega-research/replay/ch39-pell-common-herald-midpoint.md#L7-L72)

From the experiment repository root, run the standard-library replay with assertions enabled.

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-pell-two-region-compatibility.py
~~~

The standalone script uses standard-library rational arithmetic in \(\mathbb Q(\sqrt2)\). For each parameter it checks 16 preparations, 16 register assignments and 64 preparation/context combinations. The table records four unnormalized accepted weights per combination and a failure probability per preparation, valid at each setting. Multiply these entries by \(1/64\) for the corresponding joint trial probabilities, or divide the accepted weights by the positive yield for the conditional joint law. The script checks the spectrum, marginal effects, acceptance and rejection normalization, and equality of the probability-sum and operator-trace scores. It also checks the scalar and rank-one attainers and a control with seven zero-yield cells and a positive pooled denominator. The theorem and replay concern finite-dimensional models. Experimental preparation of the complex probes and folded transport to physically separated terminals require independent evidence.
