# Finite-sample confidence for signed phase readouts

Let \(\rho=C/25\) for a real symmetric positive semidefinite Gram \(C\) with trace 25 on \(\mathbb R^5\otimes\mathbb R^5\). Write \(C^\Gamma=I+V-X\), with \(V\) the even defect and \(X\) the odd part under the second partial transpose. Use the 25 scheduled product bases, with scores formed from signed local ports. All measurements use independent copies of the same state, calibrated phases, and fixed numbers of copies per setting. [Signed phase protocol](flat-product-phase-readout.md)

## The observed scores

A basis contains four active rectangles, one for each pair of two-dimensional local outcome planes. For rectangle \(r\), record \(Z_r=st\) if both outcomes fall in its planes, with port signs \(s,t\); record zero otherwise. Each shot has at most one nonzero score among the four. The plane probability \(h_r=\mathbb E Z_r^2\) is the sum of the four coordinate probabilities in \(r\). If \(H_b=\sum_{r\in b}h_r\) for basis \(b\), the four-dimensional score is zero with probability \(1-H_b\), and equals \(\pm e_r\) with probability \((h_r\pm\mathbb E Z_r)/2\). Its covariance is \(\operatorname{diag}(h)-\mu\mu^{\mathsf T}\), where \(\mu\) is the vector of means.

At exact quadrature the coefficient estimate is \(-25\overline Z_r/4\). For two settings with actual phases \((\phi_r,\psi_r)\) and \((\phi_r,-\psi_r)\), use the same oriented pairs and the actual signed sine product \(g_r=\sin\phi_r\sin\psi_r\ne0\). The estimate is
\[
 \widehat x_r=-\frac{25}{8g_r}(\overline Z_{r,+}-\overline Z_{r,-}).
\]
In both cases the mean is the true odd coefficient \(x_r\). A certified lower bound on \(|g_r|\) bounds the variance and shot-size parameters below. If the measured phases can deviate from exact conjugation or the reconstruction uses a nominal gain, include a separate bound on the resulting deterministic bias. Write the estimator as \(\widehat x_r=\sum_j a_{rj}\overline Z_{rj}\), where \(j\) indexes the setting or the two conjugate settings in the scheduled basis of \(r\) and \(n_{bj}\) counts its copies. Define
\[
 q_r=\sum_j a_{rj}^2/n_{bj},\qquad w_r=\max_j |a_{rj}|/n_{bj}.
\]

## Simultaneous error bounds

For a sum of independent real variables \(Y_i\) with \(|Y_i|\le w\) and \(\sum_i\mathbb E Y_i^2\le v\), put
\[
 B(v,w,L)=\sqrt{2vL}+wL/3 .
\]
Each one-sided deviation from the mean exceeds \(B\) with probability at most \(e^{-L}\). Indeed
\[
 \log\mathbb E e^{t(Y_i-\mathbb E Y_i)}
 \le \mathbb E(e^{tY_i}-1-tY_i)
 \le \frac{t^2\mathbb E Y_i^2}{2(1-|t|w/3)}
\]
when \(|t|w<3\), by expanding the exponential and using \(k!\ge2\cdot3^{k-2}\) for \(k\ge2\). Sum these bounds and apply Chernoff at \(t=\sqrt{2L/v}/(1+(w/3)\sqrt{2L/v})\) for \(v>0\). The case \(v=0\) gives a deterministic sum.

With a common failure allowance \(\alpha\) for the coefficient intervals, use \(B(q_r h_r,w_r,\log(200/\alpha))\) for each of the 100 coefficients. The factor 200 counts the coordinates and the two tails.

For a basis \(b\), the \(\ell^1\) error of its four coefficients is the maximum of 16 signed sums. For any such choice of signs, the exclusive scores give second-moment proxy \(\sum_{r\in b}q_r h_r\) and largest shot bound \(\max_{r\in b}w_r\). Use \(L=\log(400/\beta)\) to cover all 25 basis errors with failure probability at most \(\beta\).

A matrix row indexed by \(c=(i,j)\) has 16 potentially nonzero entries in \(X\), with coefficient signs fixed by the orientations. Each entry uses the rectangle \(\{i,k\}\times\{j,\ell\}\) for some \(k\ne i\), \(\ell\ne j\). Its local basis midpoints are \(3(i+k)\) and \(3(j+\ell)\) modulo five, so the 16 entries come from 16 distinct product bases. For a fixed sign choice, a row error has second-moment proxy
\[
 v_c=\sum_{r\ni c}q_r h_r,\qquad
 w_c=\max_{r\ni c}w_r .
\]
Here \(r\ni c\) ranges over the 16 rectangles containing \(c\). The signed sums use independent shots across these bases. The maximum over all \(2^{16}\) signs equals the absolute row sum. Taking a union bound over the 25 rows and the sign choices gives
\[
 \|\widehat X-X\|_{\rm op}
 \le \max_c B(v_c,w_c,\log(25\cdot2^{16}/\chi))
\]
with probability at least \(1-\chi\). Each error matrix is real symmetric, so its maximum absolute row sum bounds its operator norm. The row estimates may share shots with each other and with the coefficient estimates. The three reported conclusions therefore hold together with probability at least \(1-\alpha-\beta-\chi\).

## Certified population bounds

Exact real product flatness gives \(h_r=4/25\) for every rectangle. Otherwise, one independent coordinate measurement sample of size \(N_0\) gives empirical masses \(\widehat h_r\), \(\widehat H_b\), and \(\widehat S_c\) for \(S_c=\sum_{r\ni c}h_r\). Each \(\widehat S_c\) is the mean of the number of row-\(c\) rectangles containing the observed cell. For an observation at cell \(d=(d_1,d_2)\), that number is
\[
 (1+3\mathbf 1_{d_1=i})(1+3\mathbf 1_{d_2=j})\in\{1,4,16\}.
\]
Set \(t=\sqrt{\log(150/\alpha_0)/(2N_0)}\). The 150 one-sided Hoeffding bounds hold jointly except with probability \(\alpha_0\). They give caps \(\min(1,\widehat h_r+t)\), \(\min(1,\widehat H_b+t)\), and \(\min(16,\widehat S_c+15t)\), respectively. Substitute the individual mass caps in the second-moment proxies. The group and row proxies can also be bounded by the group or row mass cap times the largest \(q_r\) in that group or row. Use the smaller certified bound for each. For every pilot record whose caps contain the true populations, the conditional probability of a phase failure is at most \(\alpha+\beta+\chi\). If the pilot determines the phase design, fix that design and its counts before measuring fresh copies. Averaging over pilot records gives unconditional failure probability at most \(\alpha_0+\alpha+\beta+\chi\).

At exact flatness, 2,000,000 independent shots per quadrature basis give 50,000,000 shots total. With \((\alpha,\beta,\chi)=(1/50,1/100,1/50)\), simultaneous raw error bounds of \(0.008\) per coefficient, \(0.017\) per group, and \(0.044\) in operator norm hold with probability at least \(0.95\). The associated trace-one bounds divide these numbers by 25. The replay encloses the logarithms and square roots by rational arithmetic.

For a separately certified \(\|V\|_{\rm op}\le\eta\), a row error bound \(R\) and an enclosure \([a,b]\) for \(\lambda_{\max}(\widehat X)\) give a raw partial-transpose minimum eigenvalue interval \([1-b-R-\eta,1-a+R+\eta]\). Its lower endpoint can certify PPT and its upper endpoint can certify NPT. The even bound must hold for the PSD model before establishing PPT. For example, the four real signed ports give \(\eta=\sqrt{25d^2+400\epsilon^2}\) when the true raw coordinate deviation is at most \(d\) and the true raw four-port deviation is at most \(\epsilon\). Add the even calibration failure probability by a union bound. [Real calibration](flat-product-calibration.md) · [Four-port calibration](flat-product-four-port-calibration.md)

## Copy counts for the exact fixtures

With exact flatness, exact quadrature and \(n\) shots per basis, set \(A=25/4\), \(S=64/25\), and \(L=\log(25\cdot2^{16}/\chi)\). The row radius is
\[
 R(n)=K/\sqrt n+D/n,\qquad K=A\sqrt{2SL},\quad D=AL/3.
\]
For target radius \(t>0\), solving the quadratic in \(\sqrt n\) gives \(R(n)<t\) precisely when \(n>((K+\sqrt{K^2+4tD})/(2t))^2\). To guarantee a conclusive decision on the operator event for a fixture with true raw spectral margin \(m\), take \(t=m/2\) using exact spectral arithmetic. One radius covers the movement from the true eigenvalue to the reconstructed one, and a second radius constructs the confidence interval.

For the signed pentagon at magnitude \(1/3\), the PPT margin is \(1-\sqrt5/3\). The smallest equal allocation meeting this radius bound at \(\chi=1/50\) is 225,399 shots per basis, or 5,634,975 total. The all-positive signs have NPT margin \(1/3\), giving 131,649 per basis, or 3,291,225 total. These counts are for a 98 percent operator event in the stated model. [Exact fixture spectra](flat-product-phase-readout.md)


## A 95 percent interval for the fixed aligned witness

Prespecify \(q=\frac1{\sqrt5}\sum_{i=0}^4 e_i\otimes e_i\), the increasing order within
each local pair, and phase \(+\pi/2\) on both wings. Under exact real product flatness,
\(C^\Gamma=I-X\). For increasing pairs \(p,p'\), the contraction
\(q^{\mathsf T}(J_p\otimes J_{p'})q=\langle J_p,J_{p'}\rangle_{\rm F}/5\)
is \(2/5\) for \(p=p'\) and zero otherwise. Thus the raw witness is
\(W=q^{\mathsf T}C^\Gamma q=1-(2/5)\sum_p x_{p,p}\).

Of the 25 settings, only the five equal-midpoint settings \((b,b)\) enter this
witness. Let \(Y_b\) be the sum of the two scores with matching local pairs,
with zero on every other outcome. The scores are exclusive, so with
\(m_b=\mathbb E Y_b\) one has \(Y_b\in\{+1,-1,0\}\), \(\mathbb E Y_b^2=h=8/25\),
and \(|m_b|\le h\). For \(n=6000\) shots per setting (150,000 total
and 30,000 scored by this witness), let \(a_b=(N_{b,+}-N_{b,-})/n\). Then
\[
 \widehat W=1+\tfrac52\sum_b a_b,\qquad
 \mathbb E\widehat W=W,\qquad
 \operatorname{Var}(\widehat W)=\bigl(10-\tfrac{25}4\sum_b m_b^2\bigr)/n.
\]
Each \(a_b\) uses all \(n\) copies in its setting, including zeros. The physical
estimate is \(\widehat W/25=1/25+(1/10)\sum_b a_b\).

Set \(d=33/1000\), \(L=371/100\) and \(M=11/20000\). Compute
\[
 \ell_b=\min(h,\max(0,|a_b|-d)),\qquad
 V_{\rm cap}=\bigl(10-\tfrac{25}4\sum_b\ell_b^2\bigr)/n,\qquad
 R=\frac{\lceil 10^6\sqrt{2L V_{\rm cap}}\rceil}{10^6}+\frac{4081}{6000000}.
\]
The raw interval is \([\widehat W-R,\widehat W+R]\). Divide its endpoints by
25 for \(q^{\mathsf T}\rho^\Gamma q\).

For centered independent summands, the same Bernstein argument uses their
total variance \(v\) and an absolute bound \(w\) on each centered summand.
For each \(a_b\), take \(v\le h/n,\ w=(1+h)/n,\ L_m=93/10\). Its radius is
less than \(d\), and the probability that any of the five bounds fails is at most
\(10e^{-L_m}<1/1000\). On their common event, \(\ell_b\le |m_b|\), hence
\(V_{\rm cap}\ge\operatorname{Var}(\widehat W)\). For \(\widehat W-W\),
take \(v=\operatorname{Var}(\widehat W)\) and
\(w=(5/2)(1+h)/n=M\). At \(L=371/100\) the two-sided failure is at most
\(2e^{-L}<49/1000\), and \(ML/3=4081/6000000\). On the common event
the cap and outward rounding only enlarge this fixed-law radius. A union
bound gives coverage at least \(19/20\), with the same shots used for the
center and cap.

Every record has \(R\le671317/6000000<9/80\). In the all-positive fixture,
\(W=-1/3\), so on the coverage event the upper endpoint is at most
\(W+2R\le-13/120\). This certifies NPT with probability at least \(19/20\)
in that fixture. The synthetic count triple \((640,1280,4080)\) in
\((+1,-1,0)\) order, repeated in each scored setting, gives the raw
interval \([-177709/400000,-266873/1200000]\).

Coverage assumes fixed identification and allocation, exact flatness and
quadrature, and independent copies of the same state throughout. An upper
endpoint below zero certifies NPT. PPT requires spectral control. A witness
chosen using the production data or a claim reported jointly with the
simultaneous bounds above needs its own error accounting.


## Exact blindness and recovery on two sign-switch orbits

Fix vertices \(V=\{0,1,2,3\}\), let \(J_{ik}=|i\rangle\langle k|-|k\rangle\langle i|\), and use the shifted support
\[
 \rho_s=\frac1{25}\left(I_{25}+\frac25\sum_{i<k\in V}s_{ik}
                         J_{ik}\otimes J_{i+1,k+1}\right).
\]
The NPT base has all signs positive. The PPT base reverses edge \(01\).
These are real product-flat states because each skew factor has zero quadratic
form on real vectors. On the four aligned cells, the skew correction divided
by \(2/5\) is the signed four-vertex adjacency matrix. Its spectrum is
\((3,-1,-1,-1)\) for the positive base and \((1,-1,\sqrt5,-\sqrt5)\) for
the reversed base. In the second case use the two differences within
the pairs \(\{0,1\}\) and \(\{2,3\}\), then their normalized pair sums.
The other nontrivial blocks are six signed two-cell couplings with eigenvalues
\(\pm1\). Partial transpose negates the correction. Both states are positive,
and the positive base has a negative partial-transpose eigenvalue \(-1/125\).
Local diagonal sign changes preserve these spectra. They replace
\(s_{ik}\) by \(g_i g_k s_{ik}\) with \(g_i=\pm1\), giving eight distinct states
per base after fixing \(g_0=1\).

Each equal-midpoint setting \((b,b)\) has the uniform full outcome law in all
16 states. For an active rectangle only the shifted pair
\((i+1,k+1)\) contributes on the second wing. Its midpoint is one more modulo
five, so the following five settings are the only ones that read signs.

| Setting | Active first-wing edges |
| --- | --- |
| \((0,1)\) | \(23\) |
| \((1,2)\) | \(02\) |
| \((2,3)\) | \(13\) |
| \((3,4)\) | \(01\) |
| \((4,0)\) | \(03,12\) |

On an active rectangle the outcome with local signs \(u,v\) has probability
\((1-(2/5)uvs_{ik})/25\). The unswitched base states differ only at \((3,4)\).
With independently unknown fixed switches, the measured edges must contain
a cycle through \(01\). The product of signs along such a cycle is invariant
under the switches and differs between the bases. If the schedule omits edge \(01\), the base states already agree. If it reads
\(01\) without closing such a cycle, deleting that edge disconnects its
endpoints. Flipping the vertex signs on one endpoint component then
reproduces the one-edge difference on the measured graph.

Three extra settings are necessary and sufficient. The setting \((3,4)\) is
necessary to include \(01\). One other setting can add at most two edges, and
the only two-edge setting, \((4,0)\), makes a tree with edge \(01\). Add
\((0,1)\), \((1,2)\), or \((2,3)\) to those two settings to obtain a spanning
graph with a cycle through \(01\). Omitting \((4,0)\) leaves only the single-edge
settings, two of which together with \(01\) cannot form a cycle. Each of the
three schedules distinguishes all 16 states via their full labelled
population laws. This claim concerns the fixed shifted support and local
diagonal sign switches. The finite-sample interval above uses the original
five scored settings.


## Exact 503-copy threshold with three fixed settings

Suppose the state is one fixed member of the 16 sign-switch states above.
Use independent unfiltered copies, known quadrature calibration, and full
labelled outcomes. Among fixed allocations supported on at most three
settings, the smallest total with minimax PPT/NPT error strictly below
\(1/20\) is 503. Either of the triples containing a triangle through \(01\)
attains this with counts \(167,168,168\). A fair class draw resolves ties.

Every separating triple observes four signs. Its three observed edges
other than \(01\) form a spanning tree. Under the uniform prior on the 16
states, the four signs are independent fair bits. On edge \(e\) give a
shot on its rectangle score \(-uv\), and all other shots score zero.
If \(S_e\) is its total, the likelihood ratio between signs \(+\) and
\(-\) is \((7/3)^{S_e}\). The full likelihood factors over edges,
including the two disjoint rectangles measured in one setting.
The optimal classifier multiplies the signs of \(S_e\) on the cycle
through \(01\). Swapping the labelled outcomes within the appropriate
rectangles shows that the error is the same for every state. The
uniform-prior Bayes error is therefore also the minimax error.
For a nonseparating set, the switch argument pairs every PPT state
with an NPT state of identical measured law. Its uniform-prior error
is \(1/2\).

For a positive edge its single-shot score \(-1,0,1\) has probabilities
\(6/125,105/125,14/125\). Let \(r_n=A_n/125^n\) be the expected sign of
the sum for \(n\) such shots, where the sign of zero is zero and
\[
 A_n=\sum_j\operatorname{sgn}(j-n)[z^j](6+105z+14z^2)^n .
\]
The classifier's error is \((1-R)/2\). For a triangle \(R=r_a r_b r_c\)
at allocation \(a,b,c\), since each cycle edge uses a different setting.
For the four-edge cycle, two cycle edges share a setting. Conditional
on the identities of its rectangle hits, the signs are independent
with positive probability \(7/10\). If the two hit counts are \(K,L\)
and \(d_h\) is the expected sign of \(h\) such readings, their
contribution is \(\mathbb E[d_Kd_L]\le\mathbb E[d_K]=r_b\).
Here \(0\le d_h\le1\) by comparison with a fair sign walk. Thus the
corresponding triangle allocation bounds every square allocation.

Let \(T_n=[z^0](105+14z+6z^{-1})^n\). A step at zero adds \(8T_n\) to
the unnormalized sign expectation. The contributions from steps that
enter zero cancel, since the weights at \(+1\) and \(-1\) are in the
ratio \(14:6\). Hence \(r_{n+1}-r_n=8T_n/125^{n+1}\).
Put \(q=\sqrt{84}\). The symmetric coefficients of
\((105+q(z+z^{-1}))^n\) decrease weakly away from zero. Indeed, if
\(D_n(k)\) is the difference of consecutive coefficients at \(k,k+1\),
then convolution takes nonnegative differences to nonnegative
differences. For \(k\ge1\) the weights are \(q,105,q\), and at zero
they are \(105-q,q\) by symmetry. These coefficients have the same
central term \(T_n\), so \(T_{n+1}\le(105+2q)T_n<125T_n\).
The increments of \(r_n\) are positive and strictly decreasing.
Moving one shot from the larger of two counts to the smaller
increases their product whenever the counts differ by at least two.
The optimal counts are balanced.

The exact replay gives
\[
 10A_{167}^2 A_{168}< 9\cdot125^{502},\qquad
 10A_{167} A_{168}^2> 9\cdot125^{503}.
\]
These inequalities compare the balanced reliability with \(9/10\).
The 502-copy lower bound also excludes smaller allocations by padding
one already measured setting and ignoring the added outcomes. It
applies to state-independent randomization of fixed schedules with
the same hard budget, because the uniform prior bounds each schedule.
The count covers the three-setting experiment. Any separately required
equal-midpoint measurements add to the total.


## Calibration drift at the 503-copy allocation

Fix either triangle schedule and choose counts \(167,168,168\).
The state is fixed and unknown. Its measured copies stay independent.
Each actual shot law on fully labelled outcomes can have total
variation at most \(\delta\) from its calibrated law, where total
variation is half the sum of the absolute probability differences.
The actual law may vary from shot to shot.

Put \(d=\min(\delta,4/125)\). Let \(r_n(d)\) be the expected sign
of the sum of \(n\) independent scores with probabilities
\[
 \Pr(-1)=6/125+d,\qquad \Pr(0)=105/125,\qquad \Pr(1)=14/125-d.
\]
The exact minimax error for the fixed allocation is
\[
 \frac{1-r_{167}(d)r_{168}(d)^2}{2}.
\]
For the upper bound coarsen each full outcome to the score on its
triangle edge and orient it to that edge's true sign. When \(\delta=d\),
total variation bounds the two upper tails at \(1\) and \(0\) below
by \(14/125-d\) and \(119/125-d\), respectively. Independent quantile
coupling therefore bounds the expected sign of the actual sum below
by \(r_n(d)\ge0\). Independence across the three edge groups multiplies
their expected signs. The parity classifier with a fair class draw
on ties has at most the displayed error. For \(\delta\ge4/125\), a
fair class draw gives error \(1/2\).

For the matching lower bound, in the rectangle for the triangle edge
flip the reported left sign with probability \(125d/8\). Keep every
other label, including the second active rectangle at \((4,0)\).
The full swap exchanges score masses \(14/125\) and \(6/125\) for
either edge sign. This channel has total variation cost \(d\).
The full likelihood ratio for a scored edge with total \(S\) is
\(((14/125-d)/(6/125+d))^S\). Under the uniform prior on the 16
states, the four observed edge signs are independent fair bits.
The likelihood still factors over these signs since each label is
in at most one rectangle. Thus the Bayes decision multiplies the
three relevant sum signs and guesses fairly at ties. Its error is
the displayed value, giving an equally large minimax lower bound for
full-transcript classifiers. At \(d=4/125\) the three scored edges'
outcomes have identical laws for the two signs, leaving parity fair.

Moving probability from \(+1\) to \(-1\) strictly decreases \(r_n(d)\)
for \(n>0\) on this interval. Coupling the other coordinates gives
monotonicity. The event where all of them have score zero gives
strictness. The cutoff \(\delta_*\) is the unique solution to
\(r_{167}(\delta_*)r_{168}(\delta_*)^2=9/10\) and lies between the
two rational endpoints below.
\[
 \frac{74421419721156}{10^{19}} < \delta_* <
 \frac{74421419721157}{10^{19}} .
\]
The error is below \(1/20\) for \(0\le\delta<\delta_*\) and equals
\(1/20\) at the cutoff. The tolerance is about \(7.44214\) parts per
million in total variation per shot under the stated independence
and allocation assumptions.

## Two-stage allocation using the pilot scores

Use the same fixed-state, independently prepared, calibrated triangle
experiment. Collect \(165,166,166\) pilot copies. Choose where to spend
the final two copies from the three pilot score sums.

- If exactly one sum is zero, spend both copies on that edge.
- If exactly two sums are zero, spend one copy on each tied edge.
- If no sum is zero and at least one has absolute value one, spend both
  copies on the first such edge in the prescribed order.
- In every other case spend both copies on the first edge.

Use the parity of the three final sum signs and a fair class draw at
ties. This policy uses exactly 499 copies and has worst-state error
between \(4994042660279230/10^{17}\) and \(4994042660279231/10^{17}\).
Both endpoints are below \(1/20\).

The uniform prior makes the three triangle signs and the nuisance
sign independent. The conditional likelihood along each realized
adaptive path still factors by sign. Each action is a deterministic
function of the observed history, so it contributes the same selection
factor under all sign assignments for that history. If
\(h(s)=|(7/3)^s-1|/((7/3)^s+1)\), the conditional mean reliability of
the parity classifier is the product of the three \(h\) values.
All allocations above use only magnitudes and a fixed ordering.
Changing any calibrated edge sign negates its score, preserves the
decision about allocation, and negates the corresponding predicted sign.
Thus every state has the same error. The classifier attains
the Bayes risk for this policy and hence its minimax risk.

For one edge, an extra copy increases expected \(h\) by \(8/125\)
at zero, with no increase at a nonzero sum. To see this, the posterior
mean of the sign is a martingale, and from a nonzero sum one step can
at most reach zero without changing sign. Applying this one-step
calculation twice gives the two-copy increase \(1840/15625\) at zero,
\(336/78125\) at absolute sum one, and zero at larger magnitudes.
At absolute sum one, \(h=2/5\), so the relative gain is \(168/15625\).
These cases determine an optimal allocation of the final two copies
given the pilot. When all three pilot sums are zero, at least one
edge will remain tied.

For pilot count \(n_i\), let \(A_i\) denote its integer score-sign
sum as above, \(T_i\) the coefficient at score zero, and \(C_i\)
the coefficient at score one minus that at minus one. Dividing
\(A_i,T_i,C_i\) by \(125^{n_i}\) gives the mean of \(h\), the tied
probability, and the mean of \(h\) on absolute sum one. The numerator
\(V\) of the final mean reliability over denominator \(D=125^{499}\)
is
\[
 V=125^2\prod_i A_i
 +1840\sum_i T_i\prod_{j\ne i}A_j
 +64\sum_i A_i\prod_{j\ne i}T_j
 +168\left(\prod_i A_i-\prod_i(A_i-C_i)\right).
\]
The three added terms come from one tie, two ties, or an absolute
one without ties. The replay verifies the stated interval by
integer comparisons with \((D-V)/(2D)\).

A simpler policy uses 501 pilot copies with counts \(167,167,167\).
Spend the last copy on the unique tie when present and otherwise
use the first edge. For \(r=A_{167}/125^{167}\) and
\(d=8T_{167}/125^{168}\), the resulting reliability \(r^3+3r^2d\)
exceeds the optimal 503-copy fixed reliability \(r(r+d)^2\) by
\(rd(r-d)>0\). The optimal budget among all adaptive policies
remains open.

## A 407-copy policy

With the same nominal triangle model, use a pilot with counts
\(115,116,116\) and a continuation of 60 copies. The continuation
allocation may depend on the pilot and is fixed before its outcomes
are observed. The worst-state error of the rule below lies strictly
between \(4985471722855442/10^{17}\) and
\(4985471722855443/10^{17}\).

Let \(w_n(s)\) be the coefficient at score \(s\) for the integer walk
with weights \(6,105,14\) at increments \(-1,0,1\).
Set \(h=60\). For each pilot count \(n\), cap the magnitude of its
pilot sum at \(h\), giving a bin \(t=\min(|S|,h)\).
For \(k\le h\), define an integer \(B(n,k,t)\).
At \(t=0\) take
\[
 B(n,k,0)=\frac{w_n(0)}2\sum_x |w_k(x)-w_k(-x)|.
\]
For \(0<t<h\) take
\[
 B(n,k,t)=\sum_x |w_n(t)w_k(x)-w_n(-t)w_k(-x)|.
\]
For \(t=h\) take
\[
 B(n,k,h)=125^k\sum_{s\ge h}\bigl(w_n(s)-w_n(-s)\bigr).
\]
Under the fair prior on an edge sign, \(B(n,k,t)/125^{n+k}\)
is the expected absolute posterior mean on bin \(t\), integrated
over pilot and continuation outcomes. At zero there is one pilot
score, producing the factor \(1/2\). Otherwise the two opposite
scores contribute equally. In the last bin, the continuation can
at most bring a pilot total to zero. The posterior mean cannot
change sign, so its expected magnitude is the pilot magnitude.

For observed bins \(t_0,t_1,t_2\), choose the lexicographically first
allocation maximizing
\(\prod_i B(n_i,k_i,t_i)\) over \(k_i\ge0\) with \(\sum_i k_i=h\).
The pilot-bin probabilities are independent of the chosen allocation.
In the last bin the conditional gain is identically one for each
actual pilot score, so aggregating those scores changes neither
which comparisons determine the optimum nor the final reliability.
The likelihood still factors on each realized path. Given the
pilot, the three posterior signs are independent and the
continuation observations factor by edge. The final classifier
therefore uses the three total sum signs and a fair draw at ties.
The rule is invariant under negating pilot signs because it uses
only the absolute score bins. As in the two-copy continuation,
the risk is equal across the 16 states and is the minimax risk
for the stated pilot and continuation menu.

Sum these maximum integer products over all triples of pilot bins
to obtain \(V\), with reliability \(V/125^{407}\). The replay
groups the last two allocations by their total and uses symmetry of
their pilot counts to halve the pairs of bins. The same calculation
certifies the intermediate policies in the table. All counts include
every pilot and continuation copy.

| Pilot counts | Continuation copies | Total copies | Worst-state error, rounded |
| --- | ---: | ---: | ---: |
| \(164,165,165\) | 3 | 497 | \(0.04994405\) |
| \(158,158,158\) | 10 | 484 | \(0.04977019\) |
| \(115,116,116\) | 60 | 407 | \(0.04985472\) |

The best achievable budget over all adaptive strategies remains
open. This calculation uses the nominal conditional law of a
fresh copy at each chosen setting.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-confidence.py
~~~
