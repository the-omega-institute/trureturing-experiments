# Alternating Pell references at growing depth

Keep the pinned seed, reader, chronological alphabet, and shared retention \(1-\eta\). The R630 ranking implies a pointwise pure-reference minimum at depths growing as \(\log(1/\eta)/\log 124\). At these depths it also gives a remainder about a selected Taylor polynomial and a lower bound for both physical infima. The complex radius gives an upper bound on coefficient growth. Taylor convergence and the fixed-retention global crossing remain open. [R630 ranking](../../sshx-r630-order34-and-depth803.JOYcyBxA/alternating-independent/PROOF.md) · [R629 complex disk audit](../../sshx-r629-order33-and-depth800.0qu0FUmx/gevrey-proof-audit/REVIEW.md) · [R630 transfer and physical comparison](../../sshx-r630-order34-and-depth803.JOYcyBxA/uniform-remainder/PROOF.md)

## The nested family

Use source labels \(0,1\) for sides and \(2\) for the center. Let \(s_j\) be the length-\(j\) suffix of the left-infinite word with a strictly alternating run ending in 0 before the terminal pair 21. Thus \(s_1=1,\ s_2=21,\ s_3=021,\ s_4=1021\). Reflection swaps the two side labels throughout. Write \(G_s\) for the critical value of the phase-matched pure reference. The fixed-order reduction and R630 ranking identify the common physical coefficient \(C_k=[\eta^k]G_{s_{k-1}}\). [Fixed-order review](../../sshx-r628-order32-and-depth557.lpduMVoY/fixed-order-statement-review/REVIEW.md)

For \(h=|\eta|\), the audited bounds are
\[
 \rho_s=[4096(1+H_s+\sqrt{|s|})]^{-1},\qquad
 |G_s|\le3600h^2\quad(h<\rho_s),\qquad
 |G_{as}-G_s|\le16h^2(31h)^{|s|}\quad(h<\rho_{as}).
\]
Here \(H_s\) is the maximum absolute linear drift over terminal substrings, with weights \(1/2,1/2,-1\). A terminal substring of length one has drift \(1/2\), and one of length \(i\ge2\) has drift \((i-3)/2\). Thus
\[
 H_{s_j}=\frac{\max(1,j-3)}2,\qquad
 \alpha_j=\rho_{s_j}^{-1}
 =4096\left(1+\frac{\max(1,j-3)}2+\sqrt j\right)
 =2048j+O(\sqrt j).
\]

Define \(\Delta_0=G_{s_1}\) and \(\Delta_j=G_{s_{j+1}}-G_{s_j}\) for \(j\ge1\). The removable quotients \(Q_j=\Delta_j/\eta^{j+2}\) satisfy
\[
 |Q_j|\le B_j31^j\quad(h<1/\alpha_{j+1}),\qquad B_0=3600,\quad B_j=16\quad(j\ge1).
\]
The exact leading values are \(Q_0(0)=7/32,\ Q_1(0)=1/32\), and \(Q_j(0)=4^{-(j+2)}\) for \(j\ge2\), by the one-center predecessor increment. Hence
\[
 C_{m+2}=\sum_{j=0}^m[\eta^{m-j}]Q_j,\qquad
 C_k=[\eta^k]G_{s_{k-2}}+4^{-k}\quad(k\ge4).
\]
At degree 35 the R630 gap formula gives \(0,\ 3/2^{70},\ 81917/2^{66},\ 1310675/2^{70}\) with multiplicities \(4,2,4,2\) among the twelve surviving extensions.

Cauchy on circles approaching \(1/\alpha_{j+1}\) gives
\[
 |C_{m+2}|\le U_m,\qquad
 U_m=\sum_{j=0}^m B_j31^j\alpha_{j+1}^{m-j},\qquad
 \lim_{m\to\infty}\frac{\log m}{m}U_m^{1/m}=\frac{2048}{e}.
\]
For the upper limit, fix \(A>2048\) and take a constant \(a\ge1\) such that \(\alpha_{j+1}\le A(j+a)\) for every \(j\). Put \(L=\log(Am/31)\) and \(x=(j+a)/m\). The \(m\)-th root of \(31^j[A(j+a)]^{m-j}\), divided by \(Am\), is \(e^{aL/m}x e^{-Lx}x^{-j/m}\). For \(x\le L^{-1/2}\) the last factor is at most \(\exp(o(1))\) uniformly, since \(-\frac jm\log x\le -x\log x\). The maximum of \(xe^{-Lx}\) is \(1/(eL)\). For \(x>L^{-1/2}\), use \(x\le1+a/m\) and \(x^{-j/m}\le e^{1/e}\) to get \(O(e^{-\sqrt L})=o(1/L)\). The bounded weights and \(m+1\) terms leave the root limit unchanged. Let \(A\) decrease to 2048. For the reverse bound on \(U_m\), take \(j=\lfloor m/\log m\rfloor\). Then \(\alpha_{j+1}\sim2048m/\log m\) and \(\frac jm\log(\alpha_{j+1}/31)\to1\). This proves the exact root asymptotic of the positive majorant \(U_m\) and a limsup at most \(2048/e\) on this scale for \(|C_{m+2}|\).

## Pointwise ranking at positive defect

For an integer \(D\ge2\), impose
\[
 0<\eta\le [2^{30}(D+1)^2\,124^{D+1}]^{-1}.                 \tag{1}
\]
Then for every \(1\le d\le D\) the exact minimizers of \(G_t(\eta)\) over length-\(d\) side-ending suffixes are \(s_d\) and its reflection.

Fix the final side to be 1 by reflection. Suppose a suffix \(t\) of depth \(d\) first ceases to minimize lexicographically at its terminal substring \(t_r\) of length \(r\), where the criterion at length \(r\) uses degrees through \(r+1\). Then \(2\le r\le d\). Its parent is a winner through degree \(r\), so \(G_{t_r}-G_{s_r}\) first differs at degree \(r+1\) with coefficient \(g_r\ge \tfrac12\,4^{-(r+1)}\). At \(r=2\) the smaller positive gap is \(1/128\). At \(r=3\) it is \(3/256\). At \(r=4\) the competing-parent penalty is \(3/128\). For \(r\ge5\) this penalty is \(H(r-4)\) in the notation of the R630 gap formula, while the center-prepend penalty is \(3\,4^{-(r+1)}\). For the even and odd cases, respectively,
\[
 \frac{H(2j)}{4^{-(2j+5)}}=8(5\cdot2^j-6)\quad(j\ge1),\qquad
 \frac{H(2j+1)}{4^{-(2j+6)}}=16(4\cdot2^j-3)\quad(j\ge0).
\]
[Exact gap formulas](../../sshx-r630-order34-and-depth803.JOYcyBxA/alternating-independent/PROOF.md#alternating-pair-calculation)

The two parents ending in 1 agree on their last \(r-2\) rows because only the free first side can differ. With \(R_r=(12288r)^{-1}\), the bound \(H_s\le |s|\) guarantees a complex disk of at least \(R_r\) for every suffix of length at most \(r\). Telescoping from the common suffix uses at most two prepends per branch. For \(h<R_r\) the transfer bound yields
\[
 |G_{t_r}-G_{s_r}|\le64\,31^{r-2}h^r.
\]
For \(r=2\) the common suffix has length one and \(32h^2(31h)\le64h^2\) gives the same bound. Cauchy on the removable quotient by \(\eta^{r+1}\) bounds the change from its constant term by \(128\,31^{r-2}R_r^{-2}\eta\), using \(\eta/R_r\le1/2\).

Restoring earlier rows on both branches costs at most \(32\eta^2(31\eta)^r/(1-31\eta)\), by summing the prepends whose disks contain \(\eta\). After division by \(\eta^{r+1}\) the cost is at most \(64\cdot31^r\eta\). Since \(64\cdot31^2\le R_r^{-2}\), condition (1) bounds the combined error by
\[
 129\,31^{r-2}R_r^{-2}\eta
 \le \frac{516\cdot12288^2}{31^2\,2^{30}}\,4^{-(r+1)}
 < \tfrac14\,4^{-(r+1)}.
\]
Every extension of a first losing substring is therefore strictly above \(G_{s_d}\).

At \(d=1,2\) there is only one formal winner ending in 1. For \(d\ge3\) the other formal winner ending in 1 differs from \(s_d\) in its free first side. Its same-side penalty starts at degree \(d+2\) and equals \(3/128\) at \(d=3\), or \(H(d-3)\) at \(d\ge4\). Use the same comparison with \(r=d+1\) and common suffix length \(r-2\). The leading lower bound and Cauchy estimates apply directly. This finishes the rank proof. For the evaluated degree-\((d+1)\) polynomials the same first-losing comparisons apply, because each coefficient estimate sums a geometric majorant that also bounds any truncation. For a restored prepend at common depth \(i\ge r\), truncation starts with degree \(i+2\) and Cauchy adds at most a factor 2 to its bound when \(\eta\le R_D/2\). In fact the resulting bound on the restoration is \(32\cdot2\,\eta^2(31\eta)^r/(1-31\eta)\), and even the doubled normalized cost \(128\cdot31^r\eta\) satisfies \(128\cdot31^2\le R_r^{-2}\). The formal winners tie in the polynomial comparison, whose minimum is consequently \(T_{d+1}G_{s_d}\).

## Remainder about the selected polynomial

Write \(P^{\mathrm{alt}}_{d+1}=\sum_{k=2}^{d+1}C_k\eta^k=T_{d+1}G_{s_d}\) and \(M_d=\min_{|s|=d}G_s\) over side-ending suffixes. Telescoping along the selected chain and applying Cauchy to each \(Q_j\) gives
\[
 E^{\mathrm{alt}}_d(\eta)=\eta^2\sum_{j=0}^{d-1}B_j(31\eta)^j
     \frac{(\alpha_{j+1}\eta)^{d-j}}{1-\alpha_{j+1}\eta},\qquad
 |G_{s_d}(\eta)-P^{\mathrm{alt}}_{d+1}(\eta)|\le E^{\mathrm{alt}}_d(\eta)
\]
whenever \(0<\eta<1/\alpha_d\). Under (1) this also bounds \(|M_d-P^{\mathrm{alt}}_{d+1}|\). Using \(\alpha_{j+1}\le12288d\) gives the simpler bound \(7200d\,\eta^{d+2}(12288d)^d\).

Condition (1) implies \(0<\eta\le10^{-6}\) and \(D\le10^{-4}/\eta\). The R630 physical comparison for either infimum \(I\) applies with \(A_d=9\eta^2(31\eta)^d\):
\[
 P^{\mathrm{alt}}_{d+1}-E^{\mathrm{alt}}_d-A_d\ \le I\le\
 P^{\mathrm{alt}}_{d+1}+E^{\mathrm{alt}}_d+A_d+3\cdot10^5\eta^6.
\]
The last term is the uniform native phase cost in that comparison. For any \(d\le e\le10^{-4}/\eta\), the pure envelope also obeys
\[
 |M_e-P^{\mathrm{alt}}_{d+1}|
 \le E^{\mathrm{alt}}_d+\frac{16\eta^2(31\eta)^d}{1-31\eta}.
\]
This follows by comparing every extension to its depth-\(d\) suffix and extending the selected suffix to depth \(e\). [R630 growing-depth comparison](../../sshx-r630-order34-and-depth803.JOYcyBxA/uniform-remainder/PROOF.md)

For \(X=\log(1/\eta)\) and the largest \(D\) satisfying (1), \(D=X/\log124+O(\log X)\). At \(d=D\) the logarithm of the bound \(7200d\,\eta^{d+2}(12288d)^d+A_d\) is \(-X^2/\log124+O(X\log X)\). Thus the pure approximation and the physical lower error about the selected polynomial decay faster than any fixed power of \(\eta\). The displayed physical upper estimate still includes the order-six native phase cost.

## Convergence hypotheses

The selected inlet at terminal phase zero has linear coefficient \(-(|s|-3)/2\) for \(|s|\ge2\), from the exact nominal phase sum. A bound \(|u_s|\le M\) on a fixed-chart disk forces its radius to be at most \(2M/(|s|-3)\) for \(|s|>3\) by Cauchy. The optimized inlet has the same linear coefficient since the critical terminal phase is \(O(\eta^3)\). This restriction concerns bounded inlet matching. The optimized loss could admit analytic continuation in a different representation.

The shrinking disks, transfer estimates, and exact leading increments for the selected chain allow both convergence and divergence. For a scalar example, take \(\Delta_0=(7/32)\eta^2\) and, for \(j\ge1\), take \(\Delta_j=\eta^{j+2}Q_j\) with
\[
 Q_j(\eta)=Q_j(0)+31^j\frac{\alpha_{j+1}\eta}{1-\alpha_{j+1}\eta/2},
\]
where the constant on the right is the exact leading value above. These quotients satisfy the same disk bounds since the added term has modulus at most \(2\cdot31^j\) on its disk. The prefix sums satisfy the same \(3600h^2\) bound by the geometric sum, since \(\alpha_1=10240\) and the radii decrease. All coefficients are nonnegative. In degree \(m+2\), the summand \(j=\lfloor\sqrt m\rfloor\) contributes \(31^j\alpha_{j+1}^{m-j}/2^{m-j-1}\) for \(m>j\), whose \(m\)-th root tends to infinity. Taking all \(Q_j\) constant at their prescribed leading values gives a convergent example with the same bounds.

A sufficient hypothesis for convergence is continuation of the \(Q_j\) to a common disk \(h<r\), with \(|Q_j|\le K A^j\) there for constants \(K,A>0\). Their telescoping series then converges normally for \(h<\min(r,1/A)\) and has the formal physical coefficients. Identification with \(I\) at fixed positive \(\eta\) additionally needs physical control of errors beyond all orders. Real analyticity of \(I\) at zero, for example, would identify it with this series by its fixed-order asymptotics.

## Replay

The standalone replay checks the drift formula, normalized ranking gaps, degree-35 gap classes, and constants for the rank and remainder bounds using exact integers or rationals. The proofs above supply the all-depth and asymptotic quantifiers. The completed replay exited 0 with empty stderr. Two earlier replay attempts caught an incorrect depth-three label assertion and an overly strong sample-only remainder threshold in the checker. Books verification uses hosted CI. [Checker](check.py) · [Invocation](replay-complete/invocation.json) · [Stdout](replay-complete/stdout) · [Stderr](replay-complete/stderr) · [Exit](replay-complete/exit)

The claim appraisal used the scientific critical thinking skill. Timothy Kassis, Vinayak Agarwal, Yuhuan He, Darshil Patel, and Aubrey M. Brueckner (2026), *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [arXiv:2609.00065](https://arxiv.org/abs/2609.00065)
