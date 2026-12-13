# Two-sided public-weight bounds for the decoded reset model

For the exact decoded endpoint at \((A,B,S)=(0,32,16)\), every public weight in a three-label realization satisfies
\[
\frac{14061}{100000}<p_j<\frac{12019}{25000}.
\]
Order the weights \(r\le u\le v\). If \(v\ge12/25\), then \(39/250<r<113/500\) and \(7331/25000<u<91/250\). In that sector each stage has Choi rank at least five at the middle label and exactly eight at the largest label. The separate R455 floor \(p>14198/100000\) applies to a selected label whose **two complementary weights** are both at most \(47/100\). The unconditional and high-weight bounds here use the independently verified R457 refinement of R456. Three-public feasibility for the full target and optimality of the weight endpoints remain open. [Decoded endpoint](https://github.com/the-omega-institute/trureturing-experiments/pull/3701) · [Arbitrary-support baseline](arbitrary-encoder-weights.md)

## Model and Choi moments

The weights are positive, input independent and sum to one. The two stages are arbitrary complex CPTP maps with inert references. They share only the decoded cut and public label, with zero additional retained memory. The environments are fresh and discarded independently conditional on the label. Both standalone weighted averages are \(D\otimes\mathrm{id}_S\), where \(D(M)=\operatorname{tr}(M)I_4/4\). The matched map equals the full decoded target, including coherences of \(S\). Positivity of each weighted Choi sum confines every branch to the reset's spectator identity support. Each branch is therefore a payload CPTP map tensored with \(\mathrm{id}_S\), and the matched payload map is \(\sum_j p_j B_j A_j\).

On the 16-dimensional payload Hilbert–Schmidt space let \(L_M\) be left multiplication by \(M\). Use the two effect resolutions
\[
E_j=4p_j\sum_a |A_{ja}^\dagger)(A_{ja}^\dagger|,\qquad
F_j=4p_j\sum_b |B_{jb})(B_{jb}|.
\]
Both traces equal \(h_j=16p_j\), and encoder trace preservation gives \(\operatorname{tr}(E_j L_M)=h_j\operatorname{tr}(M)/4\). Set \(Q_j=p_jJ(B_j A_j)\) in the unnormalized reference-first convention. For Hermitian \(M\) the Kraus amplitudes \(\operatorname{tr}(M B_{jb}A_{ja})\) give
\[
q_j(M)=(M|Q_j|M)=h_j^{-1}\|F_j^{1/2} L_M E_j^{1/2}\|_F^2 .
\]
The target's calibrated Bell kernel is \(H=\operatorname{diag}(-30,64,64,66)\). Positivity gives \(Q_j|H)=0\) and \(F_j^{1/2}T E_j^{1/2}=0\) for \(T=L_H\). In particular \(q_j\) is invariant under shifts by \(H\). The invertible \(T\) maps the encoder support into the orthogonal complement of the decoder support. Each rank is at least \(\lceil16p_j\rceil\) by the trace of a positive contraction, and the two ranks sum to at most 16. These comparisons permit overlapping and noncommuting effects, and give \(p_j\le1/2\).

Write \(P_0\) for the Bell singlet projector, \(P_3\) for the axial triplet projector, and \(m=\operatorname{tr}(H^2)/4=3362\). Put \(W=H^{-1}-H/m\). The complete Choi reconstruction gives
\[
S_*=\sum_j q_j(P_0)=153/328,\qquad M_*=\sum_j q_j(W)=1459489/4572057600,
\qquad c_0=\operatorname{tr}(W^2)/4=59909737/374908723200.
\]
The inverse moment includes the off-diagonal entries of the principal block on the four Bell projectors. The replay reconstructs all 256 payload Choi entries and all 64 decoded matrix-unit outputs, including 32 off-diagonal in \(S\), and checks the #3715 digests. [Pinned payload construction](https://github.com/the-omega-institute/trureturing-experiments/blob/59f9a304243646a50b385795ab0a2b50e2dae963/experiments/ch39-omega-research/replay/ch39-four-label-serial/replay.py#L55-L82) · [Pinned decoded action](https://github.com/the-omega-institute/trureturing-experiments/blob/896d5c60ec82f6329c980ef06552c90271dc86d8/experiments/ch39-omega-research/replay/ch39-coherent-spectator-recoding/replay.py#L199-L242)

## Complementary inverse comparison

For the largest label \(v\) put \(d=1-2v\) and \(U=T^{-1}\). The two opposite-label blocks of \(T\) between \(r\) and \(u\) have total squared norm
\[
X=\operatorname{tr}(T^2)-\operatorname{tr}(E_vT^2)-\operatorname{tr}(F_vT^2).
\]
Their total Hilbert–Schmidt pairing with the corresponding \(U\) blocks is \(16d\). These identities follow by expanding both resolutions, dropping the zero same-label \(T\) blocks, and subtracting the row and column for \(v\). The pairings use \(TU=UT=I\). For \(d>0\), Cauchy–Schwarz gives \(X>0\) and a lower bound of \((16d)^2/X\) for the opposite \(U\)-block squared sum.

Let \(P\) project onto \(\operatorname{ran} E_v\) and \(Q\) onto \((T\operatorname{ran}E_v)^\perp\). Then \(E_v\preceq P\), \(F_v\preceq Q\) and \((I-P)U(I-Q)=0\). Expand \(I-E_v=(P-E_v)+(I-P)\) inside \(\operatorname{tr}[(I-E_v)U(I-F_v)U]\). Bound the first term using \(I-F_v\preceq I\), and expand \(I-F_v=(Q-F_v)+(I-Q)\) in the second term. The zero block and \(I-P\preceq I\) then give an upper bound of
\[
\operatorname{tr}[(P-E_v)U^2]+\operatorname{tr}[(Q-F_v)U^2]\le16d/900 ,
\]
since the two projections' ranks sum to 16 and \(U^2\preceq I/900\). At \(v=1/2\) this forces both complementary \(q_j(W)\) to vanish. Meanwhile \(q_v(W)\le c_0\) follows from \(F_v\preceq I\) and the encoder trace marginal applied to \(W^2\). As \(c_0<M_*\), this endpoint is excluded directly.

Compress \(E_j,F_j\) to the row \(L_{P_0}\) and denote the four-dimensional effects by \(G_j,C_j\). Both sums are \(I_4\). Trace preservation gives \(\operatorname{tr}G_j=4p_j\) and \(C_j\preceq4p_j I\). Put \(x_j=q_j(P_0)=\operatorname{tr}(G_jC_j)/(16p_j)\), \(\gamma_j=\operatorname{tr}C_j\), and \(\Gamma=\gamma_r+\gamma_u\). The encoder marginal gives \(\operatorname{tr}(E_vT^2)=3362h_v\). The row eigenvalues give \(\operatorname{tr}(F_vT^2)\ge4096h_v-3196\gamma_v\). With \(\gamma_v=4-\Gamma\), the resulting upper bound on \(X/16\) is \(432+3729d-(799/4)\Gamma\). Subtract the opposite-block lower bound from the full complementary squared sum and divide by 16. This yields
\[
r q_r(W)+u q_u(W)\le d/900-\frac{d^2}{432+3729d-(799/4)\Gamma}.
\]
Any lower bound on \(\Gamma\) gives a valid upper bound on the right.

## Singlet and axial return bounds

Let \(c=96/121\) and \(f(t)=(1-t)/(1-ct)\). The compression of the projection onto \(T\operatorname{ran}E_j\) is at least \((1-c)G_j(I-cG_j)^{-1}\). To see this, let \(V\) be an isometry onto the encoder support and \(K=L_{P_0}V\). The projection compresses to \((1-c)K[V^\dagger(T/66)^2V]^{-1}K^\dagger\). Use \(V^\dagger(T/66)^2V\preceq I-c K^\dagger K\), inversion order, and \(KK^\dagger\succeq G_j\). The function \(s/(1-cs)\) preserves operator order by inversion order. Consequently \(C_j\preceq f(G_j)\), and the concavity of \(t f(t)\) gives \(x_j\le f(p_j)/4\). The decoder cap gives \(x_j\le p_j\). In the \(P_3\) row the normalized eigenvalue of \(T\) is one, so the projection compression dominates the corresponding encoder effect and \(q_j(P_3)\le(1-p_j)/4\).

Set \(Y=S_*-f(v)/4\). Then \(x_r+x_u\ge Y\) and \(\gamma_j\ge\max(4,16p_j)x_j\) because \(G_j\preceq\min(1,4p_j)I\). Since \(u\ge1/4\),
\[
\Gamma\ge4\{Y+(4u-1)(Y-r)\}.
\]
On \(179/1000\le r\le203/1000\), set \(t=f(4r)\), \(k=(1-t)/(t(1-4cr))\), and \(\epsilon=1/400\). For any eigenvalue \(\lambda\) of \(G_r\), the corresponding \(C_r\) diagonal \(b\) satisfies \(0\le b\le\min(4r,f(\lambda))\). If \(\lambda>t\), use \(4r-f(\lambda)=(1-4cr)(\lambda-t)/(1-c\lambda)\) to obtain \((\lambda-t)b\le k\lambda(4r-b)\). For \(\lambda\le t\), the same inequality follows from the signs of the two sides. Summing gives \(\gamma_r\ge(16r/t)((1+k)x_r-kr)\). When \(x_r\ge r-\epsilon\), the bound on \(\Gamma\) increases by
\[
e(r)=(16r/t-4)r-\{16r(1+k)/t-4\}\epsilon.
\]
The slope \(16r(1+k)/t-4\) is positive on the strip since \(t\le f(4\cdot179/1000)<4\cdot179/1000\).

The largest-label inverse deficit satisfies \(q_v(W)\le c_0-D(v)\) on the tested range, with
\[
D(v)=\frac{734^2(4v-1)}{3362\cdot4096(4096-2936v)}.
\]
In fact, for \(B=V^\dagger T^2 V\) with \(V\) onto its encoder support, insert the projection \(TV B^{-1}V^\dagger T\) into the bound on \(F_v\). The deficit is at least the \(V^\dagger E_v V/h_v\)-weighted mean of \((1-b/m)^2/b\) for eigenvalues \(b\) of \(B\). Their weighted mean is \(m\) by the trace marginal, and at most four eigenvalues lie below 4096 by min–max. The mass \(a\) at or above 4096 is at least \(1-4/h_v\) since \(E_v\preceq I\). Its mean \(b_h\) is at least 4096. Jensen on both groups gives \(a(b_h-m)^2/[m b_h(m-a b_h)]\), increasing in each of \(a,b_h\) for \(b_h>m\) and \(a b_h<m\). Substituting the two lower bounds gives \(D(v)\).

Set \(\alpha=1/30-30/4096\), \(\beta=66/4096-1/66\), \(\tau=(16/17)\alpha^2\), and \(\omega=4\beta^2\). A kernel shift takes \(W\) to \(-\alpha P_0-\beta P_3\). Young's inequality in the positive Choi form gives \(q_u(W)\ge\tau x_u-\omega(1-u)\) using \(q_u(P_3)\le(1-u)/4\). Therefore the complementary inverse sum is at least
\[
L=r(M_*-c_0+D(v))+(u-r)\{\tau(Y-r)-\omega(1-u)\}.
\]
When \(x_r\le r-\epsilon\), add \((u-r)\tau\epsilon\). Equality \(x_r=r-\epsilon\) satisfies both return cases.

## Closed upper-bound comparisons

The base gap is \(L-d/900+d^2/B_0\) with \(B_0=432+3729d-799[4uY-(4u-1)r]\). The low-return gap increases \(L\) by \((u-r)\tau\epsilon\). The high-return gap replaces \(B_0\) by \(B_0-(799/4)e(r)\). Each applicable gap must be nonpositive at a realization.

For \(479/1000\le v<1/2\), \(r\ge13967/100000\) by the inherited floor, \(1/4\le u<39/100\), and \(1/4<Y<13/50\). On the strip \(t>1/2\) gives \(e(r)<3/5\). All denominators exceed \(63211931/1250000+3729d\). At fixed \(r\) each has derivative \(-7458-799(4uY'-4(Y-r))<0\). The derivative of \(L\) or its low-return strengthening is greater than \(-1/5000\), using \(D'(v)>0\) and \(\tau Y'>\omega\). Thus the gap derivative is bounded below by the positive rational
\[
2/900-4(52500/258984431)-1/5000=14117583221/11654299395000 .
\]
For fixed \(r\), \(r\le(1-v)/2\) persists when lowering \(v\) to any of the tested values. The derivative bound uses \(u\ge r\) and \(u\ge(1-v)/2\), both preserved in that comparison.

At \(v=12019/25000\) the exact replay certifies the base gap on both intervals outside the strip and the two strengthened gaps on the whole strip. All intervals are closed, including the ordered diagonal \(r=u\). Hence \(v<12019/25000\). At \(v=12/25\) the base gap excludes the closed tails through \(39/250\) and from \(113/500\). In this sector \(u=1-v-r\) gives the stated middle interval. Its lower endpoint exceeds \(4/16\), so each middle-label stage has rank at least five. At the largest label \(16v>7\), so the rank-sum inequality forces two ranks of eight.

## Closed lower-bound comparison

Suppose a selected weight \(p\le14061/100000\). It must be the smallest since \(2(14061/100000)+12019/25000<1\). At \(v=479/1000\) the base gap is positive on the closed interval \([13967/100000,14061/100000]\). Thus its largest complementary weight is below \(479/1000\).

For the ordered complementary weights \(u,v\), put \(\rho=u/v\), \(\kappa=\rho/(1+\rho)^2\), \(Z=G_u-\rho G_v\), and \(J=G_u-Z_+\). Use the weighted trace identity and affine majorant of #3715. The POVM isometry \(w\mapsto(G_u^{1/2}w,G_v^{1/2}w,G_p^{1/2}w)\) gives \(I-Y_\rho^2\succeq4\kappa G_p\) for \(Y_\rho=(2Z-(1-\rho)I)/(1+\rho)\) by compressing \(\operatorname{diag}(I,-\rho I,0)\) and its square. Write \(J=m_0(Z)-\rho G_p/(1+\rho)\) with \(m_0(z)=\min\{(z+\rho)/(1+\rho),\,\rho(1-z)/(1+\rho)\}\). Each slope gives \(m_0(Z)\succeq \rho(I-|Y_\rho|)/2\). Square-root monotonicity yields
\[
J\succeq-\kappa G_p+\frac{\rho}{2}h(4\kappa G_p),\qquad h(s)=1-\sqrt{1-s}-s/2.
\]
Take the full trace against \(C_p\succeq0\). Jensen in the \(G_p\) eigenbasis, with the \(C_p\) diagonals as weights, gives \(\operatorname{tr}(C_p h(4\kappa G_p))\ge16p\,h(4\kappa x_p)\). Here \(\operatorname{tr}C_p\le16p\), and \(a h(b/a)\) decreases with \(a\) for fixed \(b\) by convexity and \(h(0)=0\). The zero trace case gives zero on both sides.

Use \(h(s)\ge s^2/8+s^3/16\) on \([0,1]\). After division of the weighted trace identity by \(16u\), the \(x_p\)-dependent terms are \(x_p+(p\kappa/u)(x_p-\rho\kappa x_p^2-2\rho\kappa^2x_p^3)\). Their derivative is positive for \(0\le x_p\le p<1/5\), using \(\kappa\le1/4\). Substitute \(x_p=p\). With \(A(\rho),C(\rho)\) from the #3715 plane, the resulting return upper bound is
\[
p+\frac{1-\rho}{4}+\frac{(1+\rho)(A(\rho)+C(\rho)p)}{4\rho(1-p)}
+\frac{p^2}{(1-p)(1+\rho)}
-\frac{p^3\rho^2}{(1-p)(1+\rho)^3}
-\frac{2p^4\rho^3}{(1-p)(1+\rho)^5}.
\]
It increases in \(p\) at fixed \(\rho\) up to the tested weight. Indeed \(A+C>0\), and the final three terms have numerator \(p^2(1-Dp-Ep^2)\) over \((1-p)(1+\rho)\), with \(0\le D\le1/4\), \(0\le E\le1/8\). At the cutoff the first three terms decrease in \(\rho\) by the certified negative derivative at the test ratio and the negative intercept of \(A+Cp\) as a function of \(\rho\). The last three terms decrease since \(1/(1+\rho)\) decreases, while \(\rho^2/(1+\rho)^3\) and \(\rho^3/(1+\rho)^5\) increase on \((0,1]\). The smallest test ratio \(38039/47900\) is inside the #3715 plane's domain. At this ratio and \(p=14061/100000\) the upper bound is below \(S_*\) by more than \(9/10^6\). This excludes the closed lower cutoff.

## Exact replay

Run with assertions enabled and Python 3.8 or later. The script uses the standard library and the sibling #3715 replay and receipt, and can run from any working directory.

~~~sh
set -o pipefail
python3 -IB arbitrary-weight-tight-interval.py | cmp - arbitrary-weight-tight-interval.json
~~~

The command above uses files in this directory. The replay clears the strip denominator with the positive factor \((1-4r)^2\). It converts exact rational samples of each numerator and denominator into Bernstein coefficients on 16 equal closed cells per interval. All coefficient minima are positive on the 13 intervals, including the R456 comparisons. The replay records the exact gap at both ends of every interval, both lower-cutoff return gaps, and the monotonicity constants.

The scalar profile \((3/20,37/100,12/25)\) satisfies the recorded earlier moment bounds but is excluded by the new comparison. At \((19/100,33/100,12/25)\), the recorded returns and decoder traces meet the listed scalar comparisons, and three positive \(2\times2\) blocks sum to the singlet–axial target block. This control concerns a principal block and scalar inequalities. Full three-public CPTP feasibility requires the remaining Choi entries and the Kraus support equations. [Exact replay output](arbitrary-weight-tight-interval.json)
