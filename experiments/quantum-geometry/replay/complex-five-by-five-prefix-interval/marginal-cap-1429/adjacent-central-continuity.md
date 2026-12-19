# R449 adjacent central continuity at trial 14.29

Let \(P:\mathbb C^5\to M_5(\mathbb C)\) be complex linear with \(\|P(v)\|_{\rm op}\le\|v\|_2\). Assume tensor mass \(\tau\ge\tau_0=1429/100\), and a fixed least-spread coefficient slot \(C\), including ties. For the actual marginal Grams \(H_C,H_L,H_R\), put \(h_i=\|H_i-(\tau/5)I\|_F^2\), \(y=\sqrt{4h_C/5}\) and \(\Delta=h_L+h_R-2h_C\). Take a unit \(w\) and matching left and right frames with \(D=P(w)=\operatorname{diag}(d_i)\), \(d_i=\sqrt{x_i}\), \(1\ge x_1\ge\cdots\ge x_5\ge0\). Impose the central guards
\[
y\in[147/500,153/500],\qquad z\in[11/200,13/200],\qquad
T=\sum_i x_i=1429/500-y+z .
\]

Write \(H=\{1,2\}\), \(U=\{3,4,5\}\), \(J=\{1,2,3\}\), \(Z=\{4,5\}\). In an orthonormal basis \(v_\alpha\) of \(w^\perp\), put \(A_\alpha=P(v_\alpha)\), \(p_{ij}=((A_\alpha)_{ij})_\alpha\), \(b_{ij}=\|p_{ij}\|^2\), \(n_{ij}=b_{ij}+b_{ji}\) for \(i<j\), \(N_j=n_{1j}+n_{2j}\) for \(j\in U\), and \(M=\sum_{i,j\in Z}b_{ij}\). Set \(\delta=2-x_1-x_2\), \(s=\sum_{j\in U}x_j\), \(u=x_4+x_5\), and \(F_0=2e_2(x)-4T+6\).

## Directional necessary inequality

For any \(0\le r\le\theta<x_3\), define \(N=\sum_{j\in U}N_j\) and
\[
\begin{split}
\mathcal E&=6\delta+\delta(\tau-T)+2\sqrt{(2-\delta)\delta\,s(3-s)},\\
\mathcal R_{r,\theta}
 &=r(\tau-3-2\delta-u)
   -2\big((r-x_4)_+ +(r-x_5)_+\big)
   +(\theta-r)M-\frac{\theta u(1-x_3)}{x_3-\theta}.
\end{split}
\]
For \(0\le\delta\le1\) the actual masses obey
\[
\boxed{\quad
F_0+8(3-T)-\mathcal E+\mathcal R_{r,\theta}
-\sum_{j=3}^5(1+\delta-s+x_j+r)N_j
\ \le\
15\left(\frac23(3-\tau/5)^2-\frac{y^2}{24}-\frac{\Delta}{30}\right).
\quad}
\tag{1}
\]
Also, with \(V_j=C(x_1,x_j)+C(x_2,x_j)\) and \(C(a,b)=2-2(\sqrt{ab}-\sqrt{(1-a)(1-b)})_+\), the cap gives
\[
 M\ge M_*=\big(\tau-3-2\delta-u-(14-2\sqrt5)-V_3\big)_+.
\tag{2}
\]
Together (1) and (2) retain off-diagonal second minors \(34,35,45\) and principal tail minors. The slope \(r\) transfers part of the mass on the last three coordinates into the leading-to-tail coefficients \(1+\delta-s+x_j+r\). Those coefficients can be priced with the same charge that powers #3707.

For \(k>1\), put
\[
c_j=\frac{k(k+\sqrt{x_2})}{2(k^2-x_j)},\qquad
\rho=\frac{\sqrt{x_5}}k,\qquad
E=\big(3+(\sqrt{1+\rho^2}-\rho)^2\big)\left(2+\frac{\delta}{k^2-1}\right).
\]
Use \(0\le N_j\le V_j\) and the #3707 charge \(\sum_j c_jN_j\le E\). For \(m_j=1+\delta-s+x_j+r\) this yields
\[
 \sum_j m_jN_j\le U_p=pE+\sum_j(m_j-pc_j)_+V_j\qquad(p\ge0).
\tag{3}
\]
In (1) replace \(M\) by \(M_*\) and \(\sum_j m_jN_j\) by \(U_p\). A strictly positive excess of the resulting left side over \(15A_C\) for any admissible \(k,r,\theta,p\) excludes the spectrum. [#3707 charge and rectangle evidence](closed-tail-union.md)

## Proof of the directional bound

On the coefficient unit sphere let \(F=2\|\Lambda^2P\|_F^2-4\|P\|_F^2+6\). Its multiaffine singular-square interpolation has vertex values \(6,2,0,0,2,6\), so \(F\ge0\). The complex Haar projector moment \((I+\mathrm{Swap})/30\) gives
\[
\mathbb E T^2=\frac{\tau^2+\operatorname{tr}H_C^2}{30},\qquad
\mathbb E\sum_i x_i^2=\frac{\operatorname{tr}H_L^2+\operatorname{tr}H_R^2}{30}.
\]
The cap bounds the second expectation above by \(\mathbb E T=\tau/5\), and the marginal traces bound it below by \((\tau/5)^2/3\). Thus \(\tau\le15\). Substituting the two moments in \(F=T^2-\sum_i x_i^2-4T+6\) gives \(A_C=\mathbb E F=\frac23(3-\tau/5)^2-y^2/24-\Delta/30\).

For a unit \(v\perp w\), averaging over the four phases of \(\sqrt t\,w+\zeta\sqrt{1-t}\,v\) gives
\[
 t^2 F_0+(1-t)^2F(v)+t(1-t)\left(2\|[a]\Lambda^2(D+aP(v))\|_F^2-4(T+\|P(v)\|_F^2)+12\right).
\]
The four phases give the uniform phase mean. The Haar moments of \(t\) are \(\mathbb E t=1/5\), \(\mathbb E t^2=1/15\) and \(\mathbb E(1-t)^2=2/3\). Haar averaging over \(v\) gives a quarter of the basis sum for the quadratic terms. Consequently
\[
15 A_C=F_0+8(3-T)+G+10\,\mathbb E_{v\in w^\perp}F(v),\qquad
G=\sum_\alpha\|[a]\Lambda^2(D+aA_\alpha)\|_F^2-2(\tau-T).
\tag{4}
\]
[R448 double-zero proof and Haar moment at the #3709 head](https://github.com/the-omega-institute/trureturing-experiments/blob/003dc19a8c4c7b2b4b5541c472ed66e33a3e456f/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/marginal-cap-1429/saturated-double-zero.md)

Each nonprincipal first-minor coefficient has one entry and contributes \((T-x_i-x_j)b_{ij}\) for \(i\ne j\). The principal terms contribute \(\sum_{i<j}\|d_i p_{jj}+d_j p_{ii}\|^2\). Thus the two leading diagonals cost at most \(2\delta\), since \(b_{ii}\le1-x_i\). The leading off-diagonal pair costs at most \(2n_{12}\le4\delta\), using the rectangle bound. Indeed, if \(A=\sqrt{x_1x_2}\), \(B=\sqrt{(1-x_1)(1-x_2)}\), then \(A+B\le1\) and \(A^2-B^2=1-\delta\), so \(A-B\ge1-\delta\) for \(\delta\le1\). After subtracting twice the entry mass, the negative coefficient on a leading-to-tail entry is \(2-x_{i'}-s+x_j\le1+\delta-s+x_j\), where \(i'\) is the other leading index.

For the tail diagonals, the principal minors with one leading index supply \((2-\delta)\sum_{j\in U}b_{jj}\) with a possible cross term of size at most
\(2\sqrt{(2-\delta)\delta\,s(3-s)}\). This follows from
\(\sum_{i\in H}d_i\|p_{ii}\|\le\sqrt{(2-\delta)\delta}\)
and \(\sum_{j\in U}d_j\|p_{jj}\|\le\sqrt{s(3-s)}\).
The remaining tail mass loses at most \(\delta(\tau-T)\) from all tail diagonal and off-diagonal coefficients together. The tail contribution left after these losses is
\[
 R=x_5 n_{34}+x_4 n_{35}+x_3 n_{45}+\sum_{i<j,\ i,j\in U}\|d_i p_{jj}+d_j p_{ii}\|^2.
\]
Estimate the terms involving \(M\) with the direct sum of the \(34,35\) principal vectors and the two \(45\) off-diagonal vectors. In this sum the leading part \(X\) has \(\|X\|^2=x_3 M\), and the perturbation \(Y\) has \(\|Y\|^2=u b_{33}\le u(1-x_3)\). The \(45\) principal term is nonnegative. Completing the square gives \(\|X+Y\|^2\ge \theta M-\theta u(1-x_3)/(x_3-\theta)\), also at \(\theta=0\). Furthermore \(n_{34},n_{35}\le2\) and
\[
 n_{34}+n_{35}+M\ge\tau-T-3\delta-N-(1-x_3)=\tau-3-2\delta-u-N.
\]
It follows that \(R\ge\mathcal R_{r,\theta}-rN\). Substitution into (4) proves (1).

The blocks \(J\times J,J\times Z,Z\times J,Z\times Z\) partition the transverse mass \(\tau-T\). The first block has mass at most \(3\delta+1-x_3+V_3\). For each cross block, maximize over the coefficient input, conjugate the left physical input coordinates, and project to \(w^\perp\). This gives a complex bilinear contraction \(\mathbb C^2\times\mathbb C^3\to\mathbb C^4\) in the same frame, also for unsaturated heads and positive tails. Write its slices as \(B_0,B_1:\mathbb C^3\to\mathbb C^4\), \(D_a'=I-B_a^*B_a\succeq0\), and \(d_a'=\operatorname{tr}D_a'\). For each unit \(v\in\mathbb C^3\), the Gram of \(B_0v,B_1v\) is bounded above by \(I_2\). Averaging the determinant condition of the complementary Gram over \(v\) gives
\[
\|B_0^*B_1\|_F^2+|\operatorname{tr}(B_0^*B_1)|^2
\le d_0'd_1'+\operatorname{tr}(D_0'D_1')\le 2d_0'd_1'.
\]
If \(W\) is the block mass, \(\operatorname{tr}[(I-B_0B_0^*)(I-B_1B_1^*)]\ge0\) gives \(W-4\le\|B_0^*B_1\|_F^2\) and \(6-W=d_0'+d_1'\ge0\). Hence \(W-4\le(6-W)^2/2\), which implies \(W\le7-\sqrt5\). Subtracting the \(J\times J\) ceiling and both cross-block ceilings yields (2).

At the saturated double-zero direction the errors vanish, \(s=x_3\), and one can take \(r=0,\theta\uparrow x_3\). Taking \(k\downarrow1\) gives \(\sum_j N_j/(1-x_j)\le8\). Then \(m_j=1-x_3+x_j=(1-x_3)/(1-x_j)\) for \(j=3,4,5\) on that face. Equation (1) reduces to \(x_3M\le15 A_C\). The central trace gives \(x_3\ge607/1000\), so the uniform Haar budget gives \(M<1/4\). Equation (2) gives \(M>403/500\) using \(7-\sqrt5<24/5\) and \(\sqrt{x_3}\ge779/1000\). This recovers the R448 contradiction for every actual mass allocation on the face, including the numerical guard point of the #3707 scalar relaxation.

## Full-cap derivation of the inherited ceilings

Let \(c_{ij}=(D_{ij},p_{ij})\) be the full coefficient vector. The operator cap lets us optimize the coefficient input and bound the resulting vector norm for every pair of unit physical inputs. Use \(\sqrt{1-t}\,e_i+\zeta\sqrt t\,e_j\) on both slots. Averaging the squared vector norm over the four phases gives
\[
 (1-t)^2\|c_{ii}\|^2+t^2\|c_{jj}\|^2+
 t(1-t)(2\Re\langle c_{ii},c_{jj}\rangle+n_{ij})\le1.
\]
After division by \(t(1-t)\), the infimum of the two diagonal deficit terms is \(2\sqrt{(1-\|c_{ii}\|^2)(1-\|c_{jj}\|^2)}\). By Cauchy–Schwarz, adding \(2\sqrt{b_{ii}b_{jj}}\) to this infimum gives at most \(2\sqrt{(1-x_i)(1-x_j)}\). Also \(n_{ij}\le2\) from the individual vector caps. This gives \(C(x_i,x_j)\), including zero deficits by taking the infimum at the appropriate endpoint.

To verify the #3707 charge in the present frames, fix \(i\in H\) and a transverse unit slice \(A=P(v)\), set \(h=k^2-1\), and write \(\mathscr H(X)=\left(\begin{smallmatrix}0&X\\X^*&0\end{smallmatrix}\right)\). The cap gives \(kI-\mathscr H(D+\sqrt h\,\zeta A)\succeq0\). Starting at the positive eigenvector \(p=(e_i,e_i)/\sqrt2\), test \(p\pm\sqrt h\,q\) against the caps at phases \(\pm\zeta\). Averaging the two bounds drops the odd terms. Optimize \(q\) on the doubled tail space, where \(kI-\mathscr H(D)\) is positive definite. Inverting its \(2\times2\) blocks gives
\[
 \sum_{j\in U}\frac{k}{2(k^2-x_j)}
 \left(|A_{ij}|^2+|A_{ji}|^2+2(d_j/k)\Re(\zeta^2 A_{ij}A_{ji})\right)
 \le\frac{k-d_i}{h}.
\]
Multiply by \(k+d_i\), then normalize by \(B_i=1+(1-x_i)/h\). The six normalized incident columns form a \(4\times6\) matrix \(D_i\). The even form has trace \(t_i=\sum_j k(k+d_i)n_{ij}/(2(k^2-x_j)B_i)\) and \(D_iD_i^*\preceq I\). The maximized harmonic is the absolute value of a symmetric quadratic form with matrix \(Q_i=D_i\,\Omega\,D_i^{\mathsf T}\), where \(\Omega\) has three swap blocks with weights \(d_j/k\). Summing in a Takagi basis gives \(t_i+\|Q_i\|_*\le4\).

If \(t_i>3\) and \(\rho>0\), write \(D_i=G_i^{1/2}V_i\) with \(G_i=D_iD_i^*\) and \(V_iV_i^*=I\). The intersection of \(\operatorname{ran}(V_i^{\mathsf T})\) and \(\Omega^{-1}\operatorname{ran}(V_i^*)\) has dimension at least two. On its two-dimensional preimage in \(\mathbb C^4\), \(V_i\Omega V_i^{\mathsf T}\) expands by at least \(\rho\) in norm. Thus its two leading singular values are at least \(\rho\). If the last two ordered eigenvalues of \(G_i\) are \(\lambda_3,\lambda_4\), then \(\lambda_3\lambda_4\ge\lambda_3+\lambda_4-1\ge t_i-3\), since all eigenvalues are at most one. Taking the second exterior power of \(Q_i\) and bounding the smallest singular value of each invertible exterior factor gives \(\sigma_1(Q_i)\sigma_2(Q_i)\ge\rho^2(t_i-3)\). Therefore \(t_i+2\rho\sqrt{t_i-3}\le4\). The cases \(t_i\le3\) or \(\rho=0\) follow from the even bound. Solving for \(t_i\) and summing the two rows yields \(E\) with the smaller head square in the common costs \(c_j\).

## Exact verification

The affine image of the \(y,z\) rectangle is \(T\in[2607/1000,2629/1000]\). On this guard \(15A_C\le59047/400000\) from \(y\ge147/500\), \(\Delta\ge0\) and \(\tau\in[\tau_0,15]\). From \(s<1\) the replay uses \(F_0\ge2e_2(x_3,x_4,x_5)\), since the difference is \(2\delta(1-s)+2(1-x_1)(1-x_2)\). It uses \(\tau_0\) in the terms increasing with mass, \(15\) in the subtracted error, and \(\delta_*=2(1-\ell_2)\) as an upper bound on \(\delta\) when \(x_2\ge\ell_2\).

Each cell is a closed product of intervals in \(T,x_4,x_5\), restricted to \(x_4\ge x_5\). For fourth interval \([b_\ell,b_h]\), fifth interval \([c_\ell,c_h]\) and trace interval \([T_\ell,T_h]\), the third square is enclosed in \([T_\ell-2-b_h-c_h,T_h-2+\delta_*-b_\ell-c_\ell]\). Over the seven roots these bounds are in \([333/1000,632/1000]\), above the fourth square and below the lowest head threshold. Taking the coordinate hull after imposing \(x_4\ge x_5\) keeps every ordered point, and both children contain the splitting midpoint. The directed replay uses exact rational brackets for square roots. It lowers the costs and raises the charge and rectangle caps, then solves the resulting capped-budget maximization by filling caps in decreasing ratio of weight to cost. The last filled ratio gives a dual price in (3), or price zero suffices when the charge is unspent.

Run from this directory with Python 3.10 or later and assertions enabled. Both scripts use the standard library.

    python3 -IBS adjacent-central-continuity-identities.py
    python3 -IBS adjacent-central-continuity.py > adjacent-central-continuity.actual.jsonl
    cmp adjacent-central-continuity.jsonl adjacent-central-continuity.actual.jsonl

The identity checker verifies 100 first-minor coefficients, all 32 singular-square cube vertices, the four-phase cancellation and the Haar factors. The seven receipt lines give the panel thresholds, cell counts, maximum depths, rational margin floors and ordered leaf digests. All 5,942 cells have certified margin at least \(1/1000\) on the \(15A_C\) scale. The receipt SHA-256 is 4396939f052b2abb9b645f64ca76dd667ef0fd7bddb9afea80d7ba551e23b95a. [Directed replay](adjacent-central-continuity.py) · [Exact receipt](adjacent-central-continuity.jsonl) · [Identity checker](adjacent-central-continuity-identities.py)

## Closed exclusions and their overlap

The two low-tail boxes apply throughout the stated \(y,z\) guards.

| Lower \(x_2\) | Upper \(x_4\) | Closed cells | Lower margin |
|---:|---:|---:|---:|
| \(9999/10000\) | \(3/100\) | 175 | \(539/500000\) |
| \(99999/100000\) | \(1/20\) | 173 | \(1011/1000000\) |

The next strips hold for all \(x_4\in[x_5,137/1000]\). The upper fifth endpoint equals the older #3707 lower fifth endpoint in each row. The union therefore excludes every \(x_5\) at or above the new lower endpoint at that row's head threshold, subject to the same central guards and \(x_4\le137/1000\).

| Lower \(x_2\) | New lower \(x_5\) | #3707 seam | Closed cells | Lower margin |
|---:|---:|---:|---:|---:|
| \(99999/100000\) | \(3/1000\) | \(19/250\) | 1020 | \(1/1000\) |
| \(9999/10000\) | \(11/1000\) | \(41/500\) | 1540 | \(1007/1000000\) |
| \(1999/2000\) | \(1/20\) | \(47/500\) | 532 | \(1009/1000000\) |
| \(999/1000\) | \(17/200\) | \(13/125\) | 305 | \(1013/1000000\) |
| \(1997/2000\) | \(21/200\) | \(14/125\) | 2197 | \(1001/1000000\) |

At \(x_2\ge9999/10000\), the matching box and strip overlap on \(11/1000\le x_5\le x_4\le3/100\). At \(x_2\ge99999/100000\), their overlap is \(3/1000\le x_5\le x_4\le1/20\). The two boxes intersect at \(x_2\ge99999/100000,\ 0\le x_5\le x_4\le3/100\). Each of the five strips shares its upper fifth-square face with the corresponding #3707 panel. At \(x_2=1\), the first strip also overlaps the older saturated-head row on \(37/500\le x_5\le19/250\), with \(x_5\le x_4\le137/1000\). Inside the central guards the closed #3709 neighborhood \(x_2\ge1-10^{-12},\,x_4\le10^{-12}\) is contained in both R449 boxes. The wider #3709 theorem applies on \(y\le21/50\) across the trace range, with arbitrary ordering of the marginal spreads. [#3707 closed tail union](closed-tail-union.md) · [#3709 double-zero neighborhood](https://github.com/the-omega-institute/trureturing-experiments/pull/3709)

The trace and order guards admit the strictly unsaturated sample \(y=3/10,\ z=3/50,\ x=(1,9999/10000,5781/10000,1/50,1/50)\), below every older fifth threshold. The proof excludes this numerical guard sample as a tensor direction.

## Residual of the combined cover

Inside the central guards and \(x_4\le137/1000\), the following rows describe the complement of the R449 and #3707 union. The central portion of the #3709 neighborhood is already included. Apply the row for the given \(x_2\), with the common order and trace conditions still in force.

| Second square \(x_2\) | Required upper restriction on \(x_5\) | Additional lower restriction on \(x_4\) |
|---|---|---|
| \([99999/100000,1]\) | \(x_5<3/1000\) | \(x_4>1/20\) |
| \([9999/10000,99999/100000)\) | \(x_5<11/1000\) | \(x_4>3/100\) |
| \([1999/2000,9999/10000)\) | \(x_5<1/20\) | |
| \([999/1000,1999/2000)\) | \(x_5<17/200\) | |
| \([1997/2000,999/1000)\) | \(x_5<21/200\) | |
| \(x_2<1997/2000\) | \(x_5<113/1000\) | |

At \(y=3/10,\ z=3/50\), the ordered point \(x=(1,1,139/250,3/50,1/500)\) belongs to the residual even with both heads saturated. The point \(x=(1,624/625,1973/5000,9/80,9/80)\) belongs to the last row at the same \(y,z\). These are examples of residual numerical guards. The global trial-14.29 bound remains open.
