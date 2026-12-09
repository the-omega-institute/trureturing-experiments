# Exact second-moment residual on a spectral arc

Fix a centered spectral interval and the complex survival amplitude at the half hold. The possible full-hold amplitudes form an intersection of two disks after subtracting the square of the half-hold amplitude. This gives the exact smallest departure from the exponential relation and a finite spectrum attaining it. [Phase-resolved half-hold threshold](half-hold-phase-band.md)

## The two disks

Let \(h=Bt/2\in[0,\pi]\) be the angular radius of the half-hold phasors and put \(c=\cos h\). The occupied phasors \(W_j\) obey \(|W_j|=1\), \(\operatorname{Re} W_j\ge c\), with weights \(w_j\ge0\) summing to one. Write \(z=\sum_jw_jW_j=x+iy\) and \(m_2=\sum_jw_jW_j^2\). Fix \(z\) with \(|z|<1\) and \(q=x-c\ge0\), and put
\[
D=1-|z|^2,\qquad A=2qz+D,\qquad R=m_2-z^2 .
\]
Then the exact feasible set of residuals is
\[
\boxed{\quad |R|\le D,\qquad |A+R|\le2q.\quad}
\]
Every feasible residual is realized by a spectrum on the arc with at most three occupied slots.

For necessity, the centered second moment is
\[
R=\sum_j w_j(W_j-z)^2,\qquad
\sum_j w_j|W_j-z|^2=D,
\]
which gives \(|R|\le D\). The modified weights \(t_j=w_j(\operatorname{Re}W_j-c)\) are nonnegative and sum to \(q\). Their complex moment is
\[
M=\sum_jt_jW_j=\frac{1+m_2}{2}-cz=\frac{A+R}{2},
\]
using \((\operatorname{Re}W)W=(1+W^2)/2\) for a unit phasor. Thus \(|M|\le q\), giving the second condition.

If \(q=0\), the second disk forces \(R=-D\), and all weight must lie at the two arc endpoints \(c\pm i\sqrt{1-c^2}\). Their weights are determined by \(y\). Specifically, they are \((1\pm y/\sqrt{1-c^2})/2\), both positive since \(|z|<1\) and \(x=c\). For \(c=-1\), the arc covers the whole circle. Here \(A=(z+1)^2\), so \(|A|+D=2q\) and the second disk contains the first. For \(c=1\), the arc is a singleton and there is no feasible \(|z|<1\). More generally if \(|z|=1\), the only possible distribution at that mean concentrates at \(z\), provided \(x\ge c\).

## Realizing the covariance boundary with two slots

Suppose \(|R|=D>0\). Choose a unit complex number \(V\) with \(V^2=R/D\). The line \(z+\rho V\) intersects the unit circle in two points \(W_-,W_+\), at parameters \(\rho_-<0<\rho_+\). Indeed the equation is
\[
\rho^2+2\operatorname{Re}(z\overline V)\rho-D=0 .
\]
Choose weights \(w_-=\rho_+/(\rho_+-\rho_-)\) and \(w_+=-\rho_-/(\rho_+-\rho_-)\). These are positive, give mean \(z\), and have centered second moment \(-\rho_-\rho_+V^2=DV^2=R\). Equality in the triangle bound for the centered second moment forces every nonzero \(W_j-z\) to lie on this same line. Thus the two unit points and their weights are determined, up to exchanging their labels or splitting degenerate slots.

To see that both points lie in the arc, temporarily allow the two modified weights \(t_\pm=w_\pm(\operatorname{Re}W_\pm-c)\) to be signed. They sum to \(q\) and have moment \(M=(A+R)/2\). Direct expansion gives
\[
q^2-|M|^2=t_-t_+|W_--W_+|^2 .
\]
The second disk makes the left side nonnegative, so \(t_-t_+\ge0\). Since their sum is nonnegative, neither modified weight is negative. The original weights are positive, so both phasors lie in the arc. This includes the case \(q=0\) when the two points lie at its edges.

## Realizing the interior with at most three slots

Suppose \(|R|<D\). Pick the unit arc endpoint \(e=c+i\sqrt{1-c^2}\). Subtract mass \(\lambda\) at \(e\) from the moments and renormalize the remaining mass to one. Use \(\xi=\lambda/(1-\lambda)\ge0\) and \(d_e=z-e\). The resulting variables are
\[
z_\xi=z+\xi d_e,\qquad
R_\xi=(1+\xi)(R-\xi d_e^2),\qquad
D_\xi=(1+\xi)(D-\xi|d_e|^2).
\]
They follow by replacing \(z,m_2\) by \((z-\lambda e)/(1-\lambda)\), \((m_2-\lambda e^2)/(1-\lambda)\). The modified-weight mass and moment are multiplied by \(1+\xi\), because \(\operatorname{Re}e=c\) and \((1+e^2)/2-ce=0\). Therefore the arc disk condition persists.

At \(\xi=0\), the covariance inequality is strict. At \(\xi=D/|d_e|^2\), its right side vanishes while \(|R-\xi d_e^2|>0\), since \(|R|<D\) and \(|\xi d_e^2|=D\). There is a first positive equality strictly before this value, with \(D_\xi>0\). The equality can also be solved directly by squaring while \(D-\xi|d_e|^2>0\), yielding
\[
\xi=\frac{D^2-|R|^2}{2\bigl(D|d_e|^2-\operatorname{Re}(R\overline{d_e}^{\,2})\bigr)} .
\]
Use the covariance boundary construction for the remaining moments and give those two phasors total mass \(1/(1+\xi)\). Add back the endpoint with mass \(\xi/(1+\xi)\). This produces the original \(z,m_2\) with at most three slots, including the full-circle case \(c=-1\).

## A direct representation on the arc disk boundary

If \(|A+R|=2q\), \(q>0\), and \(-1<c<1\), put \(U=(A+R)/(2q)\), so \(|U|=1\). Then \(R=2q(U-z)-D\) and the covariance disk implies
\[
D(\operatorname{Re}U-x)\ \ge\ q|U-z|^2>0.
\]
Write \(\alpha=\operatorname{Re}U-x\), \(\beta=\operatorname{Im}U-y\), \(\Delta=\operatorname{Re}U-c=q+\alpha\), and \(v=\sqrt{1-c^2}\). Take \(U\) with mass \(p=q/\Delta\) and the two edge phasors \(c\pm iv\) with masses
\[
w_\pm=\frac{1-p\pm(y-p\operatorname{Im}U)/v}{2}.
\]
The interior mass lies in \((0,1)\). To verify positivity of the edge masses, use the unit identity \(D=2x\alpha+2y\beta+\alpha^2+\beta^2\) to expand
\[
\alpha^2(1-c^2)-(\Delta y-q\operatorname{Im}U)^2
=\Delta[D\alpha-q(\alpha^2+\beta^2)]\ge0.
\]
Dividing the resulting bound \(|\Delta y-q\operatorname{Im}U|\le\alpha v\) by \(\Delta v\) gives \(|(y-p\operatorname{Im}U)/v|\le1-p\). The masses sum to one and the chosen real and imaginary parts give mean \(z\). Only \(U\) contributes to the modified moment, with \(M=p(\operatorname{Re}U-c)U=qU\). The identity for \(M\) then gives the prescribed \(R\). Any attaining spectrum at these moments has its modified weights concentrated at \(U\) by equality in \(|M|\le q\). Thus the occupied interior phasor and the two edge masses are fixed by the moments, with zero-weight edges optional.

## Exact smallest mismatch

The minimum of \(|R|\) over the two disks is
\[
\boxed{\quad \min |m_2-z^2|=\max(0,|A|-2q).\quad}
\]
When \(|A|\le2q\), zero belongs to both disks. Otherwise the nearest point of the arc disk to zero is \(R_*=(2q/|A|-1)A\), with \(|R_*|=|A|-2q\). It lies in the covariance disk because
\[
|A|-2q\le D-2q(1-|z|)\le D .
\]
For positive \(q\) it is strictly inside that disk and can be realized directly with the arc boundary weights. For \(q=0\) the solution is the two-edge case. The zero mismatch condition is equivalent to \(D+4cq\le0\) by expanding \(|A|^2-4q^2=D(D+4cq)\). This recovers the earlier fixed-phase bandwidth threshold.

For instance, for \(z=0.13+0.62i\) and \(c=-0.03\), the minimum mismatch is about \(0.350333238024\), attained at \(-0.334637102239-0.103688897523i\). For \(z=0.4\) and \(c=-0.6\), the mismatch can be zero.

The two disk bounds express the pair of second-order moment positivity tests for this centered arc. The proof above constructs the spectrum directly in each case. [Yang and Xie, Frequency-Selective Vandermonde Decomposition of Toeplitz Matrices with Applications](https://arxiv.org/abs/1605.02431)

## Replay

Run **`python3 ch39-phase-arc-exact-residual.py`** from this directory. It reconstructs eight nearest residuals, including the full-circle and zero-\(q\) cases, and reproduces three earlier zero-residual thresholds. It also reconstructs the moments of 960 seeded random finite spectra with at most three slots and checks the direct boundary formula on 200 arc disk boundary spectra. It also realizes 200 points sampled directly from the disk intersection.
