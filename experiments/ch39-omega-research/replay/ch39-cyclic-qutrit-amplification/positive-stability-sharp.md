# Sharp square-root stability on the positive cyclic qutrit ray

Use the canonical orientation \(\mathrm{true}\) and the notation of the
[positive stability proof](positive-stability.md). In particular,
\(A=UBU^*\), \(d=(1+\sqrt{33})/2\), \(x=(d+3)/4\), \(N=16+2d^2\),
\(\delta=x-S(B)\), and \(Q_u(A)-m_+(u)=u\delta/4\), where
\(m_+(u)=(1-4ux)/16\). Let \(\rho=\operatorname{dist}_F(A,\mathcal O)\)
for the physical orbit \(\mathcal O=\{U\zeta M(n)U^*/\sqrt N:
|\zeta|=1,\ n\in\mathbb R^3,\ \|n\|=1\}\).
For every complex Frobenius-unit \(4\times4\) test of rank at most three
and every \(u\ge0\),
\[
u\rho^2\le 1792\,[Q_u(A)-m_+(u)].
\]
For \(u>0\) equality occurs precisely on \(\mathcal O\). At \(u=0\) both
sides vanish for every admissible test. The exponent \(1/2\) on the
normalized excess \((Q_u-m_+)/u\) is sharp at each fixed \(u>0\), including
the positive amplification cutoff \(u_*=(7-\sqrt{33})/8\).
The least uniform numerical constant remains open. The stability inequality
applies on the full nonnegative pairing ray. The positive qutrit PSD interval
is \(0\le u\le u_*\). [Frozen Lean transport](https://github.com/the-omega-institute/trureturing/blob/f8774445b384104e7fa27ee01fe3c0cb19fdf277/D5/S3/Quantum/QuantumChannels/CyclicPauli/CyclicChoiModel.lean#L829) ·
[Written rank-three floor and PSD cutoff proof](https://github.com/the-omega-institute/trureturing-experiments/blob/81c2147acff7df31c92398513a761a9ad5c4a40a/experiments/ch39-omega-research/replay/ch39-cyclic-qutrit-amplification/positive-ray.md?plain=1#L1-L104)

The supplement's written proof establishes the 1792 bound and the sharp rate.

## A wider range for the local estimate

Keep the landed proof's support notation \(r,\tau,h,\alpha,\beta,k,W,Z,E,K\)
and write \(\lambda\) for its half signed trace. Since
\(\alpha+3\beta=4x-1\), one has \(\alpha\beta\le(4x-1)^2/12\).
With \(19/12<x<8/5\), the coefficient of \(h^2\) in \(2-D_r\) satisfies
\[
\frac{16(x-1)}{(4x-1)\alpha\beta}>
\frac{192(7/12)}{(27/5)^3}=\frac{14000}{19683}>\frac12 .
\]
The least entry weight in \(W\) is \(x-1>7/12\). The landed estimate
\(\delta\ge(2-D_r)W(B)/2\) therefore gives
\[
\delta\ge \frac{x-1}{2x}(3-r)+\frac{h^2}{5},
\]
using \((14000/19683)(7/24)>1/5\). If \(\delta\le1/224\), this forces
\(r=3\) and \(h^2\le5/224<(3/20)^2\), so \(1/10<\tau<2/5\).

In that interval the rephased kernel \(q=(a,w)\) satisfies \(a>3/4\)
and \(\|w\|<2/3\). The representer bounds
\(\alpha\ge7/8,\ \beta\ge9/8,\ k\ge5/4,\ g=(x-1)/(x\beta)\le1/2\)
still hold. Since \(\alpha+\beta<3\),
\(\alpha^{-1}+\beta^{-1}>4/3\), and the mixed transpose defect gives
\(|\lambda|\|\Re w\|\le K+2\|E\|_F\).
For the landed choice \(w_*=-in/2\), its direction and length estimate
still holds because \(\sqrt\tau+1/2>2/3\).
At fixed \(a,\tau\), the three block coefficients for changing \(w\) to
\(w_*\) are bounded by \(8/7,8/9,7/12\). Their squares sum to less
than \(4\), using \(g(\|w\|+\|w_*\|)\le7/12\).
At fixed \(w_*\), the change from \((a,\tau)\) to \((\sqrt3/2,1/4)\)
still has block bounds \(1,2,1,1\) times \(|h|\). The landed coefficient
estimates use the displayed bounds on \(\alpha,\beta,k,g\) and
\(|a-\sqrt3/2|\le2|h|/3\), all valid here.

These bounds give the line estimate on the wider interval. The completion
bounds the three squares with weights \(1/2,1/4,1/2\), so the
[line-to-orbit estimate](positive-stability.md#general-estimate) gives
\(\rho^2\le412\delta\) for \(\delta\le1/224\). Above that seam, phase
optimization gives \(\rho^2\le2<448\delta\). Thus \(\rho^2\le448\delta\), with strict
inequality whenever \(\delta>0\), and the transport gives \(4\cdot448=1792\).
The zero-deficit characterization is the one in the landed proof.

## Exact complex right-kernel witnesses

Let \(M=M(e_1)\), with \(e_0\) the singlet coordinate and \(e_1,e_2,e_3\)
the triplet coordinates. Use the vectors
\[
q=(\sqrt3,-i,0,0)^{\mathsf T}/2,\qquad
v=(1,i\sqrt3,0,0)^{\mathsf T}/2,\qquad
p=(-1,i\sqrt3,0,0)^{\mathsf T}/2 .
\]
Then \(M=4pv^*+d(e_2e_2^*+e_3e_3^*)\). For real \(|t|\le1/5\) put
\[
c=\frac{1-t^2}{1+t^2},\quad s=\frac{2t}{1+t^2},\quad
\eta=\frac{3+4i}{5},\quad \omega=\frac{5+12i}{13},\quad
q_t=cq-\eta sv,\quad v_t=cv+\bar\eta sq,\quad P_t=I-q_tq_t^* .
\]
The vectors \(q_t,v_t\) are orthonormal and \(c\ge12/13\). Define
\[
F(a,b)=4p(av^*+\eta bq^*)+d(e_2e_2^*+e_3e_3^*),\qquad L=N-16s^2 .
\]
The right-unitary test is \(B_{\rm rot}=\omega F(c,s)/\sqrt N\).
The normalized projection test is
\(B_{\rm proj}=\omega MP_t/\sqrt L=\omega F(c^2,cs)/\sqrt L\).
The rotation replaces \(v^*\) by \(v_t^*\) through a unitary on the right.
The projection replaces it by \(cv_t^*\), with \(c>0\). Both have rank
three, with right kernel \(\mathbb Cq_t\) and physical right support
\(UP_tU^*\). The identities
\[
\Re[(q_t)_1\overline{(q_t)_0}]=4cs/5,\qquad
\|P_t-P_{t=0}\|_F^2=2s^2,\qquad
(P_t)_{00}=\tfrac14+\tfrac12 s^2+\tfrac{3\sqrt3}{10}cs
\]
give a phase-invariant kernel witness for every \(t\ne0\) and the latitude
limit \(((P_t)_{00}-1/4)/t\to3\sqrt3/5\). The real product on the left
vanishes on all orbit kernels.
In particular, the witness detects the phase \(\eta\) inside the right kernel.

For a unit direction \(n\), write \(\mu=n_1\) and \(y=1-\mu\). The orbit
kernel is generated by \(q(n)=(\sqrt3,-in)^{\mathsf T}/2\), and
\(\langle q(n),q_t\rangle=c(3+\mu)/4-\sqrt3\,\eta s(1-\mu)/4\).
This is on the segment from \((c-\sqrt3\,\eta s)/2\) to \(c\), with the
first endpoint of strictly smaller modulus since \(\sqrt3|s|<c\).
Thus \(e_1\) gives the unique closest orbit kernel in principal angle
and projector distance.

For either family let \(z=\langle M(n),F(a,b)\rangle_F\), with the first
slot conjugate-linear, and \(m=16a+2d^2\). Direct multiplication gives
\[
m-z=y(A_0+\eta H),\quad
A_0=6a+(d-3)(d-3a)(1+\mu),\quad
H=\sqrt3\,b[2+(d-3)(1+\mu)] .
\]
Using \(10/3<d<7/2\), \(81/100\le a\le1\), and \(|b|\le2/5\) gives
\(1<\Re(A_0+\eta H)<11,\ |\Im(\eta H)|<3,\ m>35\).
Indeed \(6a\le A_0<6+7/2-3(81/100)\) and \(|H|<3\).
For \(y>0\) this gives \(\Re z>m-22>0\),
\(m^2-(\Re z)^2>35y\), and \((\Im z)^2\le18y\). Thus \(|z|\)
has its unique maximum at \(e_1\), where \(z=m>0\).
Each displayed test has unique closest orbit phase \(\omega\) there.

The projection also minimizes distance to the orbit among all unit tests
with the prescribed kernel. For a fixed orbit direction, Frobenius
projection onto the matrices that annihilate \(q_t\) is \(V\mapsto VP_t\).
The maximum squared overlap after normalization is
\(\|M(n)P_t\|_F^2/N=1-\|M(n)q_t\|^2/N\) by Cauchy–Schwarz.
The rank-one block of \(M(n)^*M(n)\) has eigenvalue \(16\) on
\((1,i\sqrt3 n)^{\mathsf T}/2\), the transverse triplet plane has eigenvalue
\(d^2\), and the orbit kernel has eigenvalue zero. Expanding these components
gives
\[
\|M(n)q_t\|^2-16s^2
=y\bigl[G+(3-d^2/4)y\,|c+\sqrt3\,\eta s|^2\bigr],\qquad
G=\tfrac{d^2}{2}c^2+(\tfrac{3d^2}{2}-24)s^2+d\sqrt3\,cs\Re\eta .
\]
Here \(3-d^2/4>0\) by \(d^2=d+8\), and the bounds on \(c,s,d\) give
\(G>9/2-88/75-14/5=79/150>0\). The best direction is uniquely \(e_1\).
Equality in Cauchy–Schwarz gives precisely the phases of \(MP_t/\sqrt L\).

The score of \(F(a,b)\) is \(12a^2+8da+2d^2-4b^2\). Its squared norm is
\(16(a^2+b^2)+2d^2\). The difference between \(x\) times this squared norm
and the score is \(4d(1-a)^2+(4d+16)b^2\). Using the maximizing overlap
gives the exact deficit and distance after unit normalization.

| Test | \(\delta\) | \(\rho^2\) |
| --- | --- | --- |
| Right-unitary | \((1-c)[16(1+c)+8d]/N\) | \(32(1-c)/N\) |
| Normalized projection | \(4s^2(d+4c^2)/L\) | \(2(1-\sqrt{L/N})\) |

For both families, \((1-c)/t^2\to2\) and \(s^2/t^2\to4\) give
\[
\lim_{t\to0}\frac{\delta}{t^2}=\frac{16(d+4)}{N},\qquad
\lim_{t\to0}\frac{\rho^2}{t^2}=\frac{64}{N},\qquad
\lim_{t\to0}\frac{u\rho^2}{Q_u(A)-m_+(u)}=\frac{16}{d+4}\quad(u>0).
\]
For the rotation the last ratio is exactly \(16/[2(1+c)+d]\) at \(t\ne0\).
The positive limits for deficit and distance squared rule out every
distance upper exponent above \(1/2\), or excess lower exponent below \(2\)
in distance, at any fixed \(u>0\). The landed singlet test has constant
positive distance and excess \(u(x+3/2)/4\), which also rules out a
uniform square-root bound using normalization by \(u^p\) for \(p<1\)
as \(u\downarrow0\).

## Exact replay

Run from this directory with Python 3.10 or later and the standard library.

    python3 -IBS positive-stability-sharp.py | cmp positive-stability-sharp.json -

The supplement uses the original replay's exact field, scalar checks,
quadratic interpolation nodes and fixture validation in both frames.
It checks the new polynomial identities and scalar bounds, and verifies
both complex witness families at zero, small signed parameters and the
endpoints. In the [exact receipt](positive-stability-sharp.json), each fixture has rank three
in both frames, coordinates for the normalized deficit and cutoff excess,
and the optimized squared distance. The projection distance keeps its
radical symbolic. The written inequalities prove the continuum claims.
