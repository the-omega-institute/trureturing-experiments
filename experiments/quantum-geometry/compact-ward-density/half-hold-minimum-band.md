# Minimum spectral band for exact half-hold probabilities

Two exact survival probabilities fix a minimum spectral width even when the state has arbitrarily many energy components. For exponential amplitude rate \(a>0\) and full hold time \(t>0\), put \(r=e^{-at}\). The target probabilities at \(t/2\) and \(t\) are \(r\) and \(r^2\). The sharp width changes form at \(r=1/3\). [Finite-band amplitude comparison](survival-bandwidth.md)

## Minimum band and attaining spectra

Let \(B\) be the radius of an interval containing all occupied angular frequencies, so its full width is \(2B\). A common frequency shift changes only the phase of each survival amplitude, so center that interval at zero. Write \(b=Bt\) and \(\theta_j=\delta_jt/2\in[-b/2,b/2]\) for the half-hold phases. For spectral probabilities \(w_j\ge0\) summing to one, the two amplitudes are
\[
m_1=\sum_j w_j e^{-i\theta_j},\qquad m_2=\sum_j w_j e^{-2i\theta_j}.
\]
The least \(b\) subject to \(|m_1|^2=r\) and \(|m_2|^2=r^2\) is
\[
\boxed{
b_{\min}(r)=
\begin{cases}
2\arccos\!\left(\dfrac{\sqrt{1+r}}2\right),
  & \dfrac13\le r<1,\\[6pt]
2\arccos\!\left(\dfrac{2\sqrt r+r-1}{2(1-\sqrt r)}\right),
  & 0<r\le\dfrac13 .
\end{cases}}
\]
The first branch uses the two band edges. The second allows a third occupied frequency at the center. At their common point, \(r=1/3\), the center weight vanishes.

## The two-edge branch

Let \(\theta,\theta'\) be independent draws from the half-hold phase distribution and write \(\Delta=\theta-\theta'\). Then \(|\Delta|\le b\), and expanding the squared moduli gives
\[
1-r=\mathbb E[1-\cos\Delta],\qquad
1-r^2=\mathbb E[1-\cos(2\Delta)].
\]
For \(b\le\pi\), the identity \(1-\cos(2\Delta)=4\cos^2(\Delta/2)(1-\cos\Delta)\) and the phase bound imply
\[
1-r^2\ge 4\cos^2(b/2)(1-r).
\]
Dividing by \(1-r>0\) yields \(b\ge2\arccos(\sqrt{1+r}/2)\). That necessary bound is below \(\pi\), so it also holds when \(b\ge\pi\).

At this bound take the two phases \(\pm b/2\) with weights
\[
w_\pm=\frac{1\pm\sqrt{(3r-1)/(3-r)}}2 .
\]
They are real and positive for \(1/3\le r<1\), and \(w_+w_-=(1-r)/(3-r)\). Since \(1-\cos b=(3-r)/2\), these weights give \(1-|m_1|^2=2w_+w_-(1-\cos b)=1-r\). Every distinct phase pair has distance \(b\), so the doubled-phase inequality is an equality and \(|m_2|^2=r^2\).

Equality in the band bound forces every pair of distinct occupied phases to have distance \(b\). The factor \(1-\cos\Delta\) is positive for a nonzero difference in this band, and \(\cos^2(\Delta/2)\) decreases strictly with \(|\Delta|\). At least two distinct phases are occupied because \(r<1\). Thus only the two endpoints occur, and the product of their weights fixes the unordered pair of weights above.

## The center-and-edges branch

For \(b\le2\pi\), put \(c=\cos(b/2)\) and \(s=\sqrt r\). Every \(x=\cos\theta_j\) lies in \([c,1]\), where the secant bound \(x^2\le(1+c)x-c\) follows from \((x-c)(1-x)\ge0\). Using \(\cos(2\theta)=2\cos^2\theta-1\) yields
\[
-r\le\operatorname{Re}m_2
\le 2(1+c)\operatorname{Re}m_1-1-2c
\le 2(1+c)s-1-2c .
\]
Hence \(c\le c_2=(2s+r-1)/(2(1-s))\). For \(0<r\le1/3\), we have \(-1/2<c_2\le s<1\), using
\[
c_2+\tfrac12=\frac{s+s^2}{2(1-s)},\qquad
s-c_2=\frac{1-3s^2}{2(1-s)}.
\]
This gives \(b\ge2\arccos(c_2)\). The stated bound is at most \(4\pi/3<2\pi\), so the bound holds for \(b\ge2\pi\) as well.

At \(b=2\arccos c_2\), choose total edge weight \(p=(1-s)/(1-c_2)\), split as \(p/2\) at each of \(-b/2,b/2\). Place the remaining \(1-p\) at zero. The inequality \(c_2\le s\) gives \(0<p\le1\). This spectrum has \(m_1=(1-p)+pc_2=s\). It saturates the secant bound and its real second amplitude is \(m_2=2(1+c_2)s-1-2c_2=-r\). Therefore it attains both probabilities. For \(r<1/3\), the center carries positive weight. For \(r=1/3\), \(c_2=s\) and \(p=1\), recovering the two equally weighted endpoints.

At this minimum width, equality in the chain of real-part inequalities gives \(m_1=s\) and \(m_2=-r\), and each occupied phase satisfies \(\cos\theta\in\{c_2,1\}\). Within \([-b/2,b/2]\) these conditions restrict the phases to \(0,\pm b/2\). Since \(\sin(b/2)>0\), \(\operatorname{Im}m_1=0\) makes the two edge weights equal. Together the equality conditions specify the centered spectrum, allowing arbitrary splitting of a weight among degenerate eigenstates and omission of unoccupied frequencies.

## Limits and single-hold comparison

As \(r\to0^+\), \(c_2\to-1/2\), \(b_{\min}\to4\pi/3\), and all three weights tend to \(1/3\). More precisely, \(b_{\min}>\pi\) exactly when \(r<3-2\sqrt2\) within the open range here. As \(r\to1^-\), the small two-edge weight tends to zero and \(b_{\min}\to\pi/2\). At \(r=1\), a single frequency gives both probabilities equal to one with \(b=0\).

The minimum for the full hold alone is \(\arccos r\), and for the half hold alone it is \(2\arccos\sqrt r\), with \(b\) still measured using the full hold duration. In each case the unit phasors occupy an arc with angular radius given by \(b\) times the ratio of the measured hold to \(t\). If that radius is below \(\pi/2\), its cosine is a lower bound on the real part and on the modulus of the amplitude. Equal weights at the two edges attain the necessary radius. The half-hold minimum is larger than the full-hold minimum for \(0<r<1\). The joint minimum exceeds both single-hold minima except at \(r=1/3\), where it equals the half-hold minimum.

The observable in this calculation is the return probability to the prepared state. A phase-sensitive measurement can distinguish spectra that give the same two probabilities. In particular, the center-and-edges construction gives second amplitude \(-r\) in the centered frame, while a phase-calibrated exponential amplitude reference gives \(+r\). The required width for that complex amplitude comparison follows a separate criterion. [Phase-calibrated survival amplitude](survival-bandwidth.md)

## Replay

Run **`python3 ch39-half-hold-minimum-band.py`** from this directory. The replay reconstructs the minimizing spectra and their two probabilities at eight values of \(r\), including the transition and values close to both endpoint limits. It evaluates the positive violation of the relevant necessary inequality at \(b=b_{\min}-10^{-4}\) and compares the joint width to the two single-hold widths. For example, at \(r=0.04\) it gives \(b_{\min}\approx3.85673486>\pi\), while the full- and half-hold widths alone are approximately \(1.53078565\) and \(2.73887681\). It also checks the inequalities directly on 800 finite spectra with random nonnegative weights and supported phases.
