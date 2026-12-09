# Minimum band for phase-resolved half-hold survival

The two survival amplitudes at a half hold and a full hold satisfy the exponential relation \(m_2=m_1^2\) only above a sharp band threshold. The threshold depends on the phase of \(m_1\) relative to the center of the spectral interval. Allowing this phase to vary still requires a strictly wider band than matching the two exponential probabilities. [Probability-only half-hold threshold](half-hold-minimum-band.md)

## Fixed phase and minimum band

Let \(t>0\) be the full hold and \(B\) the radius of the occupied angular frequencies about a calibrated center. Write \(h=Bt/2\). At the half hold the phasors \(W_j=e^{-i\delta_jt/2}\) lie on the unit-circle arc with phases in \([-h,h]\), where \(|\delta_j|\le B\). The nonnegative spectral weights \(w_j\) sum to one. The centered survival amplitudes are
\[
m_1=\sum_j w_jW_j,\qquad m_2=\sum_j w_jW_j^2.
\]
For a prescribed \(m_1=z=x+iy\) with \(s=|z|\in(0,1)\), the sharp threshold for \(m_2=z^2\) is
\[
\boxed{\,Bt_{\min}(z)=2\arccos c_*(z),\qquad
c_*(z)=\frac{x-\sqrt{1-y^2}}{2}.\,}
\]
Here \(Bt_{\min}\) denotes the minimum value of the product \(Bt\). A common frequency shift multiplies \(m_1\) and \(m_2\) by the corresponding first and second powers of a unit phasor, respectively. It preserves the relation \(m_2=m_1^2\). The fixed-\(z\) statement uses a phase measured relative to the spectral center.

## Necessary moment bound

For \(0\le h\le\pi\), put \(c=\cos h\). The support condition gives \(\operatorname{Re}W_j\ge c\). The weights \(q_j=(\operatorname{Re}W_j-c)w_j\) are nonnegative and sum to \(q=x-c\ge0\). Since \(|W_j|=1\) and \((\operatorname{Re}W_j)W_j=(1+W_j^2)/2\), the first moment with these new weights is
\[
M=\sum_j q_j W_j=\frac{1+m_2}{2}-cz,\qquad |M|\le q .
\]
For \(m_2=z^2\), let \(D=(1-s^2)/2>0\). Then \(M=qz+D\), since \(xz=(z^2+s^2)/2\). Squaring the bound gives
\[
|qz+D|^2-q^2=D(2cq+D)\le0 .
\]
Thus \(c^2-xc-D/2\ge0\). Its two roots are \((x\pm\sqrt{1-y^2})/2\), and \(\sqrt{1-y^2}>|x|\). The larger root exceeds \(x\), so \(q\ge0\) forces \(c\le c_*(z)\). The bound is also necessary if \(h>\pi\), since \(-1<c_*(z)<0\) and the displayed threshold is below \(2\pi\).

## Attainment and uniqueness

Put \(c=c_*(z)\), \(l=\sqrt{1-y^2}\), and \(v=\sqrt{1-c^2}\). The three phasors and their weights are
\[
\begin{array}{c|c}
W_0=z-2c=l+iy & p=(x-c)/(x-3c)\\[2pt]
W_+=c+iv & (1-p)(1+y/v)/2\\[2pt]
W_-=c-iv & (1-p)(1-y/v)/2 .
\end{array}
\]
All phasors have unit modulus. The interior phasor has real part \(l>c\) and the two edge phasors have real part \(c\). Since \(l>|x|\), \(0<x-c<l-c\) and \(0<p<1\). Also \(|c|=(l-x)/2<l\), so \(v>|y|\) and both edge weights are positive. The weights sum to one.

Their first moment is \(z\). Its real part is \(c+p(l-c)=x\), and the weighted imaginary part is \(py+(1-p)y=y\). Under the modified weights \(q_j\), only \(W_0\) contributes. Its mass is \(p(l-c)=q\), so \(M=qW_0=qz-2cq=qz+D\) by the equality \(-2cq=D\) at \(c=c_*\). The identity for \(M\) then gives \(m_2=z^2\).

At this width, every attaining spectrum has \(M=qW_0\). It satisfies
\[
\sum_j q_j |W_j-W_0|^2=2q-2\operatorname{Re}(\overline W_0 M)=0.
\]
Every occupied interior phasor therefore equals \(W_0\). The only phasors in the arc with real part \(c\) are \(W_\pm\). The modified mass \(q\) fixes \(p\), and the imaginary part of \(z\) fixes the edge imbalance. This determines all three weights, up to splitting a weight among degenerate spectral slots.

## Free phase and probability-only comparison

If only the magnitude \(s\) of \(m_1\) is prescribed and the relation \(m_2=m_1^2\) must hold, maximize \(c_*(z)\) over \(x\in[-s,s]\). In terms of \(x\),
\[
c_*(z)=\frac{x-\sqrt{1-s^2+x^2}}2 ,
\qquad
\frac{d}{dx}c_*(z)=\frac12\left(1-\frac{x}{\sqrt{1-s^2+x^2}}\right)>0 .
\]
The unique maximum occurs at \(x=s\) and \(y=0\). The optimal free-phase width is
\[
Bt_{\min}=2\arccos\!\left(\frac{s-1}{2}\right).
\]
The three slots occupy the center with mass \((1+s)/(3-s)\) and the two edges with mass \((1-s)/(3-s)\) each. In the centered frame they give \(m_1=s\) and \(m_2=s^2\), including the reference with a real positive exponential amplitude.

For the probability-only target \((|m_1|^2,|m_2|^2)=(s^2,s^4)\), write \(c_{\rm prob}\) for the cosine of half the minimum \(Bt\). For \(s^2\ge1/3\) the probability threshold has \(c_{\rm prob}=\sqrt{1+s^2}/2>0>(s-1)/2\). For \(s^2\le1/3\),
\[
c_{\rm prob}-\frac{s-1}{2}
=\frac{s^2}{1-s}>0 .
\]
Thus the phase-resolved minimum is strictly larger throughout \(0<s<1\). At \(s=0.4\), for example, the probability-only width is approximately \(3.208271672\) and the phase-resolved free-phase width is approximately \(3.750977962\). The fixed phase \(z=0.4i\) requires \(4.093660290\).

## Robust mismatch for a general second moment

For any second amplitude from the same band, let \(z=m_1\), \(D=(1-|z|^2)/2\), and \(q=\operatorname{Re} z-c\ge0\). Write
\[
M=qz+D+\frac{m_2-z^2}{2}.
\]
The triangle inequality and \(|M|\le q\) show that
\[
\boxed{\,|m_2-z^2|\ge 2\bigl(|qz+D|-q\bigr).\,}
\]
A positive right side certifies phase mismatch even without knowing the direction of \(m_2-z^2\). For a fixed \(z\) and narrower arc than the threshold, it is strictly positive when \(q\ge0\). When \(q<0\), the proposed \(z\) itself lies outside the necessary first-moment range.

The attaining spectra from the probability-only calculation give explicit probability matches with phase mismatch. In the center-and-edges branch they have \(z=s\) and \(m_2=-s^2\), hence mismatch \(2s^2\). In the two-edge branch, all the modified weights vanish because \(\operatorname{Re}W_j=c\). Then \(q=0\) and \(m_2-z^2=-2D\), giving mismatch \(1-s^2\). Both spectra attain the displayed robust lower bound at their respective probability-optimal widths. For the low branch this follows from \(qz+D\ge0\) and the formula for \(c_{\rm prob}\).

The proof only uses the first two trigonometric moments. Frequency-selective Vandermonde decomposition provides a broader framework for moment constraints on a prescribed arc. [Yang and Xie, Frequency-Selective Vandermonde Decomposition of Toeplitz Matrices with Applications](https://arxiv.org/abs/1605.02431)

## Replay

Run **`python3 ch39-half-hold-phase-band.py`** from this directory. The replay constructs 30 fixed-phase attaining spectra, evaluates the weighted equality condition, and checks the positive mismatch bound at widths \(10^{-4}\) below their thresholds. It compares 1,800 additional phase values against the free-phase optimum, checks six probability matches with nonzero phase mismatch, and verifies the robust bound on 480 randomly weighted finite spectra.
