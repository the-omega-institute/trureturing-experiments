# Weak metric lensing of the retuned material references

Light following the metric sees the time and spatial potentials together. For the static retuned reference response, their optical sum has a screened oscillatory kernel. The signed bending approaches the Einstein weak-field value with the measured Newton coefficient for small impact parameter. The same kernel gives outward bending on large-impact-parameter intervals at finite reference weight. [Static constrained response](https://github.com/the-omega-institute/trureturing-experiments/pull/1626) · [Research issue #1627](https://github.com/the-omega-institute/trureturing-experiments/issues/1627)

## Optical metric and exact bending

In the static gauge the metric is $-(1+2n)dt^2+(1+2\zeta)d\mathbf x^2$ at first order. Its optical index is $1+\zeta-n$. Variation of optical travel time on the unperturbed straight null line gives the transverse deflection $-\int\nabla_\perp(n-\zeta)\,dz$. This fixes the signed angle as positive when it points radially outward from the lens. [Time and space potentials in weak-field lensing](https://arxiv.org/abs/2003.03277)

For $m=M_P^2$, $\beta=\eta/m$ and $y=k^2/\beta$, the static result gives the optical multiplier $(1-4y)/[\eta(2y^2-y+1)]$. Its two conjugate pole terms have equal real coefficients. With $\mu=p-iq$ as in the static calculation, the point-source optical potential is
$$
 (n-\zeta)(r)=-\frac{M}{2\pi m r}\operatorname{Re}(e^{-\mu r}).
$$
The optical Fourier response changes sign at $y=1/4$, while the lapse response changes sign at $y=1/2$.

At impact parameter $b>0$, put $r=\sqrt{b^2+z^2}$ along the straight path and substitute $z=b\sinh t$. The line integral of $e^{-\mu r}/r$ is $2K_0(\mu b)$. Differentiating in $b$ gives
$$
 \alpha(b)=-\frac{M}{\pi m}\operatorname{Re}\bigl[\mu K_1(\mu b)\bigr] .
$$
The integral converges because $p>0$. The point source and the straight path are the first-order test, with the ray kept away from the source. [Modified Bessel integral](https://dlmf.nist.gov/10.32.E9) · [Derivative recurrence](https://dlmf.nist.gov/10.29)

## Small and large impact parameters

For $|\mu b|\to0$ on this complex ray, $(\mu b)K_1(\mu b)\to1$. Thus the leading angle is inward, $-M/(\pi m b)=-4G_NM/b$ with $G_N=1/(4\pi m)$. The same expression is the weak-reference limit at fixed positive $b$. It is the leading bending coefficient in the linear regime. [Small-argument limit](https://dlmf.nist.gov/10.30)

At fixed positive $\eta$ and large $b$, the decaying Bessel asymptotic gives
$$
 \alpha(b)=-\frac{M}{\pi m}\sqrt{\frac{\pi|\mu|}{2b}}e^{-pb}
 \left[\cos\bigl(qb+\tfrac12\arg\mu\bigr)+O(b^{-1})\right].
$$
Since $q>0$, sampling where the displayed phase is an integer multiple of $\pi$ gives both inward and outward deflections for arbitrarily large $b$. The magnitude decays exponentially. For a spherical source and rays staying outside its support, the complex coefficient $M$ in the formula is replaced by its complex Yukawa moment from the static calculation. A nonzero moment changes the phase and amplitude while keeping both signs in the asymptotic sequence. [Large-argument expansion](https://dlmf.nist.gov/10.40.E2)

The replay computes the modified Bessel projection by its integral and compares it against the line integral of the optical gradient. It checks the small-impact coefficient and alternating signs at four large-impact samples for $m=\eta=M=1$.

~~~sh
python3 ch39-aether-static-lensing.py
~~~
