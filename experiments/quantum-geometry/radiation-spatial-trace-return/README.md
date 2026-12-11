# A spatial radiation pulse cannot return the vacuum stress on a later time interval

Use the flat radiation metric \(g_0=(At)^2(-dt^2+dx^2)\), with \(A>0\), and the massless minimally coupled scalar in the incoming conformal vacuum. Fix the stress renormalization. Let \(u\in C_c^\infty((0,\infty)\times\mathbb R^3)\) be real, take \(a_\lambda=At(1+\lambda u)\), and write \(V=t^{-1}(\partial_t^2-\Delta)(tu)\). Choose \(0<a<b\) with the time support of \(u\) strictly inside \((a,b)\). If the first variation of either the renormalized stress trace or the comoving energy density vanishes at every spatial point throughout a nonempty open time interval in \((b,\infty)\), then \(u=0\). The condition uses all space on the late interval. [Spatial Wick response](https://github.com/the-omega-institute/trureturing-experiments/blob/e652d76e7ae783eb45db4a7e7ca7ca4c3b5db351/experiments/quantum-geometry/radiation-spatial-conformal-wick/README.md) · [Off-pulse stress formula](https://github.com/the-omega-institute/trureturing-experiments/blob/4d84d8b5de4e728574f04f97b228f5ef14745f0b/experiments/quantum-geometry/radiation-off-pulse-stress/README.md)

## The late trace gives a free mode equation

Let \(F\) denote the first derivative of \(a_\lambda^2\langle\phi^2\rangle_{\rm ren}\). For \(t>b\) its spatial Fourier transform is
\[
 \widehat F(t,k)=\frac{\mathfrak h}{2}
   \int_a^b \frac{\cos(|k|(t-s))}{t-s}\widehat V(s,k)\,ds,
 \qquad \mathfrak h=\frac{\hbar}{4\pi^2}>0 .
\]
This follows from the spherical mean representation and the multiplier \(\cos(|k|r)\) of the operator \(\partial_r(rM_r)\). All contact terms vanish after the support of \(u\). At each fixed late time the Wick response is smooth and spatially compact by its retarded spherical mean formula. Its derivatives are also spatially compact on every compact late-time strip. The trace there is \(-\frac12\Box_{g_0}(F/(At)^2)\). Since
\[
 \Box_{g_0}=-(At)^{-2}(\partial_t^2+2t^{-1}\partial_t-\Delta),
\]
its vanishing implies
\[
 (\partial_t^2+|k|^2)\!\left(\frac{\widehat F(t,k)}t\right)=0
\]
on the observation interval. The radial time identity used here is \((\partial_t^2+2t^{-1}\partial_t)(B/t)=B''/t\). For each real \(k\) the Fourier integral is real analytic in \(t\) on \((b,\infty)\), so the same differential equation holds throughout that half-line.

The integral bound for real \(t>b\) gives \(|\widehat F(t,k)|\le \mathfrak h\|\widehat V(\cdot,k)\|_{L^1(a,b)}/(2(t-b))\). Thus \(\widehat F(t,k)/t\to0\) at infinity. At \(k=0\) the free mode is affine, so it vanishes. At \(k\ne0\) the mode is periodic with period \(2\pi/|k|\), so it too vanishes. This argument also applies to complex Fourier coefficients.

## The late comoving energy gives a first-order mode equation

For the physical Wick variation \(f=F/(At)^2\), the off-pulse comoving energy variation is
\[
 \delta\rho=-\frac{1}{6(At)^2}
             \left[3t^{-2}f+3t^{-1}f_t-\Delta f\right].
\]
At each real spatial frequency \(k\), substituting \(B(t)=\widehat F(t,k)/t\) cancels the two undifferentiated inverse-square terms. Therefore zero energy variation on the interval gives \(B'(t)+|k|^2 t B(t)/3=0\). Its solution has \(\widehat F(t,k)=c_k t e^{-|k|^2t^2/6}\) there, for a complex constant \(c_k\). This includes \(k=0\). The expression supplies an entire extension in \(t\). The next step recovers the source from the existence of this extension, which is the same property obtained from the trace.

## Recovering the time-supported potential

For each real \(k\) define
\[
 \Phi_k(z)=\int_a^b \frac{\cos(|k|(z-s))}{z-s}\widehat V(s,k)\,ds .
\]
The integral is holomorphic on \(\mathbb C\setminus[a,b]\), by boundedness of the integrand and its derivatives on compact subsets of the domain. The complement of the segment is connected. In the trace case its late real values are zero. In the comoving-energy case they agree on the observation interval with \(2c_k z e^{-|k|^2 z^2/6}/\mathfrak h\). By the identity theorem, in either case \(\Phi_k\) agrees on \(\mathbb C\setminus[a,b]\) with an entire function. Its upper and lower boundary values must coincide. Subtract the entire part formed with \((\cos(|k|(z-s))-1)/(z-s)\). This part has a removable singularity at \(z=s\), and its integral is entire by compact time support. The difference of the upper and lower boundary values of the remaining Cauchy integral, at \(q\in(a,b)\), is
\[
 \lim_{\epsilon\downarrow0}
 \int_a^b \frac{-2i\epsilon}{(q-s)^2+\epsilon^2}\widehat V(s,k)\,ds
 =-2\pi i\,\widehat V(q,k).
\]
Indeed \(\epsilon/(\pi[(q-s)^2+\epsilon^2])\) has integral one on the real line and concentrates at \(q\), and the compact density extended by zero is continuous. This proves the jump for the smooth data used here. The entire part has zero jump, so \(\widehat V=0\) for all real \(k\) and every \(q\). Fourier injectivity gives \(V=0\). Then \(tu\) solves the free wave equation with zero incoming Cauchy data, which forces \(u=0\).

A common local variation of curvature counterterms vanishes on the late interval because the pulse and all its derivatives vanish there. The obstruction applies at first order in amplitude for the incoming conformal vacuum.

## Replay

The standard-library script checks the two mode equations and the complex jump normalization with compact sample data. Supply the pinned Wick and stress READMEs in that order if the neighboring copies have changed.

`python3 ch39-radiation-spatial-trace-return.py wick.md stress.md`
