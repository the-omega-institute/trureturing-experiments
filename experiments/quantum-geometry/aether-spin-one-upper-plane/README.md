# Additional upper-half-plane pole of the transverse matter resummation

With the metric shift retained, the Gaussian transverse resummation has a second pole at large scaled frequency in the logarithmic high-momentum limit. This pole has nonzero wave residue and lies in the physical upper half-plane for sufficiently large \(K\) at fixed small positive scaled coupling. It is a growing solution of the specified resummed equations. [Massless logarithmic response](https://github.com/the-omega-institute/trureturing-experiments/pull/1651) · [Transfer to the massive doublet](https://github.com/the-omega-institute/trureturing-experiments/pull/1654) · [Research issue #1653](https://github.com/the-omega-institute/trureturing-experiments/issues/1653)

## The second root of the limiting pencil

Write \(s=z/K\), \(L=\log(K^2/\mu^2)\), and \(g=\lambda/(K^2L)\). Keep \(\lambda>0\) fixed and small while \(K\to\infty\). For \(c\in\{1/2,\sqrt3/2\}\) let \(U_c=v_cv_c^{\mathsf T}/(1920\pi^2 c^3)\) be the canonical source matrix. Write \(U=\sum_c U_c\), \(V=\sum_c c^2U_c\). The limiting inverse is
\[
 D_\lambda(s)=
 \begin{pmatrix}1/2-s^2&0\\0&-1/2\end{pmatrix}
 -\lambda(V-s^2U).
\]
Here \(U\succ0\), since the two canonical source vectors have distinct wave components and the same nonzero shift component. Also \(U_{Ab}<0\), since each wave component is positive and each shift component is \(-1\).

Set \(t=\lambda s^2\). Although the wave entry is large, \(A_*=\lambda(D_\lambda)_{AA}=-t+\lambda(1/2+tU_{AA})-\lambda^2V_{AA}\) is finite. Near \(t_0=1/(2U_{bb})\) it stays nonzero for small \(\lambda\). Eliminate the wave entry there. The shift Schur complement
\[
 S_b=(D_\lambda)_{bb}
      -\lambda(D_\lambda)_{bA}(D_\lambda)_{Ab}/A_*
\]
reduces at \(\lambda=0\) to \(-1/2+tU_{bb}\), whose derivative in \(t\) is positive. It has a simple real root \(t_+(\lambda)=t_0+O(\lambda)\). The positive scaled frequency \(s_+(\lambda)=\sqrt{t_+(\lambda)/\lambda}\) is above both principal matter speeds for small \(\lambda\).

At this root the real constrained vector has \(u_b=1\) and \(u_A=-(D_\lambda)_{Ab}/(D_\lambda)_{AA}=\lambda U_{Ab}+O(\lambda^2)\ne0\). With \(P_A=e_Ae_A^{\mathsf T}\),
\[
 R_+=u^{\mathsf T}(P_A-\lambda U)u
     =-\lambda U_{bb}+O(\lambda^2)<0,\qquad
 \partial_s S_b=u^{\mathsf T}D_\lambda'(s_+)u=-2s_+ R_+>0 .
\]
The wave projection of the inverse has singular part \(u_A^2/S_b\), so its residue at the limiting root is nonzero. This derivative sign controls the stability test.

## Absorption on the physical sheet

At fixed \(\lambda\) use a complex disk around \(s_+(\lambda)\) with real part above both speeds. For the massless model the physical upper response there has the analytic continuation of the two logarithms, each with imaginary part \(-\pi\) on its upper rim. The normalized inverse equals \(D_\lambda-\lambda C_{\rm out}/L+o(L^{-1})\), and
\[
 \operatorname{Im}C_{\rm out}(s_+)
   =\pi\sum_c(s_+^2-c^2)U_c\succ0 .
\]
The real reciprocal local terms contribute real matrix elements on the frequency axis. The massive transfer to this disk uses the same Euclidean anchor estimates. The scaled limiting shell of a pair with speeds \(c_a,c_b\) is \(y=(s-c_a x)/c_b\), with
\[
 \frac{s-c_b}{c_a+c_b}\le x\le\frac{s+c_b}{c_a+c_b}.
\]
Both radii stay positive, the sum triangle inequality is slack, and the two difference endpoints are crossed transversely. Thus all three channels admit the analytic coarea convergence on a smaller disk. This extends the reference comparison to this fixed frequency, with constants allowed to depend on \(\lambda\).

The simple-root perturbation of the shift Schur complement now gives
\[
 \operatorname{Im}s_K=
 \frac{\lambda\,u^{\mathsf T}\operatorname{Im}C_{\rm out}(s_+)u}
 {L\,\partial_s S_b(s_+)}+o(L^{-1})>0.
\]
The local analytic logarithms agree with the physical response in the upper half of the disk. The shifted root lies in that half, so it is an upper-half-plane pole on the physical sheet. Its wave component stays nonzero by continuity. A time dependence \(e^{-izt}\) for \(z=Ks_K\) grows at fixed large \(K\). In the sequential limit of small \(\lambda\) after the large-\(K\) coefficient is taken, the coefficient of \(L^{-1}\) in \(\operatorname{Im}s_K/s_+\) tends to \(\pi/2\). That follows from \(s_+^2\lambda U_{bb}\to1/2\), \(u\to e_b\) and the expression for \(R_+\).

This calculation diagnoses the Gaussian resummation at the large root. The leading logarithmic correction is comparable to the free shift term there. Full nonlinear and higher-loop stability remains open. [Related linear-response stability tests in semiclassical gravity](https://doi.org/10.1103/PhysRevD.67.024026)

The replay solves the full two-by-two massless logarithmic inverse in the reference contact choice. It obtains the larger real limiting frequency, its wave residue, and the growing imaginary correction as the logarithm increases.

~~~sh
python3 ch39-aether-spin-one-upper-plane.py
~~~
