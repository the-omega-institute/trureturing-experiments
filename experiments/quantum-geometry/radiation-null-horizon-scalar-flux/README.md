# Test scalar fields on the positive-area null horizon

The exact homogeneous radiation solution admits a continuous Lorentzian extension in affine null coordinates. A minimally coupled test scalar field with a nonzero longitudinal Fourier frequency has a continuous transmitted branch whose derivative is singular. The equation in divergence form permits weak transmission of this branch, but its squared null derivative has infinite integral.

## Mode equation

On the positive side of the horizon use affine coordinate \(\xi>0\), periodic coordinate \(\phi\), and the two transverse torus coordinates \(y,z\). The explicit geometry is

\[
 g=-\nu^{-1}d\phi\,d\xi+F(\xi)d\phi^2+a(\xi)^2(dy^2+dz^2),
 \qquad a=a_c+d\,\xi^{1/3},\quad
 F=\xi a_c/a
\]

with \(\nu,a_c,d>0\). [Affine null geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/f34c632c6c6c10294cb977d96df10918b6a0cba4/experiments/quantum-geometry/radiation-positive-area-null-extension/README.md)

The inverse metric has \(g^{\phi\phi}=0\), \(g^{\phi\xi}=-2\nu\), \(g^{\xi\xi}=-4\nu^2 F\), and transverse inverse \(a^{-2}\). The volume density is \(a^2/(2\nu)\). For a scalar field of mass \(\mu\ge0\) satisfying \((\Box_g-\mu^2)\Psi=0\), put

\[
 \Psi=e^{ik\phi+i k_\perp\cdot(y,z)}v(\xi)
\]

where \(k,k_\perp\) are allowed torus Fourier frequencies. Multiplication of the divergence equation by the volume density gives

\[
 (a^2 F v')'+\frac{ik}{\nu}a^2v'
 +\frac{ik}{\nu}aa'v+
 \frac{|k_\perp|^2+\mu^2a^2}{4\nu^2}v=0.                 \tag{1}
\]

This equation describes a test field on the supplied metric.

## Frobenius branches and flux

Set \(s=\xi^{1/3}\). Now \(a=a_c+ds\). Equation (1) becomes

\[
 s v_{ss}+
 \left(1+\frac{sd}{a}+\frac{3ik a}{\nu a_c}\right)v_s
 +\left(\frac{3ikd}{\nu a_c}
       +\frac{9s^2(|k_\perp|^2+\mu^2a^2)}
                   {4\nu^2a_ca}\right)v=0.             \tag{2}
\]

The coefficients are analytic after multiplication by s, and the indicial polynomial is \(r(r+3ik/\nu)\). For \(k\ne0\) the two exponents have a noninteger difference. The regular solution has a convergent Taylor series in s and may be normalized to \(v(0)=1\). Its first derivative is determined by the constant coefficient of (2):

\[
 v(s)=1-\frac{3ikd}{a_c(\nu+3ik)}s+O(s^2).
\]

The other branch is \(s^{-3ik/\nu}\) times an analytic function with nonzero constant coefficient. It has no limit at zero. For \(k\ne0\) any continuous solution with nonzero trace is a multiple of the regular branch. Its affine derivative satisfies

\[
 \left|v'(\xi)\right|^2
 \sim \frac{k^2d^2|v(0)|^2}{a_c^2(\nu^2+9k^2)}\xi^{-4/3}.
\]

The affine null field \(\partial_\xi\) has zero metric norm. For the complex scalar, the null energy density along it is proportional to \(|\partial_\xi\Psi|^2\). For real fields obtained by pairing conjugate Fourier modes, integration over the spatial torus gives the same divergence by orthogonality. Its affine integral diverges even with the finite positive transverse area factor. The continuous branch is locally in \(W^{1,p}\) for \(1\le p<3/2\) and fails to be in that space for \(p\ge3/2\) in these coordinates.

If \(k=0\), the indicial root is repeated. The regular solution is analytic in s, with \(v(s)=1+O(s^3)=1+O(\xi)\); its affine derivative is bounded. This follows from (2), since the coefficients of s and \(s^2\) in the Taylor series vanish. The second branch has a logarithmic singularity, as is seen by reduction of order in the equation \((a_ca\xi v')'+U v=0\) with \(U=(|k_\perp|^2+\mu^2a^2)/(4\nu^2)\). The regular branch therefore has finite null flux.

## Conserved symplectic current

For a complex mode, multiplication of (1) by \(\bar v\) and taking the imaginary part gives the conserved real quantity

\[
 \mathcal J=a^2\left[F\operatorname{Im}(\bar v v')
                         +\frac{k}{2\nu}|v|^2\right].
\]

Indeed the imaginary part of the first term is the derivative of \(a^2F\operatorname{Im}(\bar v v')\); the remaining first-order terms contribute exactly the derivative of \(ka^2|v|^2/(2\nu)\). The mass and transverse-frequency term is real.

For \(k\ne0\), write a general solution near the horizon as

\[
 v=A(1+O(s))+B\,\xi^{-ik/\nu}(1+O(s)).
\]
Both analytic factors have been normalized to one at zero. Hence
\(\xi v'=-(ik/\nu)B\xi^{-ik/\nu}+O(s)\) and \(F/\xi\to1\).
The cross terms between the two branches cancel in \(\mathcal J\), giving the exact conserved value

\[
                \mathcal J=\frac{k a_c^2}{2\nu}
                                  (|A|^2-|B|^2).
\]

The continuous branch has \(B=0\). Its current remains finite even though its integrated affine null stress diverges.

For real fields, the densitized normal derivative on a surface of constant \(\xi\) is \(\pi=-2\nu a^2F\partial_\xi\Psi-a^2\partial_\phi\Psi\).
The symplectic pairing of two continuous regular solutions therefore reduces at the horizon to

\[
 \Omega(U,V)=-a_c^2\int
                 (U\partial_\phi V-V\partial_\phi U)\,d\phi\,dy\,dz ,
\]
where \(U,V\) denote their real horizon traces and the overall sign fixes an orientation. On a pair of real longitudinal cosine and sine modes with the same transverse profile, this gives a nonzero area proportional to the nonzero longitudinal frequency. Thus the regular trace space has a nondegenerate symplectic pairing on each nonzero longitudinal mode pair, with a degenerate sector at \(k=0\). For a single real nonzero frequency pair this also selects a compatible pure oscillator complex structure upon requiring invariance under longitudinal translations and fixing the symplectic orientation. This statement concerns the regular trace data and their conserved symplectic form.

## Weak transmission in a specified continuous metric

On \(\xi\le0\) choose \(a=a_c\) and \(F=\xi\). Inverse metric and volume density are continuous and nondegenerate at zero. On the negative side, (1) has analytic coefficients with a regular singular point. Its indicial roots are \(0,-ik/\nu\). For every specified horizon amplitude it admits a regular solution analytic in \(\xi\), including when k=0. Match its amplitude to that of the continuous positive-side solution.

The scalar is continuous and has locally integrable first derivatives. Its normal divergence current, before the common volume prefactor, is \(a^2(-4\nu^2 Fv'-2\nu ikv)\). Both sides have the same limit \(-2\nu ik a_c^2v(0)\), since \(Fv'\to0\) on the positive and negative sides. In the distributional divergence equation integrate separately on the regions \(\xi>\epsilon\) and \(\xi<-\epsilon\), then let \(\epsilon\) decrease to zero. All interior first-derivative terms and mass terms converge in the integral against a compactly supported smooth test function. The two interface terms cancel by the matching current. This proves the linear distributional equation across the explicit extension for each regular Fourier mode.

For nonzero k and nonzero horizon amplitude, this transmitted distributional solution has infinite integrated null stress and lacks local \(H^1\) regularity. The zero-longitudinal-frequency regular mode has finite null stress. A transmission condition that also includes the scalar stress tensor in the Einstein equations would require additional analysis.

## Replay

The standard-library companion checks the immutable geometric source, the indicial and first Taylor coefficients, current matching, the conserved mode current, and flux power estimates.

~~~sh
python3 -B ch39-radiation-null-horizon-scalar-flux.py
~~~
