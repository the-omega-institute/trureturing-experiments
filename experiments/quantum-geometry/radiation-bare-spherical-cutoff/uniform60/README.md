# Uniform 60-point enclosure for the centered affine winding

At \(R=64\), \(p_0=1\), \(\zeta=3/2\) and winding \(N=7\), the exact uniform rule samples \(\theta_j=2\pi j/60\) with weights \(1/60\) for \(0\le j<60\). Its worst-case centered first-harmonic loss is enclosed by **[0.395511737709, 0.409267708890]** over both caps. For the strict cap alone the enclosure is **[0.395511737709, 0.409267661314]**. The decimals are outward and the squared endpoints in [enclosure.json](enclosure.json) are integer ratios with denominator \(2^{150}\).

The loss is the distance from \(\mathbf 1_{1\in J}c_1(1)\) for the prescribed common-affine oscillator. The derivative follows preparation, ray and moving event, with \(R,\zeta\), and integer membership fixed. \(J\) is any selection of complete signed rows 1 and 2. Every signed mode of row \(h\ge3\) can be selected independently. The sample angles and demodulation use exact phases. [Accepted oscillator and target](https://github.com/the-omega-institute/trureturing-experiments/blob/e6ed9921b41de2612993a698472369b31d29c9dd/experiments/quantum-geometry/radiation-bare-spherical-cutoff/oblique-first-harmonic-rate.md) · [Accepted sampled winding](https://github.com/the-omega-institute/trureturing-experiments/blob/bb2a5b1c560dd0c52c37bd0be4d4eb5b16be623e/experiments/quantum-geometry/radiation-bare-spherical-cutoff/oblique-sampled-winding.md)

## Finite support and outward bounds

For \(h=|n_1|\) and \(s=n_2^2+n_3^2\), let \(a_{h,s}\) be the demodulated sample mean of \(64^{-3}\partial_p E^c_{h,s}\). Write \(\mu_s=2\#\{(m,k)\in\mathbb Z^2:m^2+k^2=s\}\). The generators are the per-cap row sums \(b_1=\sum_s\mu_s a_{1,s}-c_1(1)\) and \(b_2=\sum_s\mu_s a_{2,s}\), and the individual high-pair generators \(b_{h,s}=\mu_s a_{h,s}\). For a unit complex direction \(v\), the maximum projection is \(\sum_g[\operatorname{Re}(\overline v b_g)]_+\). Taking every copy of a high pair or zero copies attains its individual support. Partial choices, including a single longitudinal sign, lie on the same segment. The exact loss is the maximum vertex norm of the Minkowski sum of the segments \([0,b_g]\).

The inclusive cap has 51,767 pairs and the signed row counts are 25,698, 25,682 and 1,033,684 for rows 1, 2 and the high band. In a sum of three squares divisible by 4 all coordinates are even. Six divisions reduce the equality shell to the unit vectors, so the only added modes with \(h\ge1\) are \((\pm64,0,0)\). Every strict-cap membership belongs to the inclusive family.

The verifier intersects two per-pair enclosures coordinatewise on the \(2^{-75}\) lattice before applying multiplicities. The second integration tightens 23,303 boxes. For each generator rectangle \(B_g\), the outer polygon is \(\operatorname{conv}(\{0\}\cup B_g)\). Merging the polygons' edges by integer determinants gives the maximum squared vertex norm of their sum. For a lower bound, two directions from the midpoint and outer polygons give feasible supports by selecting generators with positive minimum corner projection. The larger squared distance from the origin to the selected support rectangle gives the bound. The witness uses complete row 1 and 23,650 high pairs in the strict cap.

The frozen reference comes from a separate point solve with a late longitudinal Bessel transfer. The verifier rounds its binary64 pair values down to the \(2^{-75}\) lattice before applying multiplicities and uses the directed target midpoint. The maximum centered norm of this fixed dyadic reference over legal memberships is in **[0.402109248779, 0.402109248780]**. For each generator, translate its rectangle by the negative of the corresponding frozen value, then sum the hulls of zero and the translated rectangles. The farthest vertex bounds the complex residual by **0.014255382018** for every fixed legal membership under either cap. Subtracting the bounds on the two worst-case losses gives **[-0.006597511071, 0.007158460111]** for the exact maximum minus the reference maximum.

## Oscillator and moving readout

Let \(\ell=p/64\), \(\nu=1-3\ell/2\), \(m=\sqrt{1+3\nu^2}\), \(z_1=(m-1)/(m+1)\), \(z=z_1e^{2T/3}\), and set
\[
Q=\nu^2\left(\frac{1-z_1}{1-z}\right)^4e^{2\ell T},\qquad
B=Qe^{(2-3\ell)T},\qquad W=h^2Q+sB.
\]
The state solves \(u_{TT}=-Wu\), initialized at \(T=0\) by \((1,-i\omega)/\sqrt{2\omega}\), with \(\omega=\nu\sqrt{h^2+s}\). A scaled tangent \(y=u_p/d_p\) at fixed clock satisfies \(y_{TT}=-Wy-W_pu/d_p\). The two solvers use \(d_p=32\) and \(16\). At the affine event \(T_a\) let \(b=v_R^\ell\), \(z_H=bh/64\), and \(A=|u_T|^2+h^2Q|u|^2\). The readout is
\[
64^{-3}\partial_p E^c
=64^{-3}\left[
\frac{\pi}{\ell}
\left(2\operatorname{Re}(\overline{u_T}u_{Tp}+h^2Q\overline u u_p)
+h^2(Q_p+T_{a,p}Q_T)|u|^2
-2T_{a,p}sB\operatorname{Re}(\overline u u_T)-A/p\right)
-z_H F'(z_H)\partial_p\log b
\right].
\]
Here \(z_H F'(z_H)=(\pi z_H)^2(J_0(z_H)^2+Y_0(z_H)^2)/2\). The mixed term comes from \(u_{TT}=-Wu\) and the motion in the longitudinal state term. The target is the accepted gamma coefficient at \(p_0=1\), with \(a=4/9\).

Both integrators propagate errors backward using the energy \(e^2=|u_T|^2+W|u|^2\), whose homogeneous derivative is \(W_T|u|^2\ge0\). The tangent error from prior state error is bounded by the integral of \(|W_p|/(d_p\sqrt W)\) times that prior error. Each solver adds local Taylor truncation, coefficient and rounding errors, then encloses displacement from the last integration clock to the exact event.

### Directed MPFR setup and degree-24 solve

The pinned phase checker supplies rational brackets for the inverse charges. For the exact affine root \(v_R\), the clock code uses \(s_c=\log x_c<-350\) and \(|s_{c,p}|<1000\), checked on those brackets. On \(0<v\le2\), \(m(x_cv)-1<2\cdot10^{-99}\) and its charge derivative is bounded by \(2\cdot10^{-96}\). Substitution into the exact density and its derivative gives a difference from \(v^{1-\ell}(1+v^{2\nu})^{-1/2}\) bounded by \(10^{-92}v^{1-\ell}(1+|\log v|)\). This follows by differentiating the logarithms of the positive geometric factors and using first and second derivative bounds of one for \(\log\sqrt{1+e^{2u}}\). The primitive, root tangent and the conversion \(T_a=s_c+\log v_R+3\log((1-z_a)/(1-z_1))\) include \(10^{-80}\) pads for these corrections.

For \(X=v^{2\nu}\), \(Y=X/(1+X)\), and \(\gamma=(2-\ell)/(2\nu)\), Pfaff's transformation gives the limiting primitive as
\[
\frac{v^{2-\ell}}{(2-\ell)\sqrt{1+X}}
\sum_{k\ge0}\frac{(1/2)_k}{(\gamma+1)_k}Y^k .
\]
The checked bounds \(Y<0.81\), \(|Y_p/Y|<1\), and \(|\gamma_p|<1\) give tail summands at most \(0.81^k\) and \(2k\,0.81^k\). Beyond degree 160 their sums fit in \(2\cdot10^{-14}\) and \(5\cdot10^{-12}\). Signed primitive comparisons and implicit differentiation enclose \(v_R\) and its tangent.

On \(T=t+d\tau\), the recurrence divides convolutions of the coefficient jets of \(d^2W,d^2W_p/32\) by \((k+1)(k+2)\). For a disk \(|\tau|\le\rho\) the code bounds the two exponential numerators at the positive radial displacement and the denominator by \(1-|z|\). If \(M\) bounds \(|d^2W|+|d^2W_p/32|\), take \(K\ge\max(1,\sqrt M)\). After dividing the scaled velocity components by \(K\), the first-order matrix has norm at most \(K\). Cauchy's estimate bounds the value and scaled-velocity tails per unit of starting norm by \(Ke^{\rho K}\rho^{-24}/(1-\rho^{-1})\).

For roundoff, the absolute coefficient bounds \(A_i\) and coefficient deviations \(D_i\) enclose the two frequency channels and their tangents. With \(\epsilon=2^{-42}\), the local magnitude recurrence multiplies \(\sum_i A_i M_{k-i}\) by \(1+\epsilon\) before dividing by \((k+1)(k+2)\). The discrepancy recurrence uses \(\sum_i[A_i E_{k-i}+(D_i+\epsilon A_i)M_{k-i}]\) with the same denominator. The slack covers the initial scaled velocity, frequency sums, convolutions, Taylor factors and final sums and divisions, with fewer than 128 binary64 operations in each local expression. The endpoint allowance multiplies the maximum of the value and scaled-velocity errors by \(\sqrt{W(t)}+|d|^{-1}\). The real-step coupling uses \(\max(|Q_p/Q|,|B_p/B|)\le 2+|T|/32\). The integrator stops on a \(2^{-36}\) grid just above the event and uses the same energy estimate for the remaining displacement.

The Hankel derivative uses winding-independent Bessel series through term 14, with \(10^{-25}\) tail bounds for both \(J_0\) and the harmonic correction at \(0<z_H<1.1\). The target uses the Euler product for \(\log\Gamma(1-ia)\) through \(n=16384\), summing the real quadratic term using \(\sum k^{-2}=\pi^2/6\). The remaining real and imaginary tails are in \([0,a^4/(12n^3)]\) and \([-a^3/(6n^2),0]\). Sine and cosine use directed MPFR at the interval midpoint, padded by the interval radius through the unit Lipschitz bound.

### Arb setup and degree-23 solve

Arb independently brackets charges and the affine event at 128 bits. For the integral to \(v_0\), substitute \(v=v_0e^{-t}\) and integrate to \(t=64\), using Arb's analytic branch checks. For \(v_0\in[1,3]\) the tail integrands for the primitive and its charge derivative are bounded by \(9e^{-1.9t}\) and \(900(1+t)e^{-1.9t}\). Differentiating the density gives these bounds using \(3\nu^2e^{2s_c/3}<10^{-85}\) and a logarithmic charge derivative of magnitude less than 1000, checked on the fixture. The integrated tails fit inside \(10^{-47}\). Signed comparisons bracket the root and \(v_{R,p}=(\zeta G_p(1)-G_p(v_R))/g(v_R)\). The solver checks compatibility with the directed charge brackets and gamma target.

On each step use \(\omega=\sqrt{W(t)}\) and disk radius \(\rho=\max(6|d|,0.001)\) in clock units. The ratio \(D\) of the disk bound on \(W\) to real \(W(t)\) is bounded at the endpoints of \(0\le s/h^2\le4095\) because the quotient is fractional linear. Let \(P\) bound the logarithmic charge factors for \(Q,B\) on that disk. In components \((\omega u,u_T,\omega y,y_T)\), the disk matrix norm is at most \(K=\max(1,D(1+P/16))64\sqrt Q\). The position and velocity degrees are 23 and 22. Cauchy's estimate gives a local component tail at most \(M e^{\rho K}(|d|/\rho)^{23}/(1-|d|/\rho)\) for initial component norm \(M\). The code uses four times this bound in the error energy and a real-step coupling bound \(|d|P(64\sqrt Q)/16\).

For the binary64 recurrence, the input audit checks \(b_d=d^2W\le0.361\), the sum of coefficient magnitudes at most \(\min(1,2b_d)\), the sum of radii at most \(8\epsilon b_d\), and \(|d|\ge 2^{-45}\) with \(\epsilon=2^{-53}\). Positive sums and the two endpoint ratios give these checks for every mode in each step. Let \(A_0\) bound the sum of starting position and scaled velocity component maxima. Then \(\omega A_0\le1.601M\), and the sum \(S\) of the computed coefficient maxima is at most \(3A_0\) by the Taylor recurrence and its denominator of at least two. Frequency combination errors total at most \(16\epsilon b_d\). The dot products and factors have a roundoff budget of \(192\epsilon b_d S\), covering dependency length below 64 in the dot products and at most three factor operations. The coefficient discrepancy sum obeys \(E\le\epsilon A_0+E/2+192\epsilon b_d S\), hence \(E\le420\epsilon A_0\). The endpoint position sum costs at most \((420+3\cdot24)\epsilon A_0\), under \(800\epsilon M\) in energy units. The velocity error is bounded by
\[
\frac{2b_d E+192\epsilon b_d S}{|d|}
+24\epsilon\left(\frac{6.001 b_d A_0}{|d|}+|u_T|\right)
<1600\epsilon M
\]
using \(b_d A_0/|d|\le0.963M\). Adding the real and imaginary errors costs at most \(4800\epsilon M\), below the \(2^{-38}M\) allowance. The arithmetic uses outward positive radius calculations and a \(2^{-970}\) pad for underflow. For the final shift \(|\Delta T|<4\cdot10^{-14}\), the unweighted system norm is at most 100. A bound of \(200|\Delta T|\) times the enlarged state norm encloses the change. Energy-to-position conversion uses \(0.999h\sqrt{Q(T_a)}\), with \(|(\log Q)_T|<2\) in that displacement interval.

## Replay

From this directory, pass a fresh output path with an existing parent. An optional second argument points to the byte-identical upstream checker when replaying from a detached copy of this directory.

    OMP_NUM_THREADS=18 bash replay.sh /tmp/uniform60-replay

The recorded replay used x86-64 GNU/Linux, IEEE binary64 round-to-nearest with gradual underflow, GCC/G++ 12.2.0, libgomp 12.2.0, Python 3.11.2, python-flint 0.8.0 with FLINT 3.3.1, and MPFR 4.2.0 (soname libmpfr.so.6) for the C++ programs. The C/C++ builds disable floating-point contraction. The Python phase runner checks SHA-256 f7b80370a36a0f70441d3e5e3873a598f9f1ac700f4b949622a8826bc23b2184 before importing the upstream checker functions. The model, sampled specification and checker are byte-identical at the lab main revision 752efa31f405fae9533c954a0c769c3ba5f80d94. [Pinned phase-inversion checker](https://github.com/the-omega-institute/trureturing-experiments/blob/bb2a5b1c560dd0c52c37bd0be4d4eb5b16be623e/experiments/quantum-geometry/radiation-bare-spherical-cutoff/oblique-sampled-winding-check.py) · [Lab main snapshot](https://github.com/the-omega-institute/trureturing-experiments/commit/752efa31f405fae9533c954a0c769c3ba5f80d94)

The output directory needs about 650 MB for generated coefficients and arithmetic tables. Replay regenerates the charge and target enclosures, both ODE box tables, and the two pieces of the frozen reference. It recomputes the exact support and residual and compares the compact JSON against the checked-in result.
