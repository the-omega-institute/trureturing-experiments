# Oblique marked strain is driven by a gravitational tensor mode

On an expanding anisotropic marked LRS background, an oblique wave vector with both horizontal and distinguished-axis components has an odd transverse sector. Its exact transverse shift constraint contains the independent odd gravitational tensor amplitude. The tensor drives the marked material displacement, even at zero vorticity. The instantaneous planar strain and vorticity in this sector cannot by themselves transport the strain to a nearby fixed epoch by spatial Fourier multipliers. [Research issue #1927](https://github.com/the-omega-institute/trureturing-experiments/issues/1927) · [Horizontal marked transport](https://github.com/the-omega-institute/trureturing-experiments/pull/1926)

## The odd transverse constraint

Use the aligned comoving positive-density LRS solution with \(\bar\gamma_{xx}=\bar\gamma_{yy}=a^2\), \(\bar\gamma_{zz}=b^2\), volume \(v=a^2b\), \(m=M_P^2\), \(c_{13}=0\) and zero background mediator. Let \(H_j=\tfrac12\partial_t\log\bar\gamma_{jj}\). Take \(k=(k_x,0,k_z)\) with \(k_xk_z\ne0\), using Fourier sign \(e^{ik\cdot x}\). The odd sector under the \(y\) reflection contains \(h_{xy},h_{zy}\), contravariant shift \(B=B^y\), the covariant æther and mediator components, and material displacement \(q=\delta Z^y\). The momentum is \(p=\delta\Pi_y\). Write \(k^j=\bar\gamma^{jj}k_j\) and \(\rho^2=k^x k_x+k^z k_z\). Fix the spatial gauge
\[
 k^x h_{xy}+k^z h_{zy}=0 .
\]
The shift and all tensors are in proper-time coordinates. The Fourier gauge removes one spatial diffeomorphism in this odd sector and leaves one transverse trace-free metric position.

Use \(K_{ij}=(\dot\gamma_{ij}-{\cal L}_B\gamma_{ij})/2\) in this sector. The linear mixed components for \(j=x,z\) are
\[
 \delta K^j{}_y
 =\frac{\bar\gamma^{jj}}{2}
       \bigl(\dot h_{jy}-2H_y h_{jy}-ik_j\bar\gamma_{yy}B\bigr).
\]
The connection terms in \(\delta(\nabla_j K^j{}_y)\) vanish because the background curvature is diagonal and \(\delta\Gamma^j_{jy}=\bar\gamma^{jj}\partial_y h_{jj}/2=0\). The trace term in the Einstein kinetic action also has zero \(y\) derivative. Differentiating the spatial gauge in time gives
\[
 \sum_{j=x,z} k^j\dot h_{jy}=2\sum_{j=x,z}H_j k^j h_{jy},\qquad
 W=\sum_{j=x,z}H_j k^j h_{jy}.
\]
Thus the gravitational contribution to the shift equation is \(mv(\bar\gamma_{yy}\rho^2B/2+iW)\). Equivalently the real shift-dependent quadratic kinetic terms before using the gauge are \(mv\bar\gamma_{yy}|\nabla B|_\gamma^2/4\) and the mixed term \(-mv\sum_j\bar\gamma^{jj}\partial_j B(\dot h_{jy}-2H_y h_{jy})/2\).

The æther expansion term has transverse shift flux only as a \(y\) derivative, which vanishes in this sector. With covariant tilt the linear acceleration and exterior terms are shift-free. The background mediator is zero. The quadratic fluid term is \(D_0\mathfrak h\bar\gamma_{yy}(\dot q-B)^2/2\). Therefore the shift variation subtracts \(p=D_0\mathfrak h\bar\gamma_{yy}(\dot q-B)\), and the exact linear equations are
\[
 B=\frac{2p}{mv\bar\gamma_{yy}\rho^2}
      -\frac{2iW}{\bar\gamma_{yy}\rho^2},
 \qquad
 \dot q=B+\frac{p}{D_0\mathfrak h\bar\gamma_{yy}},
 \qquad
 \dot p=0 .
\]
This includes the tensor term even for \(p=0\). In the divergence gauge, \(W=(H_x-H_z)k^x h_{xy}\). For horizontal or vertical propagation the gauge makes this term vanish. [Covariant tilt and marked wave channels](https://github.com/the-omega-institute/trureturing-experiments/tree/7c568d0885a6857bc942c826c4b3f68965918439/experiments/quantum-geometry/marked-horizontal-state)

## Two solutions distinguish the transport

Use the planar strain and vorticity component furnished by the fixed material-volume clock. At \(k_y=0\), the relevant divergence of the \(y\)-row of the strain has no trace correction. The metric term is proportional to \(\sum_j k^j h_{jy}\), which vanishes in the spatial gauge. Therefore the readouts are
\[
 A_z=ik_x\rho^2q,\qquad V_z=-ik_xp/D_0 .
\]
The observed vorticity is conserved. At an epoch with \(H_x\ne H_z\), the nonzero oblique covector allows a transverse metric seed
\(h_{xy}=k^z H,\ h_{zy}=-k^x H\) with \(H\ne0\). It satisfies the divergence gauge and represents the physical odd tensor configuration. The linear constraint solves for the auxiliary shift, and the regular reduced Cauchy problem permits the independent tensor amplitude and \(q=p=0\) at that epoch. These data have \(A_z=V_z=0\) initially and
\[
 \dot A_z=2k_x W/\bar\gamma_{yy}\ne0 .
\]
For this solution \(V_z\) stays zero and \(A_z\) is nonzero at every sufficiently nearby distinct epoch.

Independently, a pure volume-preserving material displacement with \(q\ne0\), \(p=0\) and all geometric variations zero solves the same linear equations. Its strain is nonzero at both epochs. If a Fourier multiplier of \(A_z,V_z\) at the nearby epoch recovered the initial strain for both solutions, the pure displacement would force a nonzero strain coefficient while the tensor seed forces that coefficient to vanish. Thus the two instantaneous readouts cannot transport the oblique strain on the stated interval, even with arbitrary mode-dependent multipliers. The statement concerns this pair of reads and the exact linear anisotropic model. It leaves transport with extra gravitational readouts and longer-time coincidences open. [Two-polarization strain at fixed material volume](https://github.com/the-omega-institute/trureturing-experiments/tree/3b6e2ad1237c38dfe80d504357c077a587172962/experiments/quantum-geometry/clock-normalized-vector-wick)

## Replay

The standard-library replay checks the gauge derivative, both exact shift contributions, and the independent tensor and pure displacement fixtures with rational mode data.

~~~sh
python3 -B ch39-oblique-clock-mixing.py
~~~
