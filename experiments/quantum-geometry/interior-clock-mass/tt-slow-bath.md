# A timing and visibility budget for a shared material environment

A pulse with 64 carrier cycles at 18.74 kHz lasts 3.415155 ms. Put two path qubits 2,546.075 m apart and use the three-component quadrupole drives of the [trace-scalar discriminator](https://github.com/the-omega-institute/trureturing-experiments/pull/1428). At a specified maximum material propagation speed of 6,000 m/s, travel between the two sites takes 424.346 ms. During the shorter drive interval the ideal Einstein model predicts $W=\langle X_AX_B\rangle+\langle Y_AZ_B\rangle=1.270336$. Material path records can reduce that number. If each material-only single-site visibility is calibrated to 0.90, even their worst allowed correlation gives $W\ge1.060694$. Every separable state obeys $W\le1$.

## What strict locality of a path record implies

Suppose each source bit controls local material interactions that preserve its two path projectors throughout the recording interval. Include the local apparatus and thermal environment in the unitary dilation. Let their branch unitaries be $U_A^a,U_B^b$ for $a,b=0,1$. Require the full interaction regions at A and B to be mutually outside the material causal cone, so every A operator here commutes with every B operator and its adjoint. The joint branch operation then factors as $U_A^a U_B^b$. This premise concerns the complete support of the operations, including cessation of coupling to the stored qubits before any material record can return or travel across.

The relative operators $V_j=(U_j^0)^\dagger U_j^1$ are commuting unitaries with a joint spectral measure. Their moments in the initial material density operator are therefore the moments of two ordinary correlated unit phases. In particular the reduced path channel is an average of products of local diagonal phase gates. The argument allows entanglement or classical correlation already present in the material and arbitrary nonlinear local branch dynamics. It assumes initial independence from the two prepared path qubits. A material-only realization of this type acting on the product input always gives a separable output. Independent gravitational and material environments with factorized branch operations give the same local random phases applied to the gravitational output. Dependence of the material dynamics on the gravitational environment would require a joint model. [Related no-go results for simple-generated interactions](https://arxiv.org/abs/1803.11214)

A strict signal-speed bound is an assumption about the specified material channel. A velocity measured on one acoustic mode alone does not establish such a bound for a complete apparatus. Electromagnetic coupling, preprogrammed nonlocal gates and later intersite coupling to the qubits require separate controls. For spatially extended sources use the minimum distance between interaction regions and include the full coupling time. Single-site material visibilities below refer to the same joint bath state and controls, after removal of calibrated local phases.

## A drive that ends before the material front

Set $\omega_0D/c=1$, $\omega_0T=128\pi$, $s=t/T$, and take $f(s)=[4s(1-s)]^8\cos[\omega_0T(s-1/2)]$ for $0\le s\le1$, zero outside. Site A drives the normalized axial, shear and transverse components $(\sqrt3,\sqrt3,\sqrt5)f/\sqrt{11}$. At site B the products of its three Fourier coefficients with those at A are proportional to $(-3,-3,6-y^2)$, $y=\omega D/c$. The derivative in the third component preserves the time support. The source and its derivative-filtered drive have finite emitted numbers even with the $\omega^5$ weight. The retarded phase and radiation cross covariance of the matched massless trace-scalar vanish for every frequency by the angular identity in the trace-scalar experiment.

With $N_A=0.2$ the tensor spectrum gives $N_B=0.199916159$, mixed phase $\Phi=-1.044052400$, and real tag covariance $a=-0.030663799$. For a check in real time, put $\ell=D/(cT)$ and $I_f=\int_0^\infty x^5|F(x)|^2 dx$, $x=\omega T$. The numerical spectral phase divided by $N_A$ agrees with
$$\frac{5\pi}{44I_f}\int_\ell^1 f(s)
\left[2\ell f^{(6)}+4f^{(5)}+18f^{(4)}/\ell+
42f^{(3)}/\ell^2+42f''/\ell^3\right](s-\ell)\,ds.$$
The [replay](tt_slow_bath.py) compares two quadrature orders. The envelope transform is $2^8 8!\,j_8(x/2)/(x/2)^8$. For the spectral tail $y>2$, the finite spherical Hankel expansion bounds each carrier lobe by a constant times $(4/(\omega_0 T y))^9$. The code includes the derivative-filtered number weight and the tensor transfer in a common absolute tail bound below $6.8\times10^{-25}$, for a dimensionless single-site number integral of $0.000847653$ before normalization.

## Sharp effect of arbitrary correlations

Use local analysis frames that remove $\Phi(n_A+n_B)/2$ by a phase calibrated independently of the witness data. The tensor state then has
$$C=\langle XX\rangle=e^{-(N_A+N_B)/2}\cosh a,\quad
D_y=\langle YY\rangle=e^{-(N_A+N_B)/2}\sinh a,\quad
Y=\langle YZ\rangle=-e^{-N_A/2}\sin(\Phi/2).$$
Its $XY,YX,XZ$ correlations vanish, and $C\ge d=|D_y|$. Assume the material phase gates have equal first-moment magnitudes $\lambda$ with both means rephased to be real and nonnegative. The $YZ$ term is then $Y\lambda$. The least possible $XX$ term for arbitrary joint laws of those phases is
$$F(\lambda)=
\begin{cases}
2\sqrt{C^2-d^2}\,\lambda-C,& \lambda\le\sqrt{(C-d)/(C+d)},\\
(C+d)\lambda^2-d,& \lambda\ge\sqrt{(C-d)/(C+d)} .
\end{cases}$$
For this state $C>d$. For any pair of phase realizations let their cosines be $x=\cos\alpha,y=\cos\beta$ with $\alpha,\beta\in[0,\pi]$. The unfavorable choice of sine signs gives $Cxy-d\sin\alpha\sin\beta$. With $u=\cos[(\alpha+\beta)/2]$, $v=\cos[(\alpha-\beta)/2]$, the mean $m=(x+y)/2=uv$ and $|u|\le v\le1$. The expression becomes $(C+d)u^2+(C-d)v^2-C$. Minimizing at fixed $m$ gives the displayed formula at $|m|$. It is even and convex, with matching slopes between the two pieces, so averaging gives the lower bound $F(\lambda)$.

Equality is attainable: choose a minimizing pair at $m=\lambda$, correlate the sine signs in the unfavorable direction, then exchange the two angle magnitudes and reflect both signs with equal probabilities. These four phase pairs have the required marginal means and attain the lower bound. The program checks their full complex first moments and witness values, including endpoints and both analytic pieces. This establishes the worst score for this witness and the specified calibration under arbitrary correlated local phase noise.

Here $C=0.819150035$, $D_y=-0.025110382$ and $Y=0.451185861$. Solving $F(\lambda)+Y\lambda=1$ gives $\lambda=0.870941777$. Above this threshold the specified tensor signal survives every such independently coupled material phase law at ideal statistics. Below it the same marginal visibilities permit a phase ensemble that removes this particular witness violation. The visibility is a material-only coherence amplitude on each path pair. Inferring it from total signal visibility requires a separate calibration of the source, bath and analyzer. This result places conditional requirements on an experiment; no material speed, coherence or two-qubit signal was measured here.
