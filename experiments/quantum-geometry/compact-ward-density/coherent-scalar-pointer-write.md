# A coherent write and the limits of a joint pointer readout

Use the free massless scalar as a pointer and a degenerate two-level probe as a signed record. Start from the equal superposition of the two eigenstates of $Z$, tensored with the free vacuum. On a bounded write region, prescribe a real smooth current $j$ and a linear interaction $Z\phi(j)$. The probe variable is conserved during the gate. The commutator at two gate times is proportional to $Z^2=I$, so time ordering supplies a common phase. The two record eigenvalues give opposite coherent displacements of the scalar field. [Localized probe measurements](https://arxiv.org/abs/1810.06512)

## Retarded write

For the spherical packet $\Phi_h=(h(t-r)-h(t+r))/r$ with $\operatorname{supp}h\subset[2,3]$, choose a smooth $\chi$ that switches from zero to one between $7/4$ and $2$. Take the wave equation convention $\Box\phi=Zj$ and put $j=\Box(\chi\Phi_h)$. In the switch interval, the current has support inside $r\le3-t<t$. The zero-past retarded mean in branch $Z=\pm1$ is $\pm\chi\Phi_h$, giving the prepared radial profile after switch-off. The two conditional normal-ordered free tensors are equal because they are quadratic in the displacement. The fixed-source variation proportional to $jZ\phi$ is also even under simultaneous sign reversal. With prescribed $j$, there is a force term where $\nabla j\ne0$. The controller that supplies this force and delivers the signed control across the write region is outside this model. [Radial wave and stress calculation](radial-scalar-ward-packet.md) · [Compensated classical gate](compensated-scalar-rotation.md)

## Smeared sine and detector contrast

Write the outgoing field states as $\lvert\pm\alpha\rangle$, where $N=\|\alpha\|^2>0$, $c=e^{-2N}$ and $D=\sqrt{1-c^2}$. For equal priors the optimal field-only guessing success is $(1+D)/2$. Use a real smeared quadrature $X=a^\dagger(\beta)+a(\beta)$, with $v=\|\beta\|^2$, $\theta=2\operatorname{Re}\langle\alpha,\beta\rangle$ and $\gamma=2\operatorname{Im}\langle\alpha,\beta\rangle$. Its sine expectation in the two branches is $\pm m$, where $m=e^{-v/2}\sin\theta$. Applying this smeared readout to the earlier retarded tide requires a causal gate and its spatial and temporal calibration. [Binary coherent-state discrimination](https://arxiv.org/abs/2102.01058)

In the orthonormal even and odd basis of the coherent pair, the conditional states are $(I+c\sigma_z\pm D\sigma_x)/2$. The compression of $\sin X$ is $u\sigma_x+w\sigma_y$, with coefficients

$$
u=m/D,\qquad w=c e^{-v/2}\sinh(\gamma)/D.
$$

The imaginary off-diagonal coherent-state matrix element of the sine is $ic e^{-v/2}\sinh\gamma$. It follows by taking the odd part of the two Weyl matrix elements $c e^{-v/2}e^{\mp\gamma}$. The compression is a contraction, so $u^2+w^2\le1$. [Weyl overlap identities](https://github.com/the-omega-institute/trureturing/blob/58a7718e8911e556c416d9dd62b3e3ad0050d880/D5/S3/Quantum/Analysis/NullConeGravity/CCRFockWeyl.lean)

## One pointer, two outcomes

A binary guess with Bloch vector $a$ and the sine with Bloch vector $b=(u,w)$ admit joint planar marginals exactly when $\|a+b\|+\|a-b\|\le2$. The four positive effects have scalar parts $(1+rx q)/4$ and Bloch vectors $(ra+xb+rx h)/4$, where $r,x\in\{\pm1\}$ and $h$ is a vector. Adding opposite pairs and using the triangle inequality gives $\|a\pm b\|\le1\pm q$. Conversely these two inequalities give positive effects with $h=0$. [Joint measurability of two qubit observables](https://arxiv.org/abs/0805.1538)

For a guess along the Helstrom axis, $a=(\eta,0)$, compatibility requires $(1-\eta^2)(1-u^2)\ge w^2$. With equal priors, averaging the joint effects with simultaneous outcome reversal and conjugation by $\sigma_z$ preserves the sine and the guessing success. The averaged guess is unbiased and planar, and the averaged correlation vector has only a vertical component. Put $s=\sqrt{1-w^2}$. If $s>0$, project $a+b$ onto $(s,w)$ and $a-b$ onto $(s,-w)$. The sum of their norms is at least $2s a_x+2w^2$, giving $a_x\le s$. The vector $a=(s,uw/s)$ attains the bound because $a\pm b=(1\pm u/s)(s,\pm w)$ and $|u|\le s$. If $s=0$, equality in the triangle inequality forces any compatible guess to be parallel to $b$, so $a_x=0$. The optimal success at fixed sine is

$$
\frac{1+D\sqrt{1-w^2}}{2}.
$$

A nonzero quadrature-phase component $\gamma$ lowers this optimum. For $\gamma=0$, the Helstrom guess is compatible. Its sharpness fixes the same-pointer covariance of the two binary outcomes at $u$. A separate conditionally independent copy gives covariance $D m$, using the two conditional means. [Pure-state discrimination and trace distance](https://johnwatrous.com/wp-content/uploads/TQI.pdf#page=132)

The replay script [ch39-coherent-scalar-pointer-write.py](ch39-coherent-scalar-pointer-write.py) uses independent position-space integrals for the sine matrix elements, exact rational joint effects at a compatibility boundary and supported profiles for the retarded control.
