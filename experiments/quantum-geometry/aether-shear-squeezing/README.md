# Energy cost of a sharp material shear reading

The fixed-band material shear in the retuned flat vacuum has variance growing as the inverse tensor mass squared. Squeezing can keep its variance below a fixed positive cap $V$. The infimum of the free excitation energy then grows as the inverse tensor mass squared, with a coefficient fixed by the canonical shear commutator. The lower bound applies to arbitrary finite-energy normal states in this free representation. [Material shear covariance](https://github.com/the-omega-institute/trureturing-experiments/pull/1608) · [Research issue #1609](https://github.com/the-omega-institute/trureturing-experiments/issues/1609)

## Energy–variance estimate

Let $D$ be positive one-particle energy and $H=d\Gamma(D)$ the excitation Hamiltonian measured from the vacuum. Write the self-adjoint readout as $X=a(h)+a^\dagger(h)$, where $h$ is supported on a fixed spatial band with frequencies bounded above and bounded away from zero. Use
$$
 n=\|h\|^2,\qquad c=\langle h,Dh\rangle,\qquad b=\|Dh\|^2 .
$$
Here $n$ is the vacuum variance. For $P(g)=i(a^\dagger(g)-a(g))$ the weak canonical commutator is $[X,P(g)]=2i\,\operatorname{Re}\langle h,g\rangle$. For $g$ in the tested band, the weighted annihilation bound gives
$$
 \|a(g)\psi\|^2\le \|D^{-1/2}g\|^2\langle\psi,H\psi\rangle .
$$
The creation norm squared is the annihilation norm squared plus $\|g\|^2$ on unit vectors. Squaring the sum of the two norms with the factor-two Cauchy bound gives
$$
 \operatorname{Var}_\rho P(g)
 \le 4\|D^{-1/2}g\|^2 \operatorname{Tr}(\rho H)+2\|g\|^2 .
$$
This extends to normal states with finite $\operatorname{Tr}(\rho H)$ by the spectral decomposition of $\rho$. Finite excitation energy bounds their mean band particle number. Finite-particle truncation in that band gives the weak canonical relation in the field form domains, and Hilbert–Schmidt Cauchy–Schwarz gives the mixed-state uncertainty inequality
$\operatorname{Var}_\rho X\,\operatorname{Var}_\rho P(g)\ge (\operatorname{Re}\langle h,g\rangle)^2$.

Set $g=Dh$. Every state with $\operatorname{Var}_\rho X\le V$ therefore has energy at least $c/(4V)-b/(2c)$. For $0<V<n$, a centered squeeze of the normalized packet $h/\sqrt n$ has variance $V$, with mean occupation $(V/n+n/V-2)/4$. Its one-body density is this occupation times the rank-one projection onto the packet, so its excitation energy is that occupation times $c/n$ even when the packet is not an energy eigenvector. Thus
$$
 \frac{c}{4V}-\frac{b}{2c}
 \ \le E_{\min} \le\
 \frac{c}{4V}-\frac{c}{2n}+\frac{cV}{4n^2}.
$$
If $V\ge n$ the vacuum has energy zero and satisfies the cap. The bounds for $0<V<n$ allow correlations with any other modes in the lower bound. [Single-mode squeezing convention](https://doi.org/10.1103/PhysRevD.23.1693)

## Coefficient in the weak-reference limit

For the transverse material metric component, $X(f)$ reads the shear $-ik\chi$ in spatial vector gauge. At $k=|\mathbf k|>0$ the canonical rod momentum is $p_\chi=r_k(\dot\chi+W)$, with $r_k=\eta M_P^2k^2/(2\eta+M_P^2k^2)$. Because $[\chi,W]=0$, the equal-time commutator is $[\chi,\dot\chi]=i/r_k$. Smearing \([X,\dot X]\) and comparing with the positive-frequency decomposition gives the exact first moment
$$
 2c=\int\frac{d^3\mathbf k}{(2\pi)^3}\,
          \left(\frac{k^2}{\eta}+\frac{2}{M_P^2}\right)|\widehat f(\mathbf k)|^2 .
$$
The positive frequencies on a fixed nonzero band stay bounded above and away from zero as $\eta\downarrow0$. Hence $b/c$ and $c/n$ are uniformly bounded, and $n$ diverges because $c$ does. The variance cap is fixed and eventually lies below the vacuum variance. With $\mu_T^2=\eta a/M_P^2$ the two bounds have the same limit
$$
 \lim_{\eta\downarrow0}\mu_T^2 E_{\min}=
 \frac{a}{8M_P^2 V}\int\frac{d^3\mathbf k}{(2\pi)^3}\,
            k^2|\widehat f(\mathbf k)|^2 .
$$
The constant is positive for any nonzero band test. This result measures excitation energy in the quadratic Hamiltonian. The gravitational response to the stress of a prepared squeezing family remains open.

The replay resolves the two positive frequencies and their shear weights at one normalized real mode with $k=M_P=1$. The spectral first moment is checked against its exact rational commutator value. The lower and upper energy bounds for $V=1/4$ both approach $1/4$ after multiplication by $\mu_T^2$.

~~~sh
python3 ch39-aether-shear-squeezing.py
~~~
