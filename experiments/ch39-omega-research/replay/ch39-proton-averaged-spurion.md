# Charged response after averaging the auxiliary-current phase

Keep the one-site contact probe and its auxiliary vertex $\eta W^3+\bar\eta\bar W^3$, where $W$ is the baryon-number-one four-fermion insertion. Fix $K_{11}=K_{22}=1$ and $K_{21}=r e^{i\theta}$ with $0<r\le1$ and $K_{12}=\overline{K_{21}}$. Let $m_j=\int e^{ij\theta}\,d\mu(\theta)$ for any probability measure on the phase circle. The measure is held fixed as the sources vary. Normalize by the common Berezin factor $2211840$. The one-site partition polynomial before phase integration is
$$
 Z=P(q)+120(\eta K_{12}^3+\bar\eta K_{21}^3)(4+3q)
      +2880|\eta|^2(1+3q),\qquad q=K_{12}K_{21},
$$
where $P(q)=1+24q+90q^2+80q^3+15q^4$. [Pinned 32-generator Berezin calculation](https://github.com/the-omega-institute/trureturing-experiments/blob/a6a358f5167c57f3eada67026298cf6327e288cf/experiments/ch39-omega-research/replay/ch39-proton-current-phase-spurion.py)

The neutral partition $\overline Z=\int Z\,d\mu$ sees only $m_3$ and its conjugate in addition to the fixed modulus. To insert $W$, differentiate with respect to $K_{21}$ holding $K_{12}$ fixed before setting their physical values. Equivalently add the same source for $W$ at every phase before integrating. The normalized charged expectation is $D/\overline Z$, where
$$
 D=r[P'(r^2)+8640|\eta|^2]m_{-1}
   +1440\bar\eta\,r^2(1+r^2)m_2
   +360\eta r^4m_{-4}.
$$
Completing the square in $\eta$ gives $(1+3q)Z\ge1+27q+162q^2+270q^3+135q^4>0$ at physical sources.

For example the uniform fourth and sixth roots of unity have $m_1=m_2=m_3=0$ and the same neutral partition function at every complex $\eta$. Only the fourth roots have $m_{-4}=1$. At $r=1,\eta=1/24$, both give $\overline Z=230$. Their charged expectations are $3/46$ and $0$, respectively. A vanishing linear overlap can therefore coexist with a nonzero baryon-number-one insertion in the presence of a charge-three vertex. [Symbolic derivative and exact examples](ch39-proton-averaged-spurion.py)

## Three settings test this insertion at fixed modulus

Write $\omega=\exp(2\pi i/3)$. For any $h>0$, take the complex charged reading at $\eta=h\omega^j$, $j=0,1,2$. The numerators are a discrete Fourier transform of three known nonzero scale factors times $m_{-1},m_2,m_{-4}$. All three readings vanish exactly when all three moments vanish. This is equivalent to vanishing at every complex $\eta$. Two fixed settings cannot establish this for arbitrary phase laws. Along the uniform law's zero readings, two complex linear conditions on three freely variable complex moments leave a nonzero null vector. A small multiple of this vector is realized by a nonnegative density obtained by adding the conjugate-paired Fourier modes of orders $1,2,4$ to the uniform density. This perturbation leaves $m_3$ zero. The lower bound applies even if the full neutral partition curve is known.

A phase law invariant under rotation by $2\pi/3$ makes all three tested moments vanish. The uniform law on fifth roots also passes every test and has $m_5=1$, so passing the tests does not establish that symmetry. The source is the finite charge-three probe vertex. Determining the physical dimension-six coefficient requires the primary arc action and its induced measure.
