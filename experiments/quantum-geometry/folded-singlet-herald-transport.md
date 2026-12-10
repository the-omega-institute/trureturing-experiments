# Two-register singlet herald with calibrated transport

The model supplies two oriented three-cut complex registers, a common-past joint source, local controls, and separate readout regions on a common clock. It gives a singlet herald with probability $16/25$. The finite protocol identifies what the folded geometry must realize to supply the same joint source and transport. [Chapter composition issue #8449](https://github.com/the-omega-institute/trureturing-books/issues/8449)

## Joint preparation and local readout

Let $G_{ij}=e_i e_j$ be the signed octonion table column for $0\le i,j<5$. Use the first five basis states of each three-cut register. A three-cut environment carries the eight signed output coordinates. Prepare
$$
 \Psi=\frac15\sum_{i,j=0}^4 |i\rangle_A|j\rangle_B|G_{ij}\rangle_E .
$$
Its squared norm is one and its reduced state is $\rho=G^\dagger G/25$. Both local marginals are $I_5/5$, and the eight environment populations are $(5,4,4,4,2,2,2,2)/25$. Their positive values and orthogonality give rank eight, so an eight-dimensional environment is minimal for a pure preparation of this state.

The source can prepare this vector if the common-past controls include the two real reflections along $h=v-\Psi$ and $ih$, where $v$ is a unit basis vector outside the occupied support. Their product on the complex register is $I-hh^\dagger$ because $h^\dagger h=2$. It sends $v$ to $\Psi$. This is a joint operation on the source registers. The product state $I_{25}/25$ has the same local marginals and flag probabilities for the protocol below, and produces the mixed state $I_4/4$ at every success pair. Thus calibration of the flags and local marginals alone cannot determine the preparation.

Write $|uvw\rangle$ for the basis index $4u+2v+w$, and set
$$
 D=\frac{1+i}{2}\begin{pmatrix}1&1\\i&-i\end{pmatrix}.
$$
Alice applies $D_w^\dagger$. Bob applies $X_vD_w^\dagger CZ_{v,w}$, with the rightmost gate first. Both measure $u,w$ and retain the middle qubit. For $u=0$, the measured last bit is the success sign. Apply $XZ$ on the retained qubit when the sign bit is one. Merge the two $u=1$ outcomes into a single failure flag and discard the retained qubit. On the five-dimensional input code that merged effect is the projection onto $e_4$.

The four joint sign pairs each have probability $4/25$. Before sign correction, equal signs give the singlet and opposite signs give $|\Phi^+\rangle$. Each corrected branch is the singlet. The nine joint probabilities are these numerators over $25$.

| Alice / Bob | $+$ | $-$ | failure |
| --- | ---: | ---: | ---: |
| $+$ | 4 | 4 | 2 |
| $-$ | 4 | 4 | 2 |
| failure | 2 | 2 | 1 |

## Causal setting schedule

As one explicit coordinate model, work in $1+1$ Minkowski spacetime with light speed one. The wing centers are $x=0,1$, and each event represents a box of half-width $1/64$ in both time and space.

| Event | Time and position |
| --- | --- |
| Common source | $(-6,1/2)$ |
| Deliver to the two wings | $(-9/2,0),(-9/2,1)$ |
| Local flags and corrections | $(-4,0),(-4,1)$ |
| Send Alice's flag, receive on Bob's wing | $(-15/4,0),(-5/2,1)$ |
| Fix joint acceptance on Bob's wing | $(-9/4,1)$ |
| Optional acknowledgement, send and receive | $(-2,1),(-3/4,0)$ |
| Draw settings | $(0,0),(0,1)$ |
| Local readouts | $(1/8,0),(1/8,1)$ |
| Match records | $(2,1/2)$ |

The causal edges without acknowledgement have a uniform timelike slack of $1/16$ after allowing for the boxes. The acknowledgement path has slack $3/16$. All four pairs between the two wings' setting and readout boxes have spacelike slack at least $13/16$. In the one-way schedule only the receiver holds the final accept bit before settings. Both wings draw on every trial and later match their records by the identifier.

Condition on the entire upstream record, including acceptance and any transport data. Draw fresh local settings with the prescribed product distribution at the scheduled times. This keeps the same accepted transport law for every setting pair.

## Sharp tolerance for relative spin transport

On each successful retained qubit, assume a phase-preserving local unitary transport with the flags and trial identifiers preserved. Let a homogeneous real quaternion $q=(w,x,y,z)$ represent the relative transport, and use the active convention $U(q)=(wI-i(xX+yY+zZ))/\sqrt N$, where $N=w^2+x^2+y^2+z^2$. Write $R$ for its proper rotation of Bloch vectors. The correlator is $E(a,b)=-a^{\mathsf T}Rb$, using the two local preparation frames and the marked readout frames. In a known relative rotation the axes may be compensated in the corresponding frame.

Use the chapter's asymmetric Pythagorean settings $a_0=z,\ a_1=x,\ b_0=(3z+4x)/5,\ b_1=(4z-3x)/5$, where $x,z$ here denote coordinate axes. The CHSH score is
$$
 S=-\frac{2}{5N}\bigl[7(w^2-y^2)-2wy\bigr].
$$
Indeed $R_{zz}+R_{xx}=2(w^2-y^2)/N$ and $R_{zx}-R_{xz}=-4wy/N$. The setting-independent distribution of accepted transports replaces the term in brackets divided by $N$ by its conditional mean.

For a projective rotation angle $\theta$, take $w/\sqrt N=\cos(\theta/2)$ and $y/\sqrt N=n_y\sin(\theta/2)$ after choosing $w\ge0$. The bracket divided by $N$ is at least $7\cos\theta-\sin\theta$, with equality on the positive $y$ axis. This decreases up to the first threshold $\theta=2\arctan(1/3)$. There its value is five, so $q=(3,0,1,0)$ yields $S=-2$. A uniform projective angle cap $\delta$ guarantees strict violation precisely when $\delta<2\arctan(1/3)$. This also bounds setting-independent mixtures with the same cap. For example, the Cayley norm cap $1/4$ gives $|S|\ge194/85$.

A product of endpoint frame changes telescopes on every closed path. As an example of a specified edge law, send each unit Bloch vector $a$ to a nonantipodal $b$ by the shortest rotor represented by $(1+a\cdot b,a\times b)$. On a triangle based at $a$ the projective product is $(S_0,D_0a)$ with $S_0=1+a\cdot b+b\cdot c+c\cdot a$ and $D_0=a\cdot(b\times c)$. This gives a computable relative transport in the supplied gate model. The folded substrate still needs a common source control, regional readout embeddings, and an actual edge law on their retained qubits. [Canonical Cayley rotation](https://github.com/the-omega-institute/trureturing/blob/c477af399162a1551c3ca7e7eae42fe091b4a5b7/D5/S3/Quantum/AURICOmega/OmegaCayleyRotation.lean)

~~~sh
python3 -B experiments/quantum-geometry/replay/folded-singlet-herald-transport.py
~~~
