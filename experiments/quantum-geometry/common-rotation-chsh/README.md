# Common-rotation CHSH on three spin-half cells

On the three-cell logical cut, individually common-rotation-invariant binary
readouts with cross-party commutation and product Born effects have a sharp
absolute CHSH ceiling of $2$. The framed $(3,4,5)$ control scores $21/10$.

## Model

Use $H=(\mathbb C^2)^{\otimes3}$ in lexicographic order $A,B,S$, with $A$
the most significant bit. The background action is $U^{\otimes3}$ for
$U\in SU(2)$. The state is any density matrix on one common logical cut
conditioned on a positive-probability pre-setting herald. The two settings
are chosen independently of each other and the upstream record.

Each fixed-setting signed readout $A_x$ or $B_y$ is a Hermitian
contraction, so its binary effects are $(I+aA_x)/2$ or $(I+bB_y)/2$.
Assume each signed readout commutes with the background action and
$[A_x,B_y]=0$ for all $x,y$. The actual logical joint effects are
the products $(I+aA_x)(I+bB_y)/4$. With these premises on each branch,
conditioning on a pre-setting classical record and averaging the branch
scores preserves the bound.

## Proof and exact certificate

For $G_k=\sigma_k^{(A)}+\sigma_k^{(B)}+\sigma_k^{(S)}$, individual invariance
is equivalent to commuting with $G_X,G_Z$. Differentiation gives necessity.
The replay checks $[G_X,G_Z]=-2iG_Y$, and the three generators exponentiate
to the connected common action.

In row-major matrix-unit coordinates, the two-generator commutator map is
$128\times64$ with rank 59. Fraction elimination gives a $59\times59$
minor of determinant $115964116992$ in the listed $X,Z$ row order and
reproduces the R463 residue $41\bmod101$ in the listed $Z,X$ order.
The basis $I,F_{AB},F_{BS},F_{AS},[F_{AB},F_{BS}]$ commutes with both
generators. The replay checks the symmetric and complementary projections
have ranks $4,4$, and the swap commutator squares to $-3$ times the
complementary projection. Restriction to the symmetric scalar and the
two-dimensional space with basis $e_1-e_4,e_2-e_4$ has a coordinate
determinant of $-18$. These subspaces reduce the adjoint-closed
commutant, and restriction gives an algebra isomorphism to
$\mathbb C\oplus M_2(\mathbb C)$.

Two noncommuting Hermitian matrices in the $M_2$ block have a scalar
common commutant there. Thus either Alice's settings commute, or Bob's
settings act as scalars in that block and commute on the whole cut.
The other party preserves the joint eigenspaces of the commuting pair.
On a joint eigenspace with eigenvalues $r,s\in[-1,1]$, the CHSH operator
has norm at most $|r+s|+|r-s|=2\max(|r|,|s|)\le2$ by contractivity.
Taking all four settings equal to $I$ gives $2I$ and attains the ceiling
for every state, including with strictly disjoint readout supports.
The replay also checks the algebraic saturation witness with all settings
equal to $F_{AB}$ on the common cut.

## Framed control

Take $A_0=-X_A$, $A_1=-Y_A$, and $B_{0,1}=(3X_B\pm4Y_B)/5$.
On the Werner control
$\rho=[I-(3/4)(X_AX_B+Y_AY_B+Z_AZ_B)]/8$, the singlet and triplet
eigenvalues are $13/32$ and $1/32$ with multiplicities 2 and 6.
The fixed-basis pinched seed $\lvert010\rangle-\lvert100\rangle$ at strength $1/4$
is a separate preparation with the same planar table. Each marginal is unbiased.

| Settings | Correlator | Probability per equal outcome | Probability per unequal outcome |
| --- | ---: | ---: | ---: |
| 00 | 9/20 | 29/80 | 11/80 |
| 01 | 9/20 | 29/80 | 11/80 |
| 10 | 3/5 | 2/5 | 1/10 |
| 11 | −3/5 | 1/10 | 2/5 |

All four cross-party commutators vanish. Each framed setting fails the
individual invariance test. In particular, the separate marked effect
$P_A=(I+Z_A)/2$ has $[G_X,P_A]_{0,4}=-1$. The product of the
two local commutators for the framed settings is $(96/25)Z_A Z_B$.

Averaging each joint effect under common rotations preserves the Werner
table at $21/10$. The replay checks the required first and second
moments on the 24 proper signed coordinate permutations. The averaged
effects have marginals $I/2$ and a nonzero joint correlation term.
Consequently they fail the product Born effect premise.

## One accepted source for all settings

Use the first-five-coordinate octonion Gram state and one fixed pair of
local success filters. Each filter is the adjoint of a normalized isometric
embedding. The accepted two-qubit output is $(4/25)|\Psi^-\rangle\langle\Psi^-|$.
Before drawing the settings, apply the fixed correlated Pauli mixture with
marginals $(83/150,9/50,9/50,13/150)$ and append $I_S/2$. The joint label
weights use $1/32$ between $I$ and each other label in both directions and
put the remaining mass on the diagonal. The relative Pauli weights are
$(13,1,1,1)/16$, and the entire unnormalized accepted matrix is $(4/25)\rho$.
Thus the same state feeds the invariant saturation settings and every
framed setting pair. Each joint Born atom including the herald is $4/25$
times the table entry, giving unnormalized CHSH $42/125$. The separate
four-corrected-flag instrument has total herald mass $16/25$ and can feed the
same logical mixture. [One-flag source](../flat-product-fixed-herald-singlet.md) ·
[Four-flag instrument](../folded-singlet-herald-transport.md)

## Restriction to the quaternion subgroup

Restrict the background to $Q_8=\{\pm I,\pm iX,\pm iY,\pm iZ\}$ acting by
$U^{\otimes 3}$. The simultaneous commutator equations for
$(iX)^{\otimes 3},(iZ)^{\otimes 3}$ have rank 48 and nullity 16.
On three cells the central element $-I$ acts by $-I_8$, so only the unique
two-dimensional irreducible of $Q_8$ occurs, with multiplicity four.
The commutant is $M_4(\mathbb C)$.

Use encoded $X_1=X_AX_S$, $Z_1=Z_BZ_S$, $X_2=X_BX_S$, $Z_2=Z_AZ_S$
and $Y_j=iX_jZ_j$. The two encoded Pauli algebras commute with one
another and with the collective $Q_8$ action. Their three matching Pauli
products are exactly $X_AX_B,Y_AY_B,Z_AZ_B$, so the accepted matrix is
also the encoded Werner state. Substituting the encoded Pauli matrices in
the framed menu gives all 16 of the same product Born atoms and conditional
CHSH $21/10$ with the same $4/25$ herald. The two encodings have overlapping
cell supports. Their algebraic compatibility leaves spatial localization open.

## Replay and application

```sh
python3 -I -B common-rotation-chsh.py /path/to/trureturing-experiments
```

The replay loads the repo's Pauli matrices and Gaussian rational
multiplication from `ch39-quaternion-bloch-noncentral.py`, and the pure
state and dephasing maps from `ch39-fixed-pinching-lorentz-covariance.py`.
It also loads the canonical Gram compression and Pauli table routines.
The eight-dimensional lift and elimination use only integer and
`Fraction` arithmetic. The JSON receipt records the minors, commutator
entries, and all 16 conditional Born probabilities. The linked experiment sources were
checked at merge `24cfb3ea984418909d606bd9e189c54ec6c07885`.
[Pauli matrices](https://github.com/the-omega-institute/trureturing-experiments/blob/24cfb3ea984418909d606bd9e189c54ec6c07885/experiments/quantum-geometry/fixed-pinching-lorentz-covariance/ch39-quaternion-bloch-noncentral.py) · [Fixed-basis pinching](https://github.com/the-omega-institute/trureturing-experiments/blob/24cfb3ea984418909d606bd9e189c54ec6c07885/experiments/quantum-geometry/fixed-pinching-lorentz-covariance/ch39-fixed-pinching-lorentz-covariance.py) · [Framed benchmark](https://github.com/the-omega-institute/trureturing-experiments/blob/24cfb3ea984418909d606bd9e189c54ec6c07885/experiments/ch39-omega-research/replay/ch39-native-folded-bell-bound.py)

For a proposed terminal protocol, test the four signed isometric
pullbacks against the generators and all cross-party commutators.
Compare each actual joint pullback with the product of its two
logical marginals. For a physical product $E_AE_B$ and isometry $V$,
the difference is $V^\dagger E_A(I-VV^\dagger)E_B V$.
A framed route requires explicit reference or
setting transport, a common heralded trial, and regional realization
of the controls and joint effects. This is a finite logical test.
Spacelike realization, source and transport in folded geometry
remain open. [Three-cell model](https://github.com/the-omega-institute/trureturing-books/blob/5724456cfd11266c6f39fec9f583518f57cae04c/books/quantum-geometry/en/ch30-s11-lmax-three-halting-prime-gap-and-klein-throat-renormalization.md#L247-L269) · [Bell protocol assumptions](https://github.com/the-omega-institute/trureturing-books/blob/5724456cfd11266c6f39fec9f583518f57cae04c/books/quantum-geometry/en/ch39-s43-world-operator-complementarity-and-quantum-gravity-closure.md#L883-L896)
