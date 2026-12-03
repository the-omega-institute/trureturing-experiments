# Fixed closed-star Yukawa matrices on two consecutive zeta zeros

Extending the published equal pole row to all nineteen endpoints gives full-rank up and down quark Yukawa matrices at zeros 2,852,211,511 and 2,852,211,512. The source-free charge-three ground state gives an exact CKM permutation at both zeros. A fixed external marked source gives nonzero signed $J$ at both, with opposite signs. All four spectra miss the published top Yukawa band, and all four charm-to-top ratios exceed 0.14. These are finite model results. [Published point-split rows][rows] · [Interval certificate](ch39-native-all-endpoint-yukawa.json)

## Fixed prescription

Use the archived shell of nonnegative integer triples of norm squared 867, the 135 native links of chord squared at most 804, the archived orientation of the two height clocks, the sign on chord 200 and the original soft-spoke weights. For every site $x$, let $S_x$ contain $x$ and each of its native neighbors. The row is

$$
A_q(x,i)=|S_x|^{-1/2} T_q(x\leftarrow i)\quad (i\in S_x),\qquad T_q(x\leftarrow x)=1,
$$

with zero entries outside $S_x$. $T_q$ is the unit-phase direct transport of the original $L_q$, in the same orientation as its $x,i$ entry. The soft-spoke weights enter $L_q$. Each star row has Euclidean norm one from its geometry alone. At the pole this is the published closed-star prescription.

Use the all-left-handed convention $Q_L,u^c,d^c,H$ with $q=6Y$ equal to $1,-4,2,3$, respectively. Use the invariant color, weak and Weyl contractions of modulus one as in the pole probe, with the conjugate doublet for down type. Sum all endpoints with coefficient one. In counting inner products let $U,R_u,R_d$ be orthonormal bases for the original strict single-step $\lambda<9$ bands of $L_1,L_{-4},L_2$. The projected bilinears are

$$
Y_u=(A_1U)^{\mathsf T}\operatorname{diag}(h)(A_{-4}R_u),\qquad
Y_d=(A_1U)^{\mathsf T}\operatorname{diag}(\bar h)(A_2R_d).
$$

The fermion coefficients are shared by both channels. The scalar has counting norm one and the model Yukawa multiplier is one.

For the first scalar prescription, take a unit vector on the lowest eigenline of the original $L_3$. This minimizes its quadratic energy at fixed unit norm. The unrestricted positive quadratic form has its minimum at zero. For the second prescription fix the lexicographically smallest shell point $x_*=(1,5,29)$ and solve $(I+L_3)f=e_{x_*}$ once, taking $h=f/\|f\|_2$. The same star normalization, mark and unit resolvent were fixed for both zeros before computing the spectra. The lexicographic choice uses external coordinate order. The marked source breaks the shell's cyclic symmetry. The reported singular values use the two scalar profiles directly, with no coupling or VEV rescaling. [Archived graph and conventions][graph] · [Original calculation choices](ch39-native-all-endpoint-yukawa-construction.md)

## Exact covariance and the ground state

For arbitrary unit site phases $g_x$, write $G_q=\operatorname{diag}(g_x^q)$. The transformed link is $g_x^qT_q(x\leftarrow i)g_i^{-q}$. Thus $A_q$ and $L_q$ conjugate by $G_q$, and each light basis can be carried by $G_q$. The ground line is carried by $G_3$. The marked source must also be carried by $G_3$, which carries the normalized solution by $G_3$. Fixing a unit source phase in a different gauge merely changes the overall phase of the profile. The endpoint factors cancel since $1-4+3=0$ and $1+2-3=0$. An arbitrary overall scalar phase changes each $Y$ by an overall phase.

For the bilinear convention, use $H_s=\overline{Y_s}Y_s^{\mathsf T}$ on the common left space. Under unitary basis changes $S,T_s$ the Yukawa matrix is $S^{\mathsf T}Y_sT_s$, so $H_s$ changes by $S^\dagger H_s S$. A common left charged current is the identity in the $U$ basis. For increasing mass order and simple spectra, $V=W_u^\dagger W_d$ with the eigenvectors of $H_u,H_d$ in $W_u,W_d$. Its invariant moduli are $|V_{ij}|^2=\operatorname{tr}(P_{u,i}P_{d,j})$ and the sign convention is $J=\operatorname{Im}(V_{00}V_{11}\overline{V_{01}V_{10}})$.

The integer audit verifies that the coordinate rotation preserves the two directed clock labels, the geometric determinant and the weights on every edge. Consequently $L_q$ and $A_q$ commute with the rotation for all heights. The $Q$ light band has one copy of each cyclic character at the two tested heights. The two lowest $L_3$ levels are about $(1.23291645,7.77401011)$ and $(1.28837940,7.75370058)$, respectively. In both cases the lowest line is simple and has the trivial character. In cyclic bases the sum over endpoints restricts each nonzero entry to character exponents $a+b+s=0\bmod 3$ for up type and $a+b-s=0\bmod 3$ for down type when $h$ has character $s$. Each right column can contribute to just one left character. The two $H_s$ are therefore diagonal in the same left basis. This is the published cyclic obstruction applied to the present single-step probe. Mass ordering gives $(2,1,0)$ for up type and $(1,2,0)$ for down type, so $|V|^2$ interchanges the first two columns of the identity and $J=0$ exactly. A degenerate mass would permit arbitrary basis choice in its repeated eigenspace. A degenerate scalar ground space spanning distinct characters could permit a character mixture. The certified gaps exclude both ambiguities here. [Previous cyclic obstruction][cyclic]

The mark belongs to a three-point orbit, and the projection of its source onto each cyclic sector has norm $1/\sqrt{3}$. The resolvent is invertible and commutes with rotation, hence all three components survive normalization. The source supplies the symmetry breaking externally. The nonzero quartet establishes CP violation in the finite quark mixing readout of each marked background. It gives no ground-state selection mechanism.

## Two-zero result

The singular values below are dimensionless, in increasing mass order. The machine certificate encloses each displayed result in rational ticks of denominator $10^{12}$. All eight Yukawa matrices have rank three and simple squared masses.

| Positive zero number | Scalar profile | Up singular values | Down singular values | Signed $J$ |
| ---: | --- | --- | --- | ---: |
| 2,852,211,511 | Ground line | (0.338033193, 0.411421750, 2.542715891) | (0.348645236, 0.368227136, 2.594610315) | 0 exactly |
| 2,852,211,511 | Marked resolvent | (0.210747259, 0.387145706, 1.902463041) | (0.204837180, 0.368081581, 1.943836191) | $+8.0486595\times10^{-6}$ |
| 2,852,211,512 | Ground line | (0.298380105, 0.388159070, 2.680378988) | (0.353836586, 0.370014242, 2.571371365) | 0 exactly |
| 2,852,211,512 | Marked resolvent | (0.185224399, 0.353769950, 1.999690549) | (0.202792417, 0.369337339, 1.898930732) | $-5.29010915\times10^{-5}$ |

In zero order the marked $|V|^2$ matrices, rounded for display, are

$$
\begin{pmatrix}
0.958940304&0.040942076&0.000117620\\
0.040944836&0.959041019&0.000014145\\
0.000114860&0.000016906&0.999868235
\end{pmatrix},\qquad
\begin{pmatrix}
0.944899807&0.054981730&0.000118464\\
0.054992351&0.944513086&0.000494562\\
0.000107842&0.000505184&0.999386974
\end{pmatrix}.
$$

Both marked backgrounds give $|V_{ub}|^2>10^{-4}$ and $|V_{cb}|^2<5\times10^{-4}$. The older $1\,\mathrm{TeV}$ benchmark gives these squared moduli near $1.42\times10^{-5}$ and $1.83\times10^{-3}$. In all four cases $y_t/y_b<1.1$ and $y_c/y_t>0.14$, compared with reference centers near 61.5 and 0.00361. The largest up singular value is above the entire separate gauge-flow top reference interval [0.862106278470, 0.862106278474] in all four cases. These comparisons use the outputs directly, and the two mass ratios are insensitive to a common overall multiplier. [Benchmark centers and angles][eight] · [Gauge-flow reference][target]

Restricting to one endpoint gives an outer product of two projected rows, with rank at most one for any fixed endpoint scalar. With unit scalar at the pole the first zero reproduces the published single up singular value 0.963475643824 to displayed precision. Summing the nineteen endpoint terms permits higher rank, as verified here. The earlier eight-term dictionary uses independently adjustable coefficients for three legs each choosing the onsite field or a weighted neighbor sum, and the 27 monomials are its tensor-square compression for a rank-one coefficient bound. Here the third leg is the fixed endpoint value, the two fermion rows retain the counting normalization $1/\sqrt{|S_x|}$, and the scalar choices come from the specified operator. [Rank-one pole analysis][rows] · [Eight-term dictionary][eight] · [27-monomial certificate][monomials]

This tests the flavor part of Chapter 39 question 3 for one fixed probe law. The common microscopic action still has to select the vertex and a symmetry-breaking scalar vacuum, yield the quark hierarchy and the measured mixing with canonical weak-current and matching prescriptions, and establish proton protection. The gauge-running, chiral-spectrum and gravity/vacuum questions are outside this flavor calculation.

## Replay

Use Python 3.12 and python-flint 0.9.0 in the replay directory, with assertions enabled.

~~~sh
python3 -B ch39-native-all-endpoint-yukawa.py > recomputed.json
cmp ch39-native-all-endpoint-yukawa.json recomputed.json
~~~

The replay checks the original model program by SHA-256. It checks Hardy $Z$ signs on two dyadic height brackets and the exact full-strip endpoint counts, so each bracket encloses its stated indexed zero. Arb arithmetic over the full brackets then certifies the cutoffs, eigenvalues, normalizations, singular values and mixing. The commutator determinant divided by $2i\prod_{i<j}(m^2_{u,j}-m^2_{u,i})\prod_{i<j}(m^2_{d,j}-m^2_{d,i})$ independently agrees by enclosure with the projector quartet. An explicit site-dependent rational phase also checks the gauge-covariant construction. The certificate and algebraic audit are finite numerical and written evidence.

[rows]: https://github.com/the-omega-institute/trureturing-experiments/blob/b0fed88eb8ad037fad7b0bd88707a13024de046b/experiments/ch39-omega-research/replay/ch39-native-light-point-split-yukawa.md
[graph]: https://github.com/the-omega-institute/trureturing-experiments/blob/b0fed88eb8ad037fad7b0bd88707a13024de046b/experiments/ch39-omega-research/replay/ch39-native-local-top-overlap.py
[cyclic]: https://github.com/the-omega-institute/trureturing-experiments/blob/b0fed88eb8ad037fad7b0bd88707a13024de046b/experiments/ch39-omega-research/replay/ch39-chiral-two-step-flavor-characters.py
[eight]: https://github.com/the-omega-institute/trureturing-experiments/blob/b0fed88eb8ad037fad7b0bd88707a13024de046b/experiments/ch39-omega-research/replay/ch39-three-leg-yukawa.py
[monomials]: https://github.com/the-omega-institute/trureturing-experiments/blob/b0fed88eb8ad037fad7b0bd88707a13024de046b/experiments/ch39-omega-research/replay/ch39-minimal-product-transport.py
[target]: https://github.com/the-omega-institute/trureturing-experiments/blob/3837bd7401d3c9c4262b35a31ae67034f001dae8/experiments/ch39-omega-research/replay/ch39-prime-two-top-uniqueness.md
