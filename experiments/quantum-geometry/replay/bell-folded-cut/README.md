# Finite Bell readout on the folded cut

Two commuting qubit algebras contain four Bell projections. On the registered folded measurement, the real span of the effects available from the classical record has dimension nine. Adjoining any Bell projection raises it to ten. An ideal coherent route in the same clock chart delivers the two qubits to one analyzer and realizes all four projections exactly. The experiment starts on the normalized accepted cut and tests the Born probabilities on every density matrix there.
## Two marked algebras

Use the Pauli matrices $X=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$, $Z=\operatorname{diag}(1,-1)$, $J=ZX$, and $Y=-iJ$. To test the single-site premises alone, put both markings on $\mathbb C^2$. Alice uses $(X,Y,Z)$ and Bob uses $(Z,Y,-X)$. The second map is conjugation by $(I+J)/\sqrt{2}$. Each is a faithful unital star representation of $M_2(\mathbb C)$ and has the ordinary single-qubit projective Born rule. But $[X_A,X_B]=-2J$, and $X_AX_B=Z_AZ_B=-J$ with $Y_AY_B=I$. The usual product substitutions in the $\Phi^+$ and singlet Pauli expansions give $-J/2$ and $J/2$. Both are skew-adjoint and square to $-I/4$. A POVM effect is positive and hence self-adjoint. Dimension two is minimal because scalar involutions cannot anticommute.
For two separate factors take $H_{AB}=\mathbb C^2\otimes\mathbb C^2$ with $T\mapsto T\otimes I$ and $T\mapsto I\otimes T$. More generally, unital marked qubit maps have a joint star representation of $M_4(\mathbb C)$ preserving both markings exactly when their images commute. In finite dimension the two $X$ operators biject the four joint $Z$ sign spaces by flipping the corresponding sign. All four have the same dimension, so a nonzero cut has dimension at least four and a multiple of four. Write $XX=X\otimes X$ and likewise for $YY,ZZ$. The four projections are
$$
P_{s,t}=\frac{(I+s\,XX)(I+t\,ZZ)}{4},\qquad s,t\in\{+1,-1\}.
$$
In the order $\Phi^+,\Phi^-,\Psi^+,\Psi^-$, the parity signs are $(+,+),(-,+),(+,-),(-,-)$. In particular $P_{\rm s}=P_{-,-}=(I-XX-YY-ZZ)/4$ is the singlet projection. On the three-cut register a fixed spectator $\lvert0\rangle$ embeds the two-qubit $\Phi^+$ seed as $(\lvert000\rangle+\lvert110\rangle)/\sqrt2$. This uses the internal tensor structure stipulated in the Chapter 39 calculation. · [Chapter 39 three-cut calculation](https://github.com/the-omega-institute/trureturing-books/blob/282207272a33144acb27905540e3e9ed7066b2c2/books/quantum-geometry/en/ch39-s42-rfog-axioms-foveal-connection-and-rational-bell-tsirelson.md#L159-L164)

## The registered record channel

Start after the local herald corrections and gates, with upstream metadata fixed and with identity or compensated transport in the analyzer coordinates. Each wing measures one setting and sends the setting and sign to the common-future matcher. The independent uniform setting draws in the folded schedule are input-independent, as is any extra classical randomization. The ideal source's success mass $16/25$ precedes this normalization. Let
$$
A_0=Z,\quad A_1=X,\qquad B_0=(3Z+4X)/5,\quad B_1=(4Z-3X)/5.
$$
For signs $a,b\in\{-1,+1\}$, the conditional effect is $R_{xyab}=(I+aA_x)\otimes(I+bB_y)/4$. With the setting labels included, the record $r=(x,y,a,b)$ has effect $D_r=R_{xyab}/4$. The channel $\Lambda$ outputs the classical distribution $(\operatorname{Tr}(D_r\rho))_r$. [Folded settings and distributed flags](https://github.com/the-omega-institute/trureturing-experiments/blob/344f94a33c7eef44224e174c30585993ce575b07/experiments/quantum-geometry/folded-singlet-herald-transport.md#L144)

A randomized matcher is an effect on this classical register, specified by its conditional pass probabilities $f(r)\in[0,1]$. Its possible input pass effects are exactly
$$
\left\{\Lambda^*(f)=\sum_r f(r)D_r\ :\ 0\le f(r)\le 1\right\}.
$$
A match for the singlet on every input requires $\Lambda^*(f)=P_{\rm s}$, since density matrices separate Hermitian operators. The real span of the $D_r$ is the nine-dimensional product span of $\{I,X,Z\}$ at each wing. Summing the four signs of a setting pair with weights $1,a,b,ab$ recovers $I\otimes I,A_x\otimes I,I\otimes B_y,A_x\otimes B_y$ up to the common setting weight. The two Bob settings span $X,Z$. Every effect in this real span pairs to zero with $YY$, while $\operatorname{Tr}(YY P_{\rm s})=-1$. That pairing excludes $P_{\rm s}$ even from the linear span. For each of the other Bell projections the corresponding pairing is also nonzero.

The two inputs $\rho_-=(I-YY)/4$ and $\rho_+=(I+YY)/4$ are equal mixtures of $(\Phi^+,\Psi^-)$ and $(\Phi^-,\Psi^+)$ respectively. They give $1/4$ for every conditional record, hence the same uniform law on all sixteen records. Their sharp singlet probabilities are $1/2$ and $0$. Any randomized matcher gives a common probability $q$ and incurs error at least $1/4$ on one of the inputs. The witness still works with any common input-independent weighting of the allowed settings and with a fixed spectator. A sharp four-outcome matcher would give a sharp binary test by accepting its singlet label. The earlier rectangle audit proves the stronger $5/14$ lower bound for the registered setting family.

On the ideal corrected singlet source, the same classical record yields CHSH $-14/5$. The $\Phi^+$ state and its fully pinched computational-basis mixture yield $14/5$ and $7/5$. These are values of the CHSH correlator on specified preparations. The exact singlet effect test above ranges over arbitrary accepted states. [Chapter 39 CHSH formula](https://github.com/the-omega-institute/trureturing-books/blob/282207272a33144acb27905540e3e9ed7066b2c2/books/quantum-geometry/en/ch39-s42-rfog-axioms-foveal-connection-and-rational-bell-tsirelson.md#L167-L186)

## Coherent readout in the folded clock chart

Use the accepted input at tick $7$ with cut $C=(\mathbb C^2)_0\otimes(\mathbb C^2)_{32}\otimes(\mathbb C^2)_{16}$. On configurations supported in $\{0,32,16\}$, the site maps are restrictions of the qubit configuration action, with a matrix unit acting on its marked bit and as identity on the others. In the $1+1$ clock chart with light speed one, the wing slots release the payloads coherently, with a $Z$ frame on Alice's qubit and an $X$ frame on Bob's. Their product is $U=Z\otimes X\otimes I$. The third factor stays at $16$ and can be correlated with either wing. Alice sends one qubit from $(t,x)=(11,0)$ to $(44,32)$ and forwards her committed flag and trial identifier. Bob stores his released qubit and uses the joint analyzer on matched, jointly successful trials. [Qubit configuration action](https://github.com/the-omega-institute/trureturing/blob/805cb53efdb89830c4c8da05fb24ea4c6c5f0551/D5/S3/Matrix/QubitProductOperators.lean#L173)

| Event | Site | Diamond tips in ticks |
| --- | ---: | --- |
| Alice release | 0 | $[8,11]$ |
| Bob release | 32 | $[36,39]$ |
| Joint Bell analyzer | 32 | $[44,45]$ |
| Classical matcher | 16 | $[64,65]$ |

The opposite null-coordinate gaps of the two wing diamonds are $1$ and $57$ ticks. The full-diamond causal margins for Alice to analyzer, Bob to analyzer, and analyzer to matcher are $1,5,3$ ticks, using $t_{\rm next,past}-t_{\rm prev,future}-|x_{\rm next}-x_{\rm prev}|$. The two releases act on disjoint ports and are the only incomparable events. Their action on a full input matrix is the same in either legal order. This is an instance of `PortSquare` and the finite causal schedule theorem with the indicated branch maps and coordinate identifications supplied. · [Lean `causal_schedule_realization`](https://github.com/the-omega-institute/trureturing/blob/805cb53efdb89830c4c8da05fb24ea4c6c5f0551/D5/S3/Quantum/Dynamics/FiniteCausalScheduleProtocol.lean#L236)

Define $F_c=P_c\otimes I_{16}$ for each Bell label $c$. At Bob use the Kraus operator $K_c=F_c U^\dagger$, with the spectator identity understood. This applies the inverse frame to the two arrived qubits and performs a joint Lüders readout. Since the $F_c$ are orthogonal and sum to $I_C$, $\sum_c K_c^\dagger K_c=I_C$. For every input matrix,
$$
K_c U\rho U^\dagger K_c^\dagger=F_c\rho F_c,\qquad
U^\dagger K_c^\dagger K_c U=F_c.
$$
The later matcher copies the classical Bell label. A binary Lüders run uses the same formula with projections $F_{\Psi^-}$ and $I_C-F_{\Psi^-}$. Its fail branch preserves coherence within the complementary subspace. Grouping the three nonsinglet labels from the full readout gives the same pass and fail probabilities, with a different fail branch on the quantum state. The replay checks the singlet, its complement, and the four individual Bell outcomes.
## Exact replay and scope

Run from this directory with Bash and Python 3.11 or later. The replay uses standard-library rational arithmetic and accounts for the phase of $Y$ via $Y=-iJ$. It verifies both local matrix-unit placements and all 16 cross-site unit pairs on the four-dimensional cut, the two complete record laws and the two ranks. On the eight-dimensional cut it checks both release orders on all 64 complex matrix units and checks 256 full Bell and 128 binary branch identities. Complex linearity extends the branch identities to arbitrary cut matrices.

~~~sh
set -o pipefail
python3 -IB verify_bell_cut.py | cmp exact.json -
~~~

The four-dimensional obstruction applies to one recorded planar setting and outcome per wing with input-independent setting and postprocessing randomness. The exact eight-dimensional realization assumes code-preserving site maps, a coherent qubit route and a joint analyzer on the arrived marked factors. Native regional placement, coherent delivery by native comparison maps and a native analyzer remain open. The reproduction checks the declared finite model.

[Exact minimax error of the fixed planar channel](planar-minimax.md)

[Joint calibration coverage for the pair click effect](joint-effect-coverage.md)

[Parity-dependent selection and full-cut support](parity-selection.md)

[Weighted Bell calibration and sharp sector floors](weighted-sector-floors.md)

[Six Bell settings and the ambient support gap](observed-floor-gap.md)

[Robust calibration with correlated source blocks](correlated-sector-floors.md)

[Transverse coherence and sharp floor transfer](transverse-coherence.md)
