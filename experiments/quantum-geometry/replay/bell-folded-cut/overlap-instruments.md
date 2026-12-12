# Overlap of finite Bell instruments

Two eight-dimensional charts share the two marked Bell qubits. The compatible instrument extends to their 16-dimensional union. In the second example a receiver-side Pauli on the recorded singlet branch makes the pullbacks disagree on the shared singlet projection. The four classical Bell label effects are identical for every accepted input in both examples.

## Site embeddings and the compatibility equation

Use site marks $A=0, B=32, S=16, T=48$ in the following tensor orders. The mark $T$ is an added idle reference label.

| Register | Tensor order | Hilbert dimension |
| --- | --- | --- |
| Shared | $A,B$ | 4 |
| Left | $A,B,S$ | 8 |
| Right | $B,A,T$ | 8 |
| Union | $A,B,S,T$ | 16 |

For an ordered subset $D$ of a register $C$, let $j_{D,C}$ act by the matrix in $D$'s order and by identity elsewhere. Equivalently, its entry at bitstrings $x,y$ is $E_{x|_D,y|_D}\prod_{v\in C\setminus D}\delta_{x_v,y_v}$. This is $E\otimes I$ conjugated by a tensor permutation. It is a faithful unital complex star embedding and carries effects to effects. The two compositions from $AB$ into the union equal $j_{AB,C}$, including the reversal of $A,B$ in the right chart. The images intersect exactly in $j_{AB,C}(M_4)$. Expand in a product basis with one identity and three traceless matrices per site. A left image has identity at $T$, a right image has identity at $S$, and their intersection has identity at both.

Write $j_L,j_R$ for embedding each chart into the union and $r_L,r_R$ for embedding $AB$ into the respective charts. For the same recorded branch $c$ and effect $E\in M_4$, the equality being tested is

$$
j_L\bigl(T^*_{L,c}(r_L(E))\bigr)=j_R\bigl(T^*_{R,c}(r_R(E))\bigr).
$$

The maps act with $T_c^*(E)=K_c^\dagger E K_c$ at the analyzer and with the composed Kraus operator at the root. Each chart has one Kraus operator per recorded label. The output tests include the whole shared two-qubit algebra. These placements use the matrix action of the pinned `Omega.QubitProduct.siteRep` restricted to configurations supported in the listed finite sites. The spectator lift and change of tensor order have the form of `Instrument.withSpectator` and `inCoordinates` in the pinned `FiniteCausalPortGraph`. [Qubit product actions](https://github.com/the-omega-institute/trureturing/blob/cf59d12d48c3dfc41703c315576472a1da5125da/D5/S3/Matrix/QubitProductOperators.lean#L213) · [Finite port-graph instruments](https://github.com/the-omega-institute/trureturing/blob/cf59d12d48c3dfc41703c315576472a1da5125da/D5/S3/Quantum/Dynamics/FiniteCausalPortGraph.lean#L24)

## Compatible and incompatible branches

Use the #3440 Bell projections $P_c=(I+s_c XX)(I+t_c ZZ)/4$, with signs $(+,+),(-,+),(+,-),(-,-)$ for $(\Phi^+,\Phi^-,\Psi^+,\Psi^-)$. Let $F_c$ denote their identity lift in each chart. The independent release operators $U_A=Z_A$ and $U_B=X_B$ have the same product $U=U_AU_B=U_BU_A$ in either order. In both compatible charts the analyzer operators are $K_c=F_cU^\dagger$. Thus the composed operator is $F_c$. This gives the shared output pullback $E\mapsto P_c E P_c$ at the root and $E\mapsto U(P_cEP_c)U^\dagger$ at the analyzer, using the two-qubit $U$ on the overlap. The union construction uses these same formulas with identities on both spectators. The embedded local Kraus operators equal the union Kraus operators, so the union pulls back every embedded chart effect according to its chart, including effects involving its spectator. The argument also covers arbitrary correlated states on the union. [Accepted #3440](https://github.com/the-omega-institute/trureturing-experiments/pull/3440)

In the incompatible pair replace the right analyzer's singlet Kraus operator by $Z_A F_-U^\dagger$, where $P_-=P_{\Psi^-}$. Left multiplication by a unitary preserves $K_c^\dagger K_c$. At the analyzer all four unit pullbacks are $UF_cU^\dagger$, and at the root they are $F_c$. Their sums are the identity at their respective cuts. Each branch is CP and trace non-increasing, and each chart's unread map is trace preserving. A deterministic copy of the Bell label gives equal classical label laws on every common accepted state. These laws also hold if each chart is fed the ordinary reduced state from the union independently.

Write $P_+=P_{\Psi^+}$. Since $Z_AP_-Z_A=P_+$, the left and modified right singlet pullbacks on the overlap, before lifting into the union, are

$$
E\longmapsto \operatorname{Tr}(P_-E)P_-,
\qquad E\longmapsto \operatorname{Tr}(P_+E)P_-.
$$

For the valid effect $E=P_-$ these are $P_-$ and $0$ at the root, and $UP_-U^\dagger$ and $0$ at the analyzer. The two prescriptions disagree on the same union output effect, so no single union pullback can restrict to both. The other three branch identities hold. The unread pullbacks also disagree on this effect because the other branches agree. This exhibits the failed unread identity in the setting of R257's sharp-effects criterion. Each single-wing pullback agrees, since $P_-$ and $P_+$ have the same reduced state $I_2/2$ at each wing. The identity on the spectators extends this equality to a single wing together with any carried spectators. [R257 criterion and countermodel](../../../sshx-r257-publication-and-frontier.rVaW6eGk/bell-coherent-cut-least-assumption/scratch/report.md)

## Rational witness probabilities

On $P_-\otimes P_{\Phi^+}^{ST}$, the label is singlet with probability $1$ in both charts. The joint probability of that label and a sharp singlet test on the retained output is $1$ on the left and $0$ on the modified right. On $(I_{AB}/4)\otimes P_{\Phi^+}^{ST}$, both charts give all four labels mass $1/4$, and the same joint test gives $1/4$ and $0$.

The original-label #3445 planar POVM supplies a second, rational output probe. Its effects are $D_{xyab}=(I+aA_x)\otimes(I+bB_y)/16$ for $A=(Z,X)$ and $B=((3Z+4X)/5,(4Z-3X)/5)$. For $(x,y,a,b)=(1,0,+,+)$ the overlap effect has expectation $1/80$ on $P_-$ and $9/80$ on $P_+$, from the opposite $XX$ correlations. On the uniform-label input the joint masses for the singlet record and this subsequent planar record are $1/320$ and $9/320$. All single-wing setting/sign marginals in that branch agree. This uses the fixed #3445 effects as a follow-up measurement of retained qubits. The #3445 minimax value $(13+9\sqrt{2})/70$ concerns approximating an input singlet effect from the original planar record alone. [Accepted #3445](https://github.com/the-omega-institute/trureturing-experiments/pull/3445)

## Physical assumptions and open dependencies

- Work at the normalized accepted tick-7 cut with fixed upstream metadata and a matched, jointly successful trial. The #3440 ideal preparation has prior herald mass $16/25$. All reported masses here are conditional on acceptance, with the Bell branch mass still included in each joint test.
- The logical qubits $A,B$ have distinct commuting marks before delivery and retain their identified tensor factors at the receiver. Site $S=16$ is the original spectator. $T=48$ specifies an added reference factor and carries no spacetime placement or communication requirement. During this finite route both spectators evolve by identity and may be entangled with each other or the Bell ports.
- In the #3440 clock chart with $c=1$, the wing diamond tips are $[8,11]$ at $0$ and $[36,39]$ at $32$. They are spacelike separated with opposite null gaps of $1,57$ ticks. Alice's payload is delivered coherently and Bob stores his. Both arrive for the joint analyzer $[44,45]$ at $32$. The matcher $[64,65]$ at $16$ copies the label. Full-diamond margins along Alice to analyzer, Bob to analyzer, and analyzer to matcher are $1,5,3$ ticks. The receiver must support two commuting unital qubit marks in a common code and preserve their correlations during inverse frame compensation and selective readout. Its marked code dimension is a positive multiple of four.
- A nondestructive output is available in the receiver's future. The incompatible device applies $Z_A$ there under control of the already recorded singlet label, before the output effect is tested. The planar follow-up independently and uniformly chooses the two setting bits and retains both signs. The comparisons pair either device with the same input in separate trial models.
- The native Chapter 39 comparison maps still need faithful regional embeddings at the specific accepted stages, identification and coherent delivery of both marked ports into the receiver region, and the actual analyzer and matcher maps on matched histories. If a native embedding has unit a code-corner projection $q_s$, the native Kraus branches must preserve the relevant corners $q_{s'}K_{c,\mu}q_s=K_{c,\mu}q_s$, with all hidden alternatives included in pullback tests. The exhibited finite maps and the R257 criterion alone leave these dependencies open. A new Lean integration of these examples remains open. The replay uses the lab checker and rational matrix calculations, and the prior R257 result supplies the kernel-checked abstract criterion.

## Replay

Run from the directory containing the checker with Python 3.11. The replay validates the digest of the accepted folded-cut matrix implementation before importing it.

```bash
set -o pipefail
python3 -IBS verify_overlap_instruments.py verify_bell_cut.py | cmp - overlap-instruments.replay.json
```

The replay checks the 16 shared matrix units on each of four branches at both stages, 128 compatible branch comparisons in total. For the singlet, both stages disagree on the zero-based units $E_{1,2}$ and $E_{2,1}$ in $AB$ order. The matrix units span all complex matrices, and the pullbacks are complex linear. The replay also checks 32 composed single-wing matrix-unit comparisons, branch effects, normalization, the embedded union Kraus operators and the witness probabilities. [Replay](replay.py) · [Exact result](exact.json) · [Output digests](SHA256SUMS)

The branch matrices use the published folded-cut experiment. The planar follow-up uses the setting vectors from the minimax experiment. The register embeddings are the ordered tensor-factor maps of the finite model. [Folded cut #3440](https://github.com/the-omega-institute/trureturing-experiments/pull/3440) · [Planar minimax #3445](https://github.com/the-omega-institute/trureturing-experiments/pull/3445) · [Native composition issue](https://github.com/the-omega-institute/trureturing-books/issues/8449)
