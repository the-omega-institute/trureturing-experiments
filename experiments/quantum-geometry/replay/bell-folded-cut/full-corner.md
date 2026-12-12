# Full-corner laboratory for accepted #3449

The accepted compatible instruments pass the full-corner criterion at the analyzer and composed root. A hidden spectator dephasing preserves every shared Bell observable pullback and keeps the output in its prescribed corner. The full singlet branch loses coherence. Two complete instruments with different Bell flips also give a false projected pass. All compressed branches agree, including a nonzero singlet branch, while their actual outputs differ.

## Criterion and coordinates

For a fixed history and record $c$, let $U_j$ and $V_{j,c}$ be isometries identifying the common input and output coordinates with their corners in chart $j$. Write $p_j=U_jU_j^\dagger$, $q_{j,c}=V_{j,c}V_{j,c}^\dagger$, and $\Phi_{j,c}(Y)=\sum_\mu K_{j,c,\mu}Y K_{j,c,\mu}^\dagger$. Include each hidden Kraus alternative. Define

$$
C_{j,c,\mu}=V_{j,c}^\dagger K_{j,c,\mu}U_j,\qquad
\ell_{j,c}=\sum_\mu\lVert(I-q_{j,c})K_{j,c,\mu}p_j\rVert_{\mathrm{HS}}^2.
$$

Take $J_{j,c}$ to be the unnormalized Choi matrix of the compressed map $X\mapsto\sum_\mu C_{j,c,\mu}X C_{j,c,\mu}^\dagger$, with output then input indexing. In particular $J[(a,i),(b,k)]$ is entry $a,b$ of the compressed output on $E_{ik}$.

A common actual CP branch exists precisely when both leakage traces vanish and the Choi matrices agree. The identity $\ell_{j,c}=\operatorname{Tr}[(I-q_{j,c})\Phi_{j,c}(p_j)]$ shows that an actual branch supported in the prescribed output corner forces zero leakage. Conversely zero leakage gives $K_{j,c,\mu}U_j=V_{j,c}C_{j,c,\mu}$ term by term. Choi equality then identifies the two maps on every matrix unit, and the shared Kraus map intertwines both actual branches. For a complete ambient instrument, the split into projected and complement outputs yields

$$
\sum_c\operatorname{Tr}J_{j,c}+\sum_c\ell_{j,c}=\operatorname{rank} p_j.
$$

If all matched Choi matrices agree, the normalized common restriction is therefore equivalent to the total projected trace reaching the input rank in either chart. The replay computes both traces in both charts, tests ambient normalization, and checks the support of each matrix-unit image against the Kraus residuals.

The accepted sites are $A=0,B=32,S=16,T=48$. The chart orders are $ABS$ and $BAT$. Identify the computational bases of the separate chart spectators $S$ and $T$. At the root the input matrix units are $P_{\Psi^-}\otimes E_{ik}$ in the chart order. At the analyzer conjugate these units by the accepted transport $Z_AX_B$. The output units for every record $c$ are $P_c\otimes E_{ik}$ in the chart order. The input and each output corner have rank two. This construction uses only rational coefficients, including the projectors and all matrix units. Complex linearity extends the matrix-unit checks to the full complex corners.

## Exact controls at both cuts

The table lists joint probabilities on an already accepted input. The singlet input corner makes the singlet label certain for every complete variant.

| Comparison | Exact outcome |
| --- | --- |
| Accepted left and right, and right with the singlet Kraus operator split into $3K/5,4K/5$ | The common singlet map is the identity. The total projected trace is $2$ and leakage is $0$. |
| Accepted left versus right with hidden spectator projections $E_{00},E_{11}$ in the singlet record | All 16 shared $AB$ output matrix-unit pullbacks per record agree in the union input representation. Both spectator diagonal sectors agree and leakage is $0$. The entry $J[(0,0),(1,1)]$ is $1$ versus $0$. Preparing and testing the spectator plus state gives $1$ versus $1/2$. Preparing and testing a Bell pair between the spectator and an extra idle reference also gives $1$ versus $1/2$. |
| Accepted right singlet-conditioned $Z_A$ flip versus the zero branch | Both compressed singlet Choi matrices are zero. The actual flipped branch has leakage trace $2$, giving joint singlet and outside-code probability $1$ on $p_j/2$. |
| Left $X_A$ partial flip versus right $Z_A$ partial flip | Each singlet record hides two alternatives, $3K/5$ and $4PK/5$, with $P=X_A$ or $Z_A$. Both instruments are complete and all four ambient label effects agree. All projected branches agree, with singlet Choi matrix $9J_{\mathrm{id}}/25$. The total projected trace is $18/25$ and the leakage trace is $32/25$ per chart. On $p_j/2$, both joint singlet and outside-code probabilities are $16/25$. A retained $\Psi^+$ test gives joint masses $0$ and $16/25$, respectively. |

The dephasing and partial flip variants are laboratory controls constructed from the accepted branch matrices. The scope is the fixed finite, post-acceptance analyzer and composed-root models with the stated spectator frame identification. A Chapter 39 application still needs the regional embeddings, the actual path instruments and label alignment, and coherent delivery of the declared tensor factors. A simultaneous CP extension to a larger union has its own existence conditions.

## Reproduction

Use Python 3.11 from this experiment directory.

~~~bash
set -o pipefail
python3 -IBS verify_full_corner.py | cmp - full-corner.replay.json
~~~

The replay verifies each input against its pinned SHA-256 and Git blob digest. The inputs are pinned to accepted merge `9e005eda9f9927c0181340fb07d6556af9f56a06`. Both accepted experiment commands reproduce their pinned receipts byte for byte before the independent checks run. The accepted sources and receipts are read in place. [Replay source](verify_full_corner.py) · [Exact output](full-corner.replay.json) · [Accepted overlap experiment](overlap-instruments.md)
