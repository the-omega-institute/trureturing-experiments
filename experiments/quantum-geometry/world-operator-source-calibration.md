# From a localized gravitational source to a two-path coherence test

## The published phase data

The Overstreet experiment measured rubidium matter waves near a localized 1.25 kg tungsten ring. Figure 2 compares the large path separation with two smaller interferometers that probe deflections. For each row of the released table let $D=L-(U+B)/2$, where $L$ is the $52\hbar k$ differential phase and $U,B$ are the two $4\hbar k$ differential phases already scaled by $52/4$. The phases compare the ring installed with the ring absent. Nine run averages cover six distinct displacements. Combining estimates at each displacement with inverse-variance weights gives $-124.61\pm23.92$ mrad at 4.31 cm and $-181.54\pm28.36$ mrad at 8.95 cm. Uncertainty propagation uses zero covariance between the three reported phase estimates and independence across combined runs. The deposit supplies standard errors without a covariance matrix. These results reproduce the two rounded values in the publication. [Original measurement, Fig. 2](https://doi.org/10.1126/science.abl7152) · [Replication data v2.0](https://doi.org/10.7910/DVN/O9IS7Y)

In §39.13 the diagonal pinching channel preserves all path populations. In a two-path reduction let a source coherence $q$ multiply the source's off-diagonal entry before a diagonal interaction $U$. Every $|q|\le1$ gives the same probe output whenever the source occupies a definite path. Even exact phases on every such input leave $q$ undetermined. In the calibrated channel family the determinant of the partial transpose for two balanced inputs is $-|q|^2\sin^4(\chi/2)/16$, where $\chi$ is the four-path phase combination. The release has no trial with a delocalized ring. Its beyond-midpoint phase and the two-body $\chi$ belong to different preparations. [Fixed-source ambiguity and derivation](https://github.com/the-omega-institute/trureturing-experiments/issues/957#issuecomment-7448966255) · [Published inference and extra physical assumptions](https://doi.org/10.1103/87dc-qt73)

## What two reciprocal calibrations determine

Consider one fixed, trace-preserving, completely positive map on two qubits, with trusted preparation and readout. In the first calibration set, prepare one of the four product states in the $X_A Z_B$ basis. In the second set use $Z_A X_B$. For each input $v$ measure the projector onto $Uv$ for the proposed diagonal unitary $U$. All eight projectors are product measurements because one side occupies a definite path. Denote the two uniformly averaged success probabilities by $F_{XZ}$ and $F_{ZX}$ and their sum by $S$. Apply thresholds to simultaneous lower confidence bounds, with every attempted trial accounted for. Setting-dependent loss or drift requires a corresponding model or a common trace-preserving treatment of erasures.

For each $X_AX_B$ sign choice let the desired output be the corresponding image under $U$. Local $Z$ flips undo the random signs and commute with $U$. The graph-state fidelity of the corrected output averaged over all four choices is at least $S-1$. Indeed, the two mutually unbiased basis tests project the normalized Choi state onto two subspaces whose overlap consists of the ideal Choi vector. Their projectors satisfy $P_{XZ}+P_{ZX}\le I+P_U$. The test projector for the third basis contains $P_U$. This is Hofmann's complementary-fidelity bound. For $\operatorname{diag}(1,1,1,e^{i\chi})$ up to local diagonal phases, the largest squared Schmidt coefficient of the balanced output is $(1+|\cos(\chi/2)|)/2$. A lower fidelity bound exceeding this number certifies entanglement of the corrected mixture. At $\chi=\pi$, the threshold $S>3/2$ for the mixture is sharp. A channel that measures Alice in $Z$ and applies the conditional phase at Bob has scores $1/2$ and $1$. Its corrected output is separable. [Hofmann](https://doi.org/10.1103/PhysRevLett.94.160504) · [Optical CZ implementation and success-probability weighting](https://doi.org/10.1103/PhysRevA.89.042304)

## Sharp certificate for the specified input at phase π

Fix $U=\mathrm{CZ}$, $s=|++\rangle$, $G=Us$. From the sum $S$ alone, the sharp upper bound for any channel with **separable output on this specific input** is
$$
S_*=\frac{(a+c)^2+(1+c)^2+(1/2+e)^2}{4}
      =1.81401716\ldots,\qquad a=1/\sqrt2,\quad e=\sqrt{1-c^2}.
$$
Here $c$ is the unique root in $(\sqrt3/2,1)$ of $1+(1+a)/c=1/(2\sqrt{1-c^2})$. The sides are respectively strictly decreasing and increasing and cross on this interval. Thus if the two measured averages have mean strictly above $S_*/2\simeq0.907009$, the specified input produces entanglement. This threshold allows arbitrary CPTP noise within the stated input and output spaces.

To prove the bound, use the $XX$ basis indexed $0=++,1=+-,2=-+,3=--$, with $s$ at index zero. Write $K_\alpha$ for Kraus operators of the measured channel after undoing $U$ for the calculation. Define $J_d[i,k]=\sum_\alpha K_\alpha[i\oplus d,i]\overline{K_\alpha[k\oplus d,k]}$. Each $J_d$ is positive semidefinite and trace preservation gives $\sum_d J_d[i,i]=1$. The output fidelity with the maximally entangled $G$ is $J_0[0,0]$, at most $1/2$ for a separable output.

Let $A_j$ be the permutation $i\mapsto i\oplus j$. In the $XX$ basis the eight tests are the plus and minus superpositions on the four edges of the square with matchings $A_1,A_2$. Summing the two signs on each edge cancels cross terms. This gives $8S=\sum_{d=0}^3\operatorname{tr}(M_dJ_d)$ with
$$
 M_0=2I+A_1+A_2,\qquad M_1=I+A_1,\quad M_2=I+A_2,\quad M_3=0.
$$
Use $\lambda_0=1+2e$, $\lambda_1=\lambda_2=1+1/(2e)$, $\lambda_3=2+2c$, and $\mu=2+2c/a-\lambda_0>0$. Put $D=\operatorname{diag}(\lambda)$. The matrix $D+\mu|0\rangle\langle0|-M_0$ has negative unit entries on the edges and positive null vector $(a,c,c,1)$. Multiplication on both sides by the diagonal matrix of this vector makes it a graph Laplacian with positive edge weights, proving positivity. For $d=1,2$, $D-M_d$ splits into two edge blocks. The block containing zero has positive diagonal and null vector $(1/2,e)$. The other block has both diagonal entries larger than one and off-diagonal $-1$. Finally $D-M_3$ is positive. These inequalities imply
$$8S\le\sum_i\lambda_i+\mu J_0[0,0].$$

Equality at $J_0[0,0]=1/2$ is physical. In the same basis apply $K_0=\operatorname{diag}(a,c,c,1)$ and $K_j=|j\rangle\langle0|/2+e|0\rangle\langle j|$ for $j=1,2$, then apply $U$. The three adjoint products sum to $I$. Their Gram blocks are supported on the null vectors above. The output on $s$ is diagonal in a maximally entangled graph basis with probabilities $(1/2,1/4,1/4,0)$. Its partial transpose is positive, hence the two-qubit state is separable. Equivalently it is the equal mixture of two states obtained by completely dephasing $G$ on one local qubit. Substitution into the edge tests gives $S_*$. The replay also optimizes an unrestricted complex Choi matrix under the single constraint that the specified output has positive partial transpose. Using the supplied two averages separately, or retaining each individual row, can give additional information.

## A common herald with input-dependent success

For a single completely positive, trace-nonincreasing success operation, let $g_i$ be its success probability on the four $XX$ inputs and $p=\sum_i g_i/4>0$. Both uniformly prepared calibration bases have the same mean success $p$. Form $S_w$ by adding the two basis fidelities, weighting each input's conditional correct probability by its success rate within that basis. Equivalently, for each basis divide the mean unconditional correct-and-success probability by $p$. The sharp upper bound when the specified input's unnormalized output is separable (including zero) becomes
$$S_w\le\frac{9+\sqrt{33}}8=1.84307033\ldots.$$
The threshold accommodates arbitrary input-dependent losses within this one success operation. A distinct filter chosen separately by the measurement basis does not define that operation.

In the Gram-block proof above, $\sum_d\operatorname{tr}J_d=4p$ and $J_0[0,0]\le g_0/2$. Set $x=(1+\sqrt{33})/4$, $t=1+x-1/(1+x)$ and $P=|0\rangle\langle0|$. Subtract $tP$ from $M_0$ and add $tP$ to each other $M_d$. This can only increase the total score numerator because $g_0-2J_0[0,0]\ge0$. Each resulting matrix has top eigenvalue at most $2+x$. For $d=1,2$, the origin edge gives $(1+x)(1+x-t)=1$. For $d=0$, the positive eigenvector has entries $(2/(x+t),1,1,2/x)$. Its middle-row equation is $x=2/(x+t)+2/x$, equivalent here to $2x^2-x-4=0$. The $d=3$ eigenvalue is $t$. This bounds $8pS_w$ by $(2+x)4p$.

Equality is achievable. Use the positive eigenvector just given as the diagonal of $K_0$ and write its first entry as $f$. For $j=1,2$ take $K_j=(f/\sqrt2)(|j\rangle\langle0|+|0\rangle\langle j|/(1+x))$. Scale all three operators by the same factor so $\sum K_j^\dagger K_j\le I$, and follow them by CZ. The nonzero Gram blocks lie in the top eigenspaces. The conditional balanced output again has graph-basis weights $(1/2,1/4,1/4,0)$. If a paper reports only uniformly averaged conditional row fidelities $\bar F_B$, the weighted basis fidelity is at least the smallest row fidelity, which is at least $\max(0,4\bar F_B-3)$. This weaker bound avoids imputing equal heralding rates.

## When only the probe can be fully calibrated

For general $\chi$, keep the source in each path $b=0,1$ and prepare the probe in each of $|0\rangle,|1\rangle,|+\rangle,|-\rangle$. Measure the joint output fidelity to $U|v,b\rangle$. Let $f_{bZ},f_{bX}$ be the two basis averages for that $b$, and set $F_b=\max(0,f_{bZ}+f_{bX}-1)$. One additional preparation $|0,+\rangle$ measures the two source Ramsey quadratures. Let $L$ lower-bound the length of that measured transverse Bloch vector. All bounds must hold simultaneously. A conservative certificate for the specific input $|++\rangle$ uses
$$
\delta=\min\{1,\sqrt2\sum_b\sqrt{1-\sqrt{F_b}}\},\qquad
r=\max(0,L-2\delta),\qquad
N=\frac{\sqrt{(1-r)^2+4r\sin^2(\chi/2)}-(1-r)}{4}.
$$
The output is entangled if $N>(1+\sqrt2)\delta/2$. At $\chi=\pi$ the sharper sufficient condition is $L>4\delta$.

For each localized input subspace, project the normalized Stinespring Choi vector onto the ideal isometry's Choi direction. The squared projection norm is at least $F_b$ by the same two-basis argument. Its environment direction $e_b$ yields Hilbert–Schmidt distance at most $2\sqrt{1-\sqrt{F_b}}$ between the two isometries on that subspace. For balanced source inputs the triangle inequality gives trace distance at most $\delta$ from the ideal channel marked by the two environment vectors. The latter retains coherence $q=\langle e_1|e_0\rangle$. The measured Ramsey vector can change in length by at most $2\delta$, hence $|q|\ge r$. Diagonalizing the ideal output's partial transpose gives one negative eigenvalue of magnitude $N$ when evaluated at $|q|=r>0$ and nonzero phase. This magnitude increases with $|q|$. The partial transpose of its eigenprojector is an entanglement witness of spectral diameter at most $(1+\sqrt2)/2$ (use the two Schmidt coefficients of its eigenvector). Its expectation can change by at most this diameter times $\delta$. At phase $\pi$ that eigenvector is maximally entangled and its witness has diameter one. Eight joint success probabilities of at least 0.999 and $L\ge0.80$ at phase $\pi$ would give $\delta\le0.08947$ and strictly positive margin. These are prospective calibration values. Excluding nongravitational interactions and tying a rate to an independent proper-time record require separate data. [Derivation and experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/981)

## Replay

Pass the downloaded Dataverse file to the first script. The other uses NumPy, SciPy, and CVXPY with SCS for the unrestricted Choi calculation.

~~~sh
curl -fL https://dataverse.harvard.edu/api/access/datafile/5257879 -o Fig2.tab
python3 experiments/quantum-geometry/replay/world-operator-gravity-phase-data.py Fig2.tab
python3 experiments/quantum-geometry/replay/world-operator-source-calibration.py
~~~
