# Certificates from row markers

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: three paragraphs on extra qubits prepared from the true row of each frame.

1. Which address crosses $5040$: cube markers settle $60$ of the $393$ straddling two-frame records, one reused qubit rule at most $385$, a qutrit rule all of them, with rows $0,2,7$ forced pairwise orthogonal; with abstention the cube markers give a positive error-free probability on every record; and in the $43\,962$-frame example a pre-specified $J$ is issued without error with optimal probability $1/3$.
2. Recovering a whole segment of $r$ orientations without error: $(1-\sqrt{2/3})^r$ if the slots are known before measuring, and $12^{-r}$ even with joint measurements if every marker must be measured first, attained frame by frame by $E_y=(I-\rho_y)/4$ with exclusion probability $d_H(x,y)/12$.
3. Complementary slots and quantum memory: with $q$ stored qubits the optimal worst-case success is $4^{q-r}$; for two frames the values are $1/16,1/4,5/16,1$ for no memory, one qubit, a qutrit and two qubits; one qutrit gives exactly $5/4^r$ for every $r\ge2$.

## Markers

The marker of row $x=x_1x_2x_3$ is the pure qubit $\rho_x$ with Bloch vector $n_x=((-1)^{x_1},(-1)^{x_2},(-1)^{x_3})/\sqrt3$. Then $\sum_x\rho_x=4I$ and
$$\operatorname{tr}(\rho_x\rho_y)=\tfrac12(1+n_x\cdot n_y)=1-d_H(x,y)/3 .$$
Two markers are orthogonal exactly for complementary rows; the largest squared overlap between distinct rows is $2/3$, for rows that differ in one bit. A frame with gate $8i+j$ has row $i$; the unordered slot $\{i,j\}$ leaves the rows $i$ and $j$. Each frame's marker is prepared independently.

Two facts about pure states are used throughout ([Watrous, ch. 3](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf)). With equal priors and abstention forbidden, two pure states are told apart with certainty iff they are orthogonal. For an error-free certificate of one state $\psi$ against a set of others, the best effect is the projection onto the orthogonal complement of the span of the others, so the one-sided success for two states is $1-|\langle\psi|\phi\rangle|^2$.

## 1. Crossing $5040$

Two frames from the sentinel give $4096+64a+b$, and $393$ of the $36^2$ unordered records admit addresses on both sides of $5040$ ([robin-domain-reader.md](robin-domain-reader.md)). Fix a rule $x\mapsto\psi_x$ and a record. A deterministic verdict for every orientation is possible iff every two orientations with opposite verdicts have orthogonal product markers, that is, orthogonal markers in at least one frame. The program enumerates the records and finds:

* Cube markers: $60$ records. The record $\{1,6\},\{0,0\}$, with $4992$ and $7232$, is one of them, because $001$ and $110$ are complementary.
* One pure qubit rule reused in both frames: orthogonality of pure qubits means antipodal Bloch vectors, so a rule is described by putting each row on one pole of some axis. Over all such descriptions the maximum is $385$.
* A qutrit rule that sends $\{0,1\}$, $\{2,3,4,5\}$, $\{6,7\}$ to three orthonormal states solves all $393$, and so do two different qubit rules for the two frames ($\{0,1\}$ against the rest in the first frame, $\{6,7\}$ against the rest in the second). Conversely, if any one of the pairs $(0,2),(0,7),(2,7)$ is not orthogonal, some record fails even when every other pair is orthogonal; so a single rule covering every record needs three pairwise orthogonal states, hence dimension at least $3$.
* With abstention: in each frame of a record the candidate rows have distinct markers, so the compatible product states are linearly independent. Projecting onto the orthogonal complement of the span of the out-of-range states gives each in-range state a positive probability, and symmetrically.

In the $43\,962$-frame example of §22.4, with the common ordered parent known, the last slot $\{0,1\}$ gives $J=4$ for row $0$ and $J=2$ for row $1$ (see the [replay](https://github.com/the-omega-institute/trureturing-experiments/blob/9ee359646496166b2278847b5f5187c757346ee8/experiments/quantum-geometry/replay/robin-first-two-frame-gap.py)). The markers have squared overlap $2/3$, so a certificate for a pre-specified value of $J$, never issued when the other value holds, has optimal success probability $1-2/3=1/3$.

## 2. Recovering a segment

Fix a record of $r$ slots, all off-diagonal (diagonal slots are known and change nothing), and let $c_k=|\langle\psi_{i_k}|\psi_{j_k}\rangle|$ for the two rows of slot $k$.

**Slots known before measuring.** The $2^r$ compatible product states $\Psi_x$ are linearly independent. An error-free measurement with success $p_x$ on $\Psi_x$ requires $G-\operatorname{diag}(p_x)\succeq0$ for their Gram matrix $G$ ([Chefles 1998](https://doi.org/10.1016/S0375-9601(98)00064-4)): for any vector of coefficients, summing the squared norms of $\sum_x a_x\Psi_x$ under the effects gives at least $\sum_x p_x|a_x|^2$. So $\min_xp_x\le\lambda_{\min}(G)$. Here $G=\bigotimes_kG_k$ with $G_k$ having eigenvalues $1\pm c_k$, so $\lambda_{\min}(G)=\prod_k(1-c_k)$, attained by the equal-success unambiguous measurement in each frame. The worst slots have rows differing in one bit, $c_k=\sqrt{2/3}$, giving $(1-\sqrt{2/3})^r$.

**Markers measured before any slot is known.** The effects $E_y=(I-\rho_y)/4$ sum to $I$. Outcome $y$ excludes row $y$; if the slot later turns out to be $\{x,y\}$, report $x$. The probability is $\operatorname{tr}(\rho_xE_y)=(1-\operatorname{tr}\rho_x\rho_y)/4=d_H(x,y)/12\ge1/12$, so independent frames give $12^{-r}$ for every record.

No joint measurement does better. Refine any measurement and any later classical processing into finitely many effects $F$, each with a table that, for every record, issues an orientation or abstains. Take a record with all slots off-diagonal, and an entry that issues $x$; let $y_k$ be the other row of slot $k$. The compatible states form a basis, and the effect must vanish on all of them except $\Psi_x$; being positive, it is a multiple of the projection onto the single ray $\bigotimes_k|y_k^\perp\rangle$, which depends only on $y$. Distinct $y$ give distinct rays, so each nonzero $F$ serves one $y$. Grouping, $G_y=c_y\,|\bigotimes y_k^\perp\rangle\langle\bigotimes y_k^\perp|$ with $\sum_yc_y\le\operatorname{tr}I=2^r$, and some $y$ among the $8^r$ has $c_y\le4^{-r}$. Choose $x_k$ at Hamming distance $1$ from $y_k$: on that record with that truth the success is at most $c_y\prod_k|\langle y_k^\perp|x_k\rangle|^2=c_y3^{-r}\le12^{-r}$.

## 3. Complementary slots and memory

Now every slot is $\{x,\bar x\}$ with complementary rows, so its two markers are antipodal along one of the four body diagonals, and the $2^r$ compatible product states of one choice of axes form an orthonormal basis. The reader may act jointly on all $r$ markers, keep any classical record and $q$ qubits, then learn the slots, and must never issue a wrong orientation.

**Achieving $4^{q-r}$.** Store $q$ markers; measure each of the others along a uniformly guessed axis. When the slots arrive, if every guess was right, measure the stored markers along their known axes and report.

**Upper bound.** Let $P_x=\bigotimes_kP_{x_k}$ with $P_a$ the projector of marker $a$. *Lemma:* for every subspace $S$ of dimension $m$, $\sum_{x:\operatorname{ran}P_x\subseteq S}P_x\preceq m^2I$. By induction on $r$: let $S_a=\{v:\psi_a\otimes v\in S\}$ with dimension $m_a$; for $a\ne b$ the images $\psi_a\otimes S_a$ and $\psi_b\otimes S_b$ meet only in $0$, so $m_a+m_b\le m$. The sum is at most $(\sum_am_a^2P_a)\otimes I$. If every $m_a\le m/2$ this is at most $\frac{m^2}4\sum_aP_a=m^2I$; otherwise, with $t=\max m_a>m/2$ and the others at most $m-t$, its largest eigenvalue is at most $t^2+3(m-t)^2\le m^2$.

Write the early operation with Kraus operators $K:\mathbb C^{2^r}\to\mathbb C^{2^q}$, keeping the branch. For a given choice of axes, an error-free effect issuing $x$ in a branch satisfies $K^*E_xK=c_xP_x$, with $c_x>0$ only if $\operatorname{ran}P_x\subseteq\operatorname{ran}K^*$, and $c_x\le\operatorname{tr}(K^*KP_x)$. Each $x$ determines its axes, so summing over all $8^r$ strings and using the lemma with $m\le2^q$ gives at most $4^q\operatorname{tr}(K^*K)$ per branch, and $\sum_K\operatorname{tr}K^*K=2^r$. The average over strings, hence the worst case, is at most $4^q2^r/8^r=4^{q-r}$.

**One qutrit.** For two slots use $64$ branches $K_{ab}=(I-P_a\otimes P_b)/\sqrt{48}$ into a three-dimensional memory; $\sum_{a,b}K_{ab}^*K_{ab}=(64-16)I/48=I$. The true state $|x\rangle|y\rangle$ is kept unchanged exactly when $a=\bar x$ or $b=\bar y$, in $8+8-1=15$ branches of probability $1/48$ each. In such a branch every other candidate of the same axes has zero amplitude, so projecting on the candidates after the slots arrive never errs: success $15/48=5/16$. Guessing axes for the remaining $r-2$ frames gives $5/4^r$.

For the upper bound fix one Kraus operator, $M=K^*K$ of rank at most $3$. For each choice of axes the issued weights satisfy $\sum_xc_xP_x\preceq M$, and only rays inside $V=\operatorname{ran}M$ count; compressing $M$ to their span keeps this and does not raise the trace. It suffices to show that the total over all choices of axes is at most $5\operatorname{tr}M$. Two facts: two product rays that differ in at least two positions span a plane containing no other product ray (across a cut between two differing positions every other combination has Schmidt rank $2$), so a plane with three product rays fixes all positions but one; and the fibres $V_a$ at a varying position behave as in the lemma. Then:

* If every fibre $V_a$ has dimension at most $1$, the rays in $V$ are at most one per label $a$ and their projectors sum to at most $\sum_aP_a\otimes I=4I$.
* Otherwise some $V_a$ is a plane and $V$ projects onto a line in $\psi_a^\perp\otimes(\cdot)$, so every ray with another first label has the same tail $v$. With one such label, the plane holds either a single-slot fibre (sum $4I$) or at most two rays, plus one point: at most $5I$. With two or more, $\mathbb C^2\otimes v\subseteq V$ and $v\in V_a$; if $V_a$ holds at most two rays the sum is again at most $4I+I$.
* The remaining case, after removing fixed positions, is $V=\operatorname{span}\{|00\rangle,|01\rangle,|10\rangle\}$, two fibres through one marker $|0\rangle$ in each of two positions. The best total over choices of axes is a concave function of $M$ invariant under the threefold rotations about $|0\rangle$ in each position and the swap, so one may take $M=\operatorname{diag}(t,s,s)$, $t+2s=1$. Both designated axes give at most $\operatorname{tr}M=1$. Each of the six choices with exactly one designated axis has its candidates in one fibre, where $M$ has off-diagonal modulus $\sqrt2|t-s|/3$ in the candidate basis (the squared overlaps are $1/3$ and $2/3$), so its total is at most $t+s-2\sqrt2|t-s|/3\le2/3$. The other nine choices have no candidate in $V$. The total is at most $1+6\cdot\frac23=5$.

In every case the sum is at most $5\operatorname{tr}M$; summing over branches gives $5\cdot2^r$, and dividing by $8^r$ gives $5/4^r$. For two frames this yields $1/16,1/4,5/16,1$ for memory of dimension $1,2,3,4$.

## What the program checks

`row-marker-certificates.py` needs python-flint 0.9.0 and runs in about ten seconds. It checks the marker identities and the exclusion probabilities $d_H/12$; enumerates the $393$ straddling records and confirms $60$ for cube markers, $385$ as the maximum over all qubit orthogonality patterns, $393$ for the qutrit rule and for two different qubit rules, and that $(0,2),(0,7),(2,7)$ are forced; checks the value $1/3$; verifies with 120-bit complex balls that the $64$ qutrit branches are complete and give every true pair success $15/48$ with no amplitude on the wrong candidates; and checks the two scalar inequalities used in the upper bounds.
