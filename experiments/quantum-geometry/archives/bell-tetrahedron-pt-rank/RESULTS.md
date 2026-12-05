# §13.2.1 quantitative verification

## Bell-diagonal geometry

Use $ \rho(\mathbf t)=(I_4+\sum_{j=1}^3t_j\,\sigma_j\otimes\sigma_j)/4$. In Bell order $(\Phi^+,\Phi^-,\Psi^+,\Psi^-)$, its spectrum is
$$
\frac14(1+t_1-t_2+t_3,\ 1-t_1+t_2+t_3,\ 1+t_1+t_2-t_3,\ 1-t_1-t_2-t_3).
$$
The four corresponding sign vectors $v$ are the vertices of $\mathcal T$. Indeed $1+v\cdot\mathbf t\ge0$ are the four faces, and the four eigenvalues are barycentric coordinates because $\sum_v v=0$ and $\sum_v vv^{\mathsf T}=4I_3$. Partial transpose on the first qubit sends $t_2$ to $-t_2$ because $\sigma_Y^\mathsf T=-\sigma_Y$. The original and reflected sign vectors exhaust all eight sign triples. Their joint inequalities are equivalent to $\sum |t_i|\le1$.

The axis vertices $\pm e_j$ represent equal mixtures of the two aligned or antialigned product eigenstates of $\sigma_j$. Convexity gives separability throughout the octahedron. Positivity under partial transpose is necessary for separability and excludes all four remaining corners. The Bell simplex determinant has absolute value $16$, giving volume $8/3$. The eight octahedral orthants have volume $1/6$ each, giving $4/3$. Each corner is cut off by $\lambda_v=1/2$ through the three incident edge midpoints, so it is a homothetic copy of the Bell simplex at linear scale $1/2$ and has volume $1/3$.

The reflected spectrum is the multiset $\{1/2-\lambda_i\}$. Hence $\lambda_{\min}(\rho^{T_A})=1/2-\lambda_{\max}$ throughout $\mathcal T$. At most one eigenvalue is negative, so $\mathcal N=\max(0,\lambda_{\max}-1/2)$. Spin flip fixes $\rho$ because it fixes each Bell projector. Thus $R=\sqrt{\sqrt\rho\,\widetilde\rho\,\sqrt\rho}=\rho$ and Wootters' formula gives $C=\max(0,2\lambda_{\max}-1)=2\mathcal N$.

### CHSH-violating volume

Write $M_{\rm CHSH}$ for the sum of the two largest squared magnitudes of the $t_i$, so the maximal spin CHSH value is $2\sqrt{M_{\rm CHSH}}$. The octahedron has $M_{\rm CHSH}\le(\sum|t_i|)^2\le1$. The four open corners each lie in their vertex sign orthant, since $\mathbf t$ is strictly between the Bell vertex and its plane of edge midpoints, whose coordinates have the vertex signs or are zero. Permutations and even sign flips preserve the Bell tetrahedron and the CHSH condition.

In the corner of $\Phi^+$, put $\mathbf t=(x,-y,z)$ and take the ordered sector $x\ge y\ge z\ge0$. The four face inequalities are
$$
1+x+y+z\ge0,\quad 1-x-y+z\ge0,\quad 1+x-y-z\ge0,\quad 1-x+y-z\ge0.
$$
The first, third and fourth left-hand sides exceed the second by the nonnegative quantities $2(x+y),2(x-z),2(y-z)$, respectively. Thus the second supplies the active lower bound $z\ge x+y-1$. Violation means $x^2+y^2>1$, which implies $x+y>1$. The interval $[x+y-1,y]$ is nonempty precisely for $x\le1$. Accordingly, up to boundary sets of Euclidean volume zero,
$$
V_{\rm CHSH}
=4\cdot6\int_{1/\sqrt2}^1\int_{\sqrt{1-x^2}}^x (1-x)\,dy\,dx
=4+4\sqrt2-3\pi.
$$
The one-corner cap has volume $1+\sqrt2-3\pi/4$. The independent quadrature reverses the order of the two planar integrations, yielding
$$
12\left[\int_0^{1/\sqrt2}(1-\sqrt{1-y^2})^2\,dy+
\int_{1/\sqrt2}^1(1-y)^2\,dy\right].
$$
The Python script evaluates this expression both by mpmath quadrature and by Arb complex integration of analytic integrands after $y=\sin\theta$ on the first segment.

| Region | Fraction of $\mathcal T$ | Approximate fraction |
| --- | --- | --- |
| Separable | $1/2$ | 0.5000000000000000 |
| Entangled, CHSH-local | $9\pi/8-1-3\sqrt2/2$ | 0.4129713917288748 |
| CHSH-violating | $3/2+3\sqrt2/2-9\pi/8$ | 0.0870286082711252 |

The closed-form volume bounds below are decimal Arb ball displays. The replay compares exact dyadic endpoints of the underlying balls.

- 256 bits: $[0.232076288723000479818824747000283661687179303382474829781885175039480694990\ \pm 3.77\times10^{-76}]$.
- 320 bits: $[0.2320762887230004798188247470002836616871793033824748297818851750394806949898011595174456612842\ \pm 3.01\times10^{-95}]$.

Python scans the full integer cube and filters by all four faces. Lean counts each integer $z$ interval by clipping it with the octahedron and the three CHSH inequalities. It uses $x\ge y\ge0$ with weights for sign and exchange symmetry. Flipping either of $x,y$ together with $z$ preserves all categories. Both methods include the boundary in the relevant non-strict region.

| Denominator $N$ | Total | Separable | Entangled, CHSH-local | CHSH-violating |
| ---: | ---: | ---: | ---: | ---: |
| 12 | 5,225 | 2,625 | 1,900 | 700 |
| 24 | 39,249 | 19,649 | 15,416 | 4,184 |

### Werner line

For $\mathbf t=(-p,-p,-p)$, $\rho_W=(1-p)I_4/4+p\,|\Psi^-\rangle\langle\Psi^-|$ has eigenvalues $(1+3p)/4$ and $(1-p)/4$ three times. Thus its physical range is $[-1/3,1]$. The partial transpose has eigenvalues $(1-3p)/4$ and $(1+p)/4$ three times. Separability holds through $p=1/3$, and CHSH violation starts strictly above $1/\sqrt2$ because $M_{\rm CHSH}=2p^2$. The entangled CHSH-local interval is $(1/3,1/\sqrt2]$.

| $p$ | $M_{\rm CHSH}$ | $S_{\max}$ | PPT | CHSH violation |
| --- | --- | --- | --- | --- |
| $1/3$ | $2/9$ | $2\sqrt2/3$ | yes | no |
| $1/2$ | $1/2$ | $\sqrt2$ | no | no |
| $7/10$ | $49/50$ | $7\sqrt2/5$ | no | no |
| $5/7$ | $50/49$ | $10\sqrt2/7$ | no | yes |

## Pure-state Pythagorean identity

For an amplitude matrix $A=(c_{ij})$, use $\lVert A\rVert_F^2=1$. Summing computational-basis entries gives $\rho_A=AA^*$, $\rho_B=A^\mathsf T\overline A$. Each marginal has trace one and determinant $|\det A|^2$, so both spectra are $(1\pm\sqrt{1-C^2})/2$ with $C=2|\det A|$. The spin-flip overlap has absolute value $2|\det A|$, giving the same pure-state concurrence. Since a Bloch marginal has determinant $(1-\lVert \mathbf r\rVert^2)/4$, both squared Bloch lengths equal $1-C^2$.

The sixteen two-qubit Pauli products have squared Hilbert–Schmidt norm $4$ and are pairwise orthogonal. Therefore $4\operatorname{Tr}(\rho^2)=1+\lVert \mathbf r\rVert^2+\lVert \mathbf s\rVert^2+\lVert T\rVert_F^2$. Global purity gives $\lVert T\rVert_F^2=1+2C^2$. The singular value decomposition of $A$ supplies local unitaries that take the state to $u|00\rangle+v|11\rangle$, $u,v\ge0$, $u^2+v^2=1$. In that basis $T=\operatorname{diag}(2uv,-2uv,1)$. Local unitaries induce real orthogonal rotations on the Pauli coordinates, preserving the singular values of $T$. These are $(1,C,C)$, and the eigenvalues of $T^\mathsf TT$ are $(1,C^2,C^2)$. The Horodecki criterion gives $S_{\max}=2\sqrt{1+C^2}$, so every entangled two-qubit pure state violates CHSH.

For $d=a^2+b^2$, the scaled density $d\rho$ has only its $00,11$ principal block nonzero, namely $\left(\begin{smallmatrix}a^2&ab\\ab&b^2\end{smallmatrix}\right)$. After partial transpose the $ab$ entries move to the $01,10$ block and give eigenvalues $\pm ab/d$, together with $a^2/d,b^2/d$.

| $(a,b)$ | Common Bloch length | $C$ | $\lVert T\rVert_F^2$ | PT eigenvalues | $S_{\max}$ |
| --- | --- | --- | --- | --- | --- |
| $(1,0)$ | $1$ | $0$ | $1$ | $1,0,0,0$ | $2$ |
| $(2,1)$ | $3/5$ | $4/5$ | $57/25$ | $4/5,1/5,\pm2/5$ | $2\sqrt{41}/5$ |
| $(3,2)$ | $5/13$ | $12/13$ | $457/169$ | $9/13,4/13,\pm6/13$ | $2\sqrt{313}/13$ |
| $(4,3)$ | $7/25$ | $24/25$ | $1777/625$ | $16/25,9/25,\pm12/25$ | $2\sqrt{1201}/25$ |
| $(1,1)$ | $0$ | $1$ | $3$ | $1/2,1/2,\pm1/2$ | $2\sqrt2$ |

## Partial-transpose ranks

Write $S=A_1\otimes B_1+A_2\otimes B_2$ and use $(v,h)$ for the vertical and horizontal concatenation ranks. For the higher-rank H example, use $A_1=B_1=\binom{I_2}{0_2}$, $A_2=B_2=\binom{0_2}{I_2}$. Their disjoint supports give linear independence. If either coefficient pair is dependent, the sum collapses to one Kronecker product, so ordinary partial transpose preserves its rank. With at least one nonzero dependent pair, its equal nonzero $v,h$ make both right-hand branches of the biconditional false. The left-hand equality holds exactly when the collapsed product vanishes.

| Witness | $(v_A,h_A)$ | $(v_B,h_B)$ | $\operatorname{rank} S\to\operatorname{rank} S^{T_1}$ |
| --- | --- | --- | --- |
| H, standard columns | $(1,2)$ | $(1,2)$ | $1\to2$ |
| H, stacked identity blocks | $(2,4)$ | $(2,4)$ | $4\to8$ |
| V, standard rows | $(2,1)$ | $(2,1)$ | $1\to2$ |
| H/V, columns and rows | $(1,2)$ | $(2,1)$ | $2\to1$ |
| $A=(e_1,2e_1), B=(e_1,e_2)$ | $(1,1)$ | $(1,2)$ | $1\to1$ |
| $A=(2e_1,e_1), B=(e_1,-2e_1)$ | $(1,1)$ | $(1,1)$ | $0\to0$ |

The last row has four nonzero factors and makes $0=2\cdot0$ true with both right-hand branches false. For $k\ge1$, $\sum_{j=1}^ke_j\otimes e_j$ is a nonzero column of rank one. Its first-factor partial transpose is $I_k$, giving $1\to k$. For the Bell **density**, the four-term expansion $2\rho_{\Phi^+}=\sum_{i,j=0}^1 E_{ij}\otimes E_{ij}$ has rank one and transposes to the swap matrix of rank four.

For a Gaussian-integer separation use
$$
A_1=I_2,\quad A_2=\operatorname{diag}(i,2i),\quad
B_1=\operatorname{diag}(1,2),\quad B_2=iI_2.
$$
The two transformed matrices have diagonals $(0,1,-1,0)$ under ordinary transpose and $(2,3,3,4)$ under conjugate transpose on the first factor. Their ranks are $2$ and $4$. Both pairs are $\mathbb C$-linearly independent. The sparse choice $A_1=B_1=I_2,\ A_2=B_2=\operatorname{diag}(i,0)$ gives $3$ versus $4$. These dimensions are minimal. If either pair consists of independent vectors or covectors, an invertible change of basis sends it to the first two standard columns or rows. The resulting block concatenation has rank determined by horizontal or vertical block rank of the other pair, which is unchanged by conjugating both factors of that pair. Conjugating the vector or covector pair itself preserves independence and admits the same standardization. A scalar pair is dependent.

## Eight states in common coordinates

The two Bloch lengths agree in all eight examples. Negativity is $C/2$ for these rows. The replay also records the full PT spectrum for each row.

| State | Common Bloch length | $\operatorname{Tr}\rho^2$ | $\lVert T\rVert_F^2$ | $C$ | $\lambda_{\min}(\rho^{T_A})$ | Rank transition | $M_{\rm CHSH}$ | $S_{\max}$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $\lvert00\rangle$ | $1$ | $1$ | $1$ | $0$ | $0$ | $1\to1$ | $1$ | $2$ |
| $\rho_{\rm cl}$ | $0$ | $1/2$ | $1$ | $0$ | $0$ | $2\to2$ | $1$ | $2$ |
| $I_4/4$ | $0$ | $1/4$ | $0$ | $0$ | $1/4$ | $4\to4$ | $0$ | $0$ |
| $\rho_W(1/3)$ | $0$ | $1/3$ | $1/3$ | $0$ | $0$ | $4\to3$ | $2/9$ | $2\sqrt2/3$ |
| $\rho_W(1/2)$ | $0$ | $7/16$ | $3/4$ | $1/4$ | $-1/8$ | $4\to4$ | $1/2$ | $\sqrt2$ |
| $\rho_W(7/10)$ | $0$ | $247/400$ | $147/100$ | $11/20$ | $-11/40$ | $4\to4$ | $49/50$ | $7\sqrt2/5$ |
| $\lvert\psi_{2,1}\rangle$ | $3/5$ | $1$ | $57/25$ | $4/5$ | $-2/5$ | $1\to4$ | $41/25$ | $2\sqrt{41}/5$ |
| $\lvert\Phi^+\rangle$ | $0$ | $1$ | $3$ | $1$ | $-1/2$ | $1\to4$ | $2$ | $2\sqrt2$ |

The exact data and matrix coefficients are evaluated with Arb at 256 and 320 bits. All non-point 320-bit balls lie in the strict interior of their 256-bit counterparts. Exact dyadic point balls coincide. Complex matrix entries are checked componentwise.

## Replay

Run `bash replay.sh` from the source bundle. `CYCLE22_PYTHON` and `CYCLE22_LEAN` can point to alternate installs with the specified versions. The script regenerates the Python transcript, the Lean transcript and the SHA-256 manifest from the six source files.

The Lean 4.35.0 certificate uses implicit Init and `by decide +kernel`. Its terminal theorem covers both censuses, all four Werner witnesses, the Bell polynomial coefficients and reflection, the five scaled pure-state matrices and their PT characteristic coefficients, and the integer and Gaussian-integer rank witnesses. In the rank checker, a nonzero pivot scales each remaining row by that pivot, clears its column and contributes one to the rank. These row operations preserve rank over $\mathbb Q(i)$. The terminal theorem kernel-checks the finite computations of that routine. The symbolic volume integration and unrestricted pure-state identities have the written derivations and the SymPy/Arb replay above.
