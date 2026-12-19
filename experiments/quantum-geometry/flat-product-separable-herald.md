# Exact singlet success with a separable instrument

One copy of the canonical normalized five-by-five octonion Gram admits a complete separable instrument that heralds the two-qubit singlet with probability $2101/3275$. Its eight success maps and its failure maps are all products after refining their flags. Finite fixed local instruments and one-way local communication have sharp rate $16/25$ on the same input. For complete separable instruments the rate lies in $[2101/3275,672249354182/10^{12})$. The positive semidefinite witness below also gives $56/75$ as an upper bound under the sole joint success-effect constraint. [Canonical Gram and local-instrument bound](flat-product-fixed-herald-singlet.md)

## Branch constraints

Put $H=\operatorname{span}_{\mathbb C}(e_0,\ldots,e_3)$, $e=e_4$, $P=P_H$, and let $K=\operatorname{diag}(1,-1,-1,-1,-1)$. Denote complex-linear quaternion conjugation by $\widetilde u$ and write $n(u)=u\widetilde u$ for its scalar quadratic form. This conjugation is complex-linear. The column and matrix adjoints below use the Hermitian inner product. The pinned table gives the formula
$$
 (u+\alpha e)(v+\beta e)=uv-\alpha\beta\,1+(\beta u+\alpha\widetilde v)e .
$$

A positive separable success output supported on the singlet line has each positive Kraus term supported on the same line, by positivity. For the upper bound it suffices that each branch before local output correction is pure and maximally entangled. The rank of each local adjoint is two by Schmidt rank. The four products of its columns span one line, since their Gram is the success output multiplied by $25$. If exactly one local range is contained in $H$, its two independent columns give independent $He$ projections upon multiplication with a column having a fifth component on the other side. Thus the branch must use $H$ on both sides or the fifth coordinate on both sides.

In the mixed case choose local orthonormal **output** bases so that the input columns are $(x,u+\alpha e)$ and $(y,v+\beta e)$, with $x,y\in H$ and $\alpha\beta\ne0$. The product $x(v+\beta e)$ has nonzero $He$ projection. The product $xy$ lies in $H$ and must vanish since it lies on the same line. Both output marginals are scalar identities. The vanishing $00$ diagonal therefore forces the $11$ diagonal to vanish, while $01$ and $10$ are positive and equal. The $11$ product gives
$$
 v=-\frac{\beta}{\alpha}\widetilde u,\qquad n(u)=-\alpha^2 .
$$
Write $a_1 b_0=\omega a_0 b_1$, with $|\omega|=1$ from the equal diagonal weights. Comparing their $He$ components gives $\widetilde y=\omega(\beta/\alpha)x$, so $xy=0$ gives $n(x)=0$. Comparing their $H$ components gives $u\widetilde x+x\widetilde u=0$. The converse follows by substitution. With $x\ne0$ and $\alpha\beta\ne0$, these constraints give two products on the same line with equal nonzero norm and zero diagonal products, so a local phase correction yields the singlet.

Conjugate Bob's **input effect** by $K$, a unitary coordinate change preserving the effect budget. For the mixed branch set $t=|\beta/\alpha|^2$, $a=|\alpha|^2$, and $F=xx^\dagger+(u+\alpha e)(u+\alpha e)^\dagger$. The transformed product effect and branch probability then obey
$$
 \widehat E=tF\otimes F,\qquad
 25p=2t\big(\|x\widetilde u\|^2+a\|x\|^2\big).
$$

## Rational dual certificate

In the transformed coordinates let $P_+$ project onto the four orthonormal vectors $(e_i\otimes e+e\otimes e_i)/\sqrt 2$ for $0\le i<4$. The raw witness
$$
 D=P\otimes P+\frac23 P_+
$$
is positive semidefinite and has trace $56/3$. The witness on the original coordinates is $(I_5\otimes K)D(I_5\otimes K)/25$, with rational entries and trace $56/75$.

For a pure $H$ branch first choose local output bases giving a singlet. With $Q(x,y)=\|G(x\otimes y)\|^2$, the table identity $G^\dagger G+(G^\dagger G)^\Gamma=2I_{25}$ gives $Q(x,y)\le 2\|x\|^2\|y\|^2$. The two off-diagonal output cells have diagonal weights $p/2$, so $25p\le 4\min(\|A_0\|^2\|B_1\|^2,\|A_1\|^2\|B_0\|^2)$. This is at most $\operatorname{tr}(AA^\dagger)\operatorname{tr}(BB^\dagger)=\operatorname{tr}(D\widehat E)$, using the geometric mean followed by the arithmetic mean on each wing.

For the mixed branch use the quaternion matrix representation
$$
 q\longmapsto
 \begin{pmatrix}q_0+i q_1&q_2+i q_3\\-q_2+i q_3&q_0-i q_1\end{pmatrix},
$$
which takes quaternion conjugation to adjugation and the Hermitian norm to the Frobenius norm divided by $\sqrt2$. Write $X=\|x\|^2$. Independent special unitary multiplications on the left and right put the rank-one $x$ in the form $\operatorname{diag}(0,\sqrt{2X})$. These rotations preserve $n(u)=\det u$ and the scalar polarization of the determinant. They preserve the norm of $x\widetilde u$ because its matrix transforms by unitary conjugation on the left index. The constraint $x\widetilde u+u\widetilde x=0$ makes the upper left entry of the rotated $u$ zero. Thus its matrix is $\begin{pmatrix}0&b\\c&d\end{pmatrix}$, with $bc=\alpha^2$. Set $B_0=|b|^2/2$, $C_0=|c|^2/2$, $D_0=|d|^2/2$, and $Y=B_0+C_0+D_0=\|u\|^2$. Then
$$
 a^2=4B_0C_0,\qquad \|x\widetilde u\|^2=2XC_0,\qquad
 \operatorname{tr}(D\widehat E)/t=(X+Y)^2+\tfrac23 a(X+2Y).
$$
The last formula follows from $\operatorname{tr}(P_+(F\otimes F))=a(X+2Y)$, where the cross-block term contributes $a\|u\|^2$. The difference from $25p/t=2X(2C_0+a)$ increases with $D_0$. At $D_0=0$ it equals
$$
 \left(X+B_0-C_0-\tfrac23 a\right)^2+\tfrac59 a^2+\tfrac83 a B_0\ \ge 0.
$$
This proves the branch inequality over the continuous parameter domain. Zero-probability branches satisfy it by positivity. Summing the branch inequalities and using the sole joint budget gives the asserted upper bound.

## Counterexample and feasible packing

Use the three orthonormal quaternion vectors
$$
 x=(e_0+i e_1)/\sqrt2,\qquad
 \eta=(-e_2-i e_3)/\sqrt2,\qquad
 \zeta=(e_2-i e_3)/\sqrt2 .
$$
Take $\epsilon=1/32$, $\theta\in\{i,-i\}$, and $\sigma\in\{+1,-1\}$. Set $u_\theta=\eta+\theta\epsilon\zeta$ and $\alpha_{\theta,\sigma}=\sigma(1+\theta)/(4\sqrt2)$. Use the column map $A=(x,u_\theta+\alpha_{\theta,\sigma}e)$ and $B=KA$ for each of the four choices. The $\sqrt2$ denominators are common to the two columns on each wing, and the Gram and effect matrices are Gaussian rational. The constraints above hold because the two off-diagonal matrix entries of $u_\theta$ have product $2\theta\epsilon=\alpha_{\theta,\sigma}^2$. Each branch gives a singlet with raw output trace $33/8$ before effect scaling. Its four-plane projection evaluates to $(2+\epsilon^2)^2=4198401/1048576<33/8$. Scaling the product effect by $1/4$ gives a feasible single branch with $\operatorname{tr}((P\otimes P)E)<25p$ and $p=33/800$.

For the packing, let $P_1$ project onto $(x,\eta)$ and $P_0=P-P_1$ onto $(\overline x,\zeta)$. With $K$ applied on Bob's wing, equal indices give the singlet and opposite indices give $(|00\rangle-|11\rangle)/\sqrt2$, each with raw output trace $4$. The replay checks all four Grams. In the opposite case, Bob's Pauli $X$ sends the output to the singlet. Set $\delta=2\epsilon^2$. Give these four effects weight $1-\delta$ each and subtract $1/2$ from the weight of $P_1\otimes P_1$. Give the four mixed effects weight $1/8$ each. These positive weights are implemented by multiplying one local Kraus map of each branch by the square root of its weight.

For an analytic effect check, put $R=P_1\otimes P_1$ and let $M$ be the average of the four transformed mixed effects. The total transformed effect is $(1-\delta)P\otimes P+(M-R)/2$. Averaging over the sign $\sigma$ eliminates the blocks between the even and odd fifth-coordinate sectors. In the $HH$ block, put $Z=\zeta\zeta^\dagger$ and $L=i(\zeta\eta^\dagger-\eta\zeta^\dagger)$. The average is $(P_1+\epsilon^2Z)^{\otimes 2}+\epsilon^2 L\otimes L$. Its difference from $R$ has operator norm at most $2\epsilon^2$ by $P_1 Z=0$ and $\|L\|=1$. The $ee$ block is $4\epsilon^2$ and the $HH$-to-$ee$ block has norm $2\sqrt2\epsilon^2$, from $2\epsilon^2(\eta\otimes\zeta+\zeta\otimes\eta)$. The even block of the residual therefore has diagonal lower bounds $\epsilon^2 I$ and $1-2\epsilon^2$, and off-diagonal norm at most $\sqrt2\epsilon^2$. This residual is positive definite by the Schur complement. In the odd sector each mixed effect has operator norm at most $4\epsilon(1+\epsilon^2)$. Its two diagonal blocks have norm at most $2\epsilon(1+\epsilon^2)$ each and its off-diagonal block has the same bound. Thus the odd block of the total effect has norm at most $2\epsilon(1+\epsilon^2)<1$. The replay also checks positive definiteness by 25 exact Schur pivots. The total success probability is
$$
 \frac{16(1-\delta)+2\epsilon}{25}=\frac{513}{800}.
$$

## Separable completion

The residual $I-E$ of the eight success effects also admits a product decomposition. Work in the transformed product basis $(\overline x,x,\eta,\zeta,e)$ on both sides. The replay computes all entries in this basis. Its six pairs of off-diagonal entries are listed below, with basis indices $0$ through $4$.

For a coherence $c$ between $(i,j)$ and $(k,\ell)$ with $i\ne k$ and $j\ne\ell$, choose positive diagonal weights $a,b,a',b'$ for $(i,j),(k,\ell),(i,\ell),(k,j)$ with $ab=a'b'=c^2$. Average the projectors of the following four unnormalized product vectors for $\omega\in\{1,i,-1,-i\}$.

$$
 \bigl(\sqrt a\,e_i+\omega\sqrt{b'}\,e_k\bigr)
 \otimes
 \bigl(e_j+\overline\omega\,\operatorname{sgn}(c)\sqrt{a'/a}\,e_\ell\bigr).
$$

The average leaves exactly the coherence $c$ and its adjoint together with the four stated diagonal weights. Use these choices for the residual.

| First index pair | Second index pair | $c$ | $a$ | $b$ | $a'$ | $b'$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| $(2,2)$ | $(3,3)$ | $1/2048$ | $3/8192$ | $1/1536$ | $1/2048$ | $1/2048$ |
| $(2,3)$ | $(3,2)$ | $-1/2048$ | $1/2048$ | $1/2048$ | $3/8192$ | $1/1536$ |
| $(2,3)$ | $(4,4)$ | $-1/1024$ | $1/2048$ | $1/512$ | $1/1024$ | $1/1024$ |
| $(3,2)$ | $(4,4)$ | $-1/1024$ | $1/2048$ | $1/512$ | $1/1024$ | $1/1024$ |
| $(2,4)$ | $(4,2)$ | $-1/32$ | $1/32$ | $1/32$ | $5/4096$ | $4/5$ |
| $(3,4)$ | $(4,3)$ | $-1/32768$ | $1/32768$ | $1/32768$ | $1/32768$ | $1/32768$ |

Subtracting these six averages from $I-E$ leaves a diagonal matrix with nonnegative entries, verified by the replay with exact rational arithmetic. Each remaining diagonal term is itself a product projector with nonnegative weight. Each product vector in the decomposition gives a product Kraus map to the fixed product failure state by taking its adjoint and preparing the two local output basis vectors. Undoing Bob's coordinate change by $K$ preserves this product form. Together with the eight successful maps this gives a trace-preserving separable instrument, with success probability $513/800$.

## A higher-rate complete packing

Use the same four quaternion-plane branches and corrections. For the four mixed branches take
$$
 q=\frac5{131},\qquad
 u_\theta=\eta+\theta q\zeta,\qquad
 \alpha_{\theta,\sigma}=\sigma(1+\theta)\sqrt q
 \quad(\theta\in\{i,-i\},\,\sigma\in\{1,-1\}).
$$
The adjoint column maps before weighting are $A=(x,u_\theta+\alpha_{\theta,\sigma}e)$ and $B=KA$. In the quaternion matrix coordinates of the branch constraints, $x=\operatorname{diag}(0,\sqrt2)$ and $u_\theta$ has off-diagonal entries $\sqrt2\,\theta q$ and $\sqrt2$. The determinant and adjugate give $n(x)=0$, $n(u_\theta)=-2\theta q=-\alpha_{\theta,\sigma}^2$, and $x\widetilde u_\theta+u_\theta\widetilde x=0$. The two off-diagonal products are opposite, each with squared norm $2+2q$, so the raw singlet trace is $4(1+q)$. Use the scaled column maps $A/2$ and $KA/\sqrt2$ to give weight $1/8$ to each mixed effect. Both are contractions because the largest unscaled local eigenvalue is $(1+q)^2$.

Put $v=q^2$, $k=131/80$, and $\delta=kv$. Give each plane branch weight $1-\delta$, with $1/2$ subtracted for the $(1,1)$ branch. Averaging the mixed effects over $\sigma$ cancels the odd powers of $\sqrt q$. Use the same six rectangles and corner order as above, with
$$
 z=\frac1{410},\qquad s=\frac1{10^6},\qquad
 a=\frac1{2(k-v/2-z)}+s,\qquad b=k-\frac32-s,\qquad c=k-2a-s.
$$

| Rectangle in the order above | Coherence | Four diagonal weights |
| --- | ---: | --- |
| 1 | $v/2$ | $av,\ v/(4a),\ v/2,\ v/2$ |
| 2 | $-v/2$ | $v/2,\ v/2,\ av,\ v/(4a)$ |
| 3 and 4 | $-v$ | $bv,\ v/b,\ v,\ v$ |
| 5 | $-q$ | $q,\ q,\ cv,\ 1/c$ |
| 6 | $-q^3$ | $q^3,\ q^3,\ zv,\ v^2/z$ |

The replay computes the four mixed output Grams from the signed table by exact even-polynomial interpolation at $\sqrt{2q}$. It then constructs the success-effect sum and subtracts the six averages from its complement. All 600 off-diagonal entries vanish, and the 25 diagonal entries have positive minimum $1/686440000$. The four phases and the diagonal remainder give 49 product maps to the product failure state. The eight successful maps have total probability
$$
 p=\frac{16(1-\delta)+2q}{25}=\frac{2101}{3275}.
$$
At the specified $k$, the quadratic rate is largest at $q=1/(16k)=5/131$. The displayed rectangle weights verify completeness there.

## A strict upper bound for complete separable instruments

In Bob's changed coordinates, write $C'=(I\otimes K) C (I\otimes K)$ and $X=(2I-C')/25$ for the partial transpose of the normalized input. Identify a vector on the two input wings with its $5\times5$ coefficient matrix. This identification preserves the Frobenius norm and identifies Schmidt rank with matrix rank.

The eight signed rows defining $C'$, reshaped as matrices, are mutually orthogonal. The first is $I_5$ and the other seven are skew-symmetric under ordinary transpose. Their squared norms are $5,4,4,4,2,2,2,2$, respectively. Denote the normalized scalar row by $w_0=\operatorname{vec}(I_5)/\sqrt5$ and the next three by $w_1,w_2,w_3$. If $P_+$ is the projector onto the orthogonal complement of all eight rows, the positive and negative parts of $X=X_+-X_-$ are
$$
 X_+=\tfrac{2}{25}P_+,\qquad
 X_-=\tfrac{3}{25}|w_0\rangle\langle w_0|
    +\tfrac{2}{25}\sum_{k=1}^3 |w_k\rangle\langle w_k|.
$$
The other four signed rows span $\ker X$.

## Trace-norm equality and the rank constraint

Refine a complete separable instrument by product Kraus terms. Every successful refined output remains an unnormalized singlet by positivity and support on the common line. Transposing Bob's input and output replaces each Bob Kraus factor by its coordinate conjugate. If $L_j$ is the resulting product Kraus map composed on the right with $U$, completeness gives $\sum_j L_j^\dagger L_j=I$. For the singlet output let $v=(|00\rangle+|11\rangle)/\sqrt2$, the unit negative eigenvector after partial transposition. Put $z_j=L_j^\dagger v$ on success branches and set $T=\sum_{\rm succ}|z_j\rangle\langle z_j|$. Each $z_j$ has Schmidt rank at most two. Since $|v\rangle\langle v|\preceq I$, one has $0\preceq T\preceq I$. The negative eigenvalue of the partial transpose of a normalized singlet is $-1/2$, so
$$
 \frac p2=\operatorname{tr}\bigl(T(X_- - X_+)\bigr),\qquad
 \frac{9}{25}-\frac p2
    =\operatorname{tr}((I-T)X_-)+\operatorname{tr}(T X_+).
$$
The two terms on the right are nonnegative. ### Rank two forces leakage

For any rank-at-most-two coefficient matrix $M$, write $M=s I_5+Q+R$ for its orthogonal decomposition into the scalar row, the seven skew rows, and the positive subspace, respectively. Put $S=(M+M^{\mathsf T})/2$ and $q=|\langle w_0,\operatorname{vec}(M)\rangle|^2=5|s|^2$. The projector onto $\operatorname{im} S$ gives $|\operatorname{tr}S|^2\le4\|S\|_F^2$ by Frobenius Cauchy–Schwarz and $\operatorname{rank}S\le4$. Since $S=sI_5+\operatorname{Sym}R$, with the summands orthogonal, this yields
$$
 \|R\|_F^2\ge\|S\|_F^2-q
 \ge |\operatorname{tr} M|^2/4-q=q/4.
$$
This coefficient is sharp on the rank-two class. Let $P_H=\operatorname{diag}(1,1,1,1,0)$ and let $J$ be the signed row for quaternion output $e_1$ in the conjugated coordinates. The table gives $J^2=-P_H$ and $P_HJ=JP_H=J$. Hence $M=P_H+iJ$ satisfies $M^2=2M$ and $\operatorname{tr}M=4$, so has rank two. Its positive part in the orthogonal decomposition is $R=P_H-\tfrac45 I_5$, with $\|R\|_F^2=4/5=q/4$.

Multiplication by $2/25$ gives $\langle z,X_+z\rangle\ge |\langle w_0,z\rangle|^2/50$ on each success vector. Define the positive operator $Y=X_--|w_0\rangle\langle w_0|/50$. Summation gives $p/2\le\operatorname{tr}(TY)\le\operatorname{tr}Y=17/50$. For the subcollection of successes with both local adjoint ranges in $H=\operatorname{span}_{\mathbb C}(e_0,\ldots,e_3)$, use its partial sum $T_H\preceq P_H\otimes P_H$. The three imaginary negative rows are fully supported there and the scalar row has squared projected norm $4/5$. Therefore the total mass of that subcollection satisfies $p_H/2\le (2/25)3+(1/10)(4/5)=8/25$. The fixed local construction at #2583 attains $p_H=16/25$ in a complete instrument.

### Equality would contradict the four-plane bound

If a rank-at-most-two $M$ with $s\ne0$ saturates the leakage inequality, every inequality in its derivation is an equality. In particular $R$ is symmetric, $\operatorname{rank}S=4$, and equality in Frobenius Cauchy–Schwarz gives $S=cB$, where $c\ne0$ and $B$ is the Hermitian projector onto $\operatorname{im}S$. Symmetry forces $B$ to be real, so $B=I_5-uu^{\mathsf T}$ for a real unit vector $u$. Write $M/c=B+D$, with $D$ in the span of the seven skew rows. The rank of $S$ forces $\operatorname{im} M+\operatorname{im}M^{\mathsf T}=\operatorname{im}S$, so $D$ is supported on $\operatorname{im}B$. On this four-dimensional space $B+D$ and $B-D$ both have rank two, hence $D$ has two-dimensional eigenspaces for $-1$ and $+1$ which together span the space. It follows that $D^2=B$.

Relative to $H\oplus\mathbb C e_4$, the skew row span has block form $D=\begin{pmatrix}A&-b\\b^{\mathsf T}&0\end{pmatrix}$ with $A^2=-\lambda I_4$ for a complex $\lambda$, by anticommutation of the three four-plane generators. Comparing the upper block in $D^2=I_5-uu^{\mathsf T}$ gives $(-\lambda-1)I_4=bb^{\mathsf T}-u_Hu_H^{\mathsf T}$. The right side has rank at most two, so $bb^{\mathsf T}=u_Hu_H^{\mathsf T}$. The bottom diagonal gives $-b^{\mathsf T}b=\|u_H\|^2$, and taking the trace of the upper equality gives $b^{\mathsf T}b=\|u_H\|^2$. Thus $u_H=0$, $b=0$, and $M$ is supported on $H\otimes H$.

If $p=17/25$, every success vector saturates the leakage inequality and $\operatorname{tr}(TY)=\operatorname{tr}Y$. Since $Y$ has strictly positive scalar weight, the latter condition requires $\langle w_0,Tw_0\rangle=1$. Only scalar-bearing success vectors contribute to this expectation. The preceding classification puts them all in $H\otimes H$, so their partial sum is bounded by $P_H\otimes P_H$, giving $\langle w_0,Tw_0\rangle\le4/5$. This is a contradiction.

The strict inequality holds for the supremum as well. In the relaxed optimization retain $0\preceq T\preceq I$ and require $T$ to be a nonnegative sum of projectors onto unit Schmidt-rank-at-most-two vectors. This feasible set is compact. Each member has trace at most 25 and is a factor in $[0,25]$ times an element of the compact finite-dimensional convex hull of those unit projectors. The preceding exclusion of equality applies to every such sum, and the continuous linear objective attains its maximum on the compact set. Thus the supremum $p_*$ for complete separable instruments satisfies $2101/3275\le p_*<17/25$.

For one-way communication the sharper $16/25$ bound follows from the existing per-sender-flag estimate. For each sender flag $a$ the receiver may choose a fresh finite instrument with $\sum_b B_{b\mid a}B_{b\mid a}^\dagger\preceq I$. The bound $25\sum_b p_{ab}\le4\operatorname{tr}(P_H A_a A_a^\dagger)$ only uses that budget for the fixed $a$. Summing over $a$ gives $16/25$. Signed octonion conjugation relates the swapped restricted Gram to the original by local unitaries, so either wing can send. The two-success-outcome construction attains the bound with the receiver holding the final accept bit. In this schedule both wings can draw their settings independently at a prescribed later time on every trial. [Sharp finite local instruments](flat-product-fixed-herald-singlet.md)

The exact optimum of complete separable instruments and the optimal success of interactive local filtering on this input remain open. The preparation and phase-preserving transport of the two registers in the chapter's spacetime model remain open. [Chapter issue #8449](https://github.com/the-omega-institute/trureturing-books/issues/8449)

## A numerical gap for complete separable instruments

Write \(U=I\otimes K\), \(C=25\rho\), and \(X=U\rho^\Gamma U=(2I-UCU)/25\), where \(\Gamma\) transposes Bob's coordinates. Vectorize coefficient matrices in the product basis. The signed rows of the pinned multiplication Gram give the negative directions of \(X\). They are \(w_0=\operatorname{vec}(I_5)/\sqrt5\), with negative mass \(3/25\), and \(w_i=\operatorname{vec}(J_i)/2\) for the three self-dual quaternion skew matrices, with negative mass \(2/25\) each. The other four skew rows vanish on the quaternion block and belong to the kernel. If \(P_+\) projects off all eight rows, \(X_+=(2/25)P_+\).

### A quantitative rank-two constraint

For any complex matrix \(M\) of rank at most two set \(S=(M+M^{\mathsf T})/2\). Let \(E\) be the orthogonal residual of the skew part off the seven skew rows and put
\[
 \tau^2=\|S\|_{\rm F}^2-\frac{|\operatorname{tr}S|^2}{4}+\|E\|_{\rm F}^2.
\]
The symmetric part has rank at most four, so Cauchy–Schwarz on its image projector gives \(\tau^2\ge0\). Removing the scalar and skew rows gives
\(\|P_+\operatorname{vec}M\|^2=|\langle w_0,\operatorname{vec}M\rangle|^2/4+\tau^2\).
We show \(|M_{44}|\le7\tau\).

For rank \(S\le3\) this follows from \(\tau\ge\|S\|_{\rm F}/2\), and for \(\operatorname{tr}S=0\) from \(\tau\ge\|S\|_{\rm F}\). Otherwise scale to \(\operatorname{tr}S=4\). If \(P\) projects onto its image, set \(e_s=\|S-P\|_{\rm F}\), \(g_s=\|E\|_{\rm F}\). Then \(\tau^2=e_s^2+g_s^2\). If \(\tau>1/6\), \(|S_{44}|\le1+e_s<7\tau\).

For \(\tau\le1/6\), write \(P=I-ww^\dagger\) with \(w=a+ib\) phased so that \(a,b\) are orthogonal real vectors and \(c=\|a\|\ge s=\|b\|\). Since \(S\) is complex symmetric,
\[
 e_s^2=\|S-\operatorname{Re}P\|_{\rm F}^2+2c^2s^2,\qquad
 \|\operatorname{Re}P-P_0\|_{\rm F}=\sqrt2s^2,
 \quad P_0=I-aa^{\mathsf T}/c^2 .
\]
Thus \(s\le e_s\) and \(r=\|S-P_0\|_{\rm F}\le e_s/c\le(36/35)e_s\) by Cauchy–Schwarz. Choose an oriented basis of \(H\) in which the \(H\) block of \(P_0\) is \(L_0=\operatorname{diag}(1-b_0,1,1,1)\), where \((P_0)_{44}=b_0\). Write \(B,J\) for the symmetric and skew parts of the \(H\) block of \(M\). If \(d=(J_{01},J_{02},J_{03})\) and \(k=(J_{23},J_{31},J_{12})\), Hodge star exchanges these two triples. The pinned rows imply \(\|d-k\|\le g_s\) and \(\|*J-J\|_{\rm F}\le2g_s\).

The rank constraint gives
\[
 B(*J)B=-\operatorname{pf}(J)J .
\]
For invertible \(B\), the kernels of \(I\pm B^{-1}J\) each have dimension at least two and have zero intersection, so \((B^{-1}J)^2=I\). The identity follows from \(J(*J)=-\operatorname{pf}(J)I\). To cover singular \(B\), factor \(B+J\) into two matrices with inner dimension two. Interpolate those factors to a factorization of the direct sum of two copies of \(\left(\begin{smallmatrix}1&i\\-i&1\end{smallmatrix}\right)\). The symmetric determinant is a polynomial nonzero at the latter endpoint, so the identity extends to the initial point by continuity.

The trailing three-coordinate compression of \(B+J\) has a kernel. The symmetric part there is within \(r\) of \(I_3\), while the skew part has operator norm at most \(\|k\|\) by the complex cross-product norm identity. Hence \(\|k\|\ge1-r\), \(\ell=\min(\|d\|,\|k\|)\ge1-r-g_s\ge3/4\), and \(\|J\|_{\rm F}\le2\ell+\sqrt2g_s\).
Replace \(B\) by \(L_0\) and \(*J\) by \(J\) in the rank identity. The errors in Frobenius norm are at most \((2+r)r\|J\|_{\rm F}\) and \(2g_s\). The resulting residual \(L_0JL_0-\mu J\), with \(\mu=-\operatorname{pf}(J)\), has triples \((1-b_0-\mu)d\) and \((1-\mu)k\). Its norm is at least \(\ell b_0\). Using \(r\le6/35\) and \(\sqrt2g_s/\ell\le1/3\) gives
\[
 |M_{44}|\le b_0+r\le (156/25)e_s+(8/3)g_s\le7\tau .
\]
Homogeneity restores the unscaled result.

### Cost of completing the product instrument

For a success Kraus map \(A_j^\dagger\otimes B_j^\dagger\) with the local correction included, set \(L_j=(A_j^\dagger\otimes B_j^{\mathsf T})U\). Relabel zero-probability success terms on the specified source as failure. This preserves the success probability and retains every term in the completeness sum. The transposed product maps over all flags satisfy \(\sum_j L_j^\dagger L_j=I\). For the negative unit vector \(v=\operatorname{vec}(I_2)/\sqrt2\) of the transposed singlet, put \(P_v=vv^\dagger\) and \(T=\sum_{j\text{ successful}}L_j^\dagger P_vL_j\). Each \(L_j^\dagger v\) has a rank-at-most-two reshape. With \(f=\operatorname{vec}(|4\rangle\langle4|)\) the quantitative leakage bound gives
\[
 p/2\le\operatorname{tr}(TD),\qquad
 D=\frac2{25}\sum_{i=1}^3w_iw_i^\dagger+\frac1{10}w_0w_0^\dagger-\frac2{1225}ff^\dagger .
\]
On \(g=\operatorname{vec}(P_H)/2,f\), the positive unit eigenvector of \(D\) is \(h=(2g+\xi f)/\sqrt{4+\xi^2}\) with \(\xi=(\sqrt{61217}-151)/98\). The other positive eigenspace is spanned by \(w_1,w_2,w_3\). The total positive spectral mass satisfies \(2\operatorname{tr}(D_+)=(1417+\sqrt{61217})/2450\).

Put \(m=\langle f,Tf\rangle\), \(d_h=\langle h,(I-T)h\rangle\), and \(d_Q=\sum_i\langle w_i,(I-T)w_i\rangle\). We use the full instrument identity
\[
 I-T=\sum_{j\text{ successful}}L_j^\dagger(I-P_v)L_j+\sum_{j\text{ failed}}L_j^\dagger L_j .
\]
A branch contained in \(H\) contributes zero to \(m\). For a mixed branch, the normal form from the branch constraints gives \(A=(x,u+\alpha e)\) and, in the corrected singlet gauge, \(B=\kappa KA\). A phase correction on Bob's first column enforces this gauge when the two off-diagonal column products initially differ by phase. The basis rotations used for the normal form are followed by this singlet correction. Any two corrected gauges differ by a transformation preserving the singlet, whose action after transposing Bob preserves \(P_v\). In this gauge \(L_j\operatorname{vec} M=\kappa\operatorname{vec}(A^\dagger M A)\), and the contribution to \(m\) is \(t a^2/2\), with \(t=|\kappa|^2\), \(a=|\alpha|^2\).

In the quaternion matrix representation, left and right special unitaries put \(x=\operatorname{diag}(0,\sqrt{2X_0})\), \(X_0=\|x\|^2\). They preserve \(h,f\) and the sum of compression costs on the three \(w_i\). The determinant polarization condition gives \(u=\left(\begin{smallmatrix}0&b\\c&d\end{smallmatrix}\right)\) and \(bc=\alpha^2\). Write \(B_0=|b|^2/2\), \(C_0=|c|^2/2\), \(Y=\|u\|^2\ge B_0+C_0\). The two quaternion generators with off-diagonal compression have \(|\langle x,J_i u\rangle|^2=X_0 B_0\). The corresponding output entries are perpendicular to \(v\), giving a cost at least \(tX_0B_0\) on the three \(w_i\) after their factor \(1/2\). The difference of the two diagonal entries of the compression on \(h\) gives cost at least \(t(X_0-Y-\xi a)^2/[2(4+\xi^2)]\).

If \(X_0\ge C_0\), the first cost is at least \(ta^2/4\) by \(a^2=4B_0C_0\). If \(X_0<C_0\), write \(r_0=C_0-X_0\). Then \(Y+\xi a-X_0\ge2(1+\xi)\sqrt{r_0 B_0}\). Since \(2(1+\xi)^2\ge4+\xi^2\), the second cost is at least \(tr_0B_0\). The combined cost is again at least \(ta^2/4\). Summing gives \(d_h+d_Q\ge m/2\).

Define \(P_Q=\sum_i w_iw_i^\dagger\), \(P_h=hh^\dagger\), \(P_f=ff^\dagger\), and \(G=P_f+2P_h+2P_Q\). The coupled restriction is \(\operatorname{tr}(TG)\le8\). Since \(0\preceq T\preceq I\), for every \(\eta\ge0\),
\[
 \frac p2\le \operatorname{tr}\bigl(T(D-\eta G)\bigr)+8\eta
 \le\operatorname{tr}\bigl((D-\eta G)_+\bigr)+8\eta .
\]
Take \(\eta=3/100\). The three quaternion eigenvalues become \(1/50\). The remaining block on \(g,f\) is
\[
 \begin{pmatrix}
  2/25-8\eta/(4+\xi^2) & 1/25-4\eta\xi/(4+\xi^2)\\
  1/25-4\eta\xi/(4+\xi^2) &
  1/50-2/1225-\eta\bigl(1+2\xi^2/(4+\xi^2)\bigr)
 \end{pmatrix}.
\]
Its determinant is negative, so it has a single positive eigenvalue. Applying the two-by-two eigenvalue formula bounds every complete instrument and its supremum. The replay brackets that bound strictly between \(672249354181/10^{12}\) and \(672249354182/10^{12}\). The feasible lower remains \(2101/3275\).


## A fixed public first effect on the quaternion sector

Use one copy of the same Gram. Fix an Alice first POVM and a
distinguished public outcome with effect \(0\ne E\preceq I\) supported
on \(H\). Optimize over its finite local CP realizations. Bob receives
that outcome and his reply determines acceptance. Alice may act on
the reply but her ensuing channel preserves trace. The effect \(E\)
is fixed for the classical context available to Bob. For a public seed,
apply the claim at each seed with its actual effect. All accepted
positive outputs must give the exact singlet after local correction.

The quaternion matrix representation divided by \(\sqrt2\) is a
unitary map \(U_H\) from \(H\) to two-by-two complex matrices in
Frobenius norm. Identify the matrix space with the tensor of its row
and column coordinates. Positive success at the distinguished
outcome is possible exactly when
\[
 U_HEU_H^\dagger=F\otimes D,\qquad 0\ne F\succeq0,\quad D\succ0
\]
with two-by-two factors. The optimal unconditional success is
\((8/25)\operatorname{tr}(F)\lambda_{\min}(D)\). The probability of
the first outcome itself is \(\operatorname{tr}(E)/5\).

Refine the Bob reply into Kraus adjoints with columns \(b_0,b_1\).
Alice's terminal channel composed with her first map has effective
Kraus adjoints with columns \(a_0,a_1\). Their effects sum to \(E\)
for each reply. In a local singlet gauge every positive pair has
zero diagonal products and two opposite nonzero off-diagonal
products. This follows because the sum of positive branch outputs
is supported on the singlet line. All Alice columns lie in \(H\).
On a positive pair Bob's columns do too by the branch constraints.

In row-column coordinates put \(Y_j=U_H K b_j\) and \(A_j=U_H a_j\).
The four product matrices are \(\sqrt2 A_j\operatorname{adj}(Y_k)\).
An invertible \(Y_j\) would force \(A_j=0\) from the zero diagonal
product. Thus \(Y_j=v_j r_j^T\) has rank one for each \(j\).
With \(J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\),
one has \(\operatorname{adj}(Y_j)=Jr_j v_j^T J^T\). The diagonal
condition gives \(A_j=u_j r_j^T\). The nonzero off-diagonal products
require \(r_0,r_1\) independent. Their opposite equality makes
\(v_0,v_1\) proportional. Take their common direction \(v\) to be
unit and absorb their scalars in the \(r_j\). The opposite equality
then gives \(u_0=u_1=u\).

For this Bob map, an Alice term with zero output would have both
columns annihilate both \(Jr_0\) and \(Jr_1\) in matrix coordinates.
These vectors span \(\mathbb C^2\), so the term vanishes. Every
nonzero term therefore contributes an effect \(uu^\dagger\otimes D_b\)
with \(D_b=r_0r_0^\dagger+r_1r_1^\dagger\succ0\). Their sum equals
the fixed \(E\) since Alice's terminal channel preserves trace.
This proves the factorization condition, including for effects of
rank four.

For each active refined Bob reply \(b\), the two tensor factorizations
of \(E\) give \(D_b=c_bD\) with \(c_b>0\). The Bob budget in the
\(K\) coordinates gives
\[
 \sum_b c_b v_bv_b^\dagger\otimes D\preceq I_4.
\]
Testing the column factor at a top eigenvector of \(D\) and tracing
the row factor gives \(\sum_b c_b\le2/\lambda_{\max}(D)\).
The squared norm of either off-diagonal product is
\(2\|u\|^2|\det[r_0,r_1]|^2\). Summing both products over the Alice
terms gives \(4c_b\operatorname{tr}(F)\det(D)/25\) for this reply.
The Bob budget gives the upper bound. To attain it, decompose
\(F=\sum_u uu^\dagger\) and take \(r_j\) as the columns of a square
root of \(D\). Alice uses adjoints with columns \(U_H^{-1}(u r_j^T)\).
The label \(u\) can remain private. Bob uses the two orthogonal unit
directions \(v\) with columns
\(K U_H^{-1}(v r_j^T)/\sqrt{\lambda_{\max}(D)}\).
Complete the unused effects with abort maps. The two Bob replies
give the singlet with Alice's terminal action equal to identity.

For example \(F=\operatorname{diag}(1/2,1/4)\) and
\(D=\operatorname{diag}(1,1/2)\) give unconditional mass \(3/25\)
and conditional mass \(8/15\). In the same row-column coordinates,
the rank-four effect \(\operatorname{diag}(1,1/2,1/2,1)\) has zero
receiver-held success. The determinant of its two-by-two table of
diagonal entries is \(3/4\). A tensor product has determinant
zero in that table.

For the latter effect let Alice publicly refine the first outcome into
\(T_i=|i\rangle\langle i|\otimes I_2/2\) for \(i=0,1\), with the
remaining part of \(E\) labelled abort. Bob's two row directions
with \(D=I_2\) give four branches, each of mass \(2/25\).
The same four branches are possible with the coarse first outcome
if Alice may supply a terminal accept flag. Her first operation is
\(\sqrt E\). For each effective adjoint \(A_i\), her terminal adjoint
is \((\sqrt E)^+ A_i\), with the inverse acting on the support of \(E\). The inequality
\(T_0+T_1\preceq E\) ensures a positive terminal failure effect.
Both variants attain \(8/25\).

For public refinement this bound is optimal. Replace each positive
product subeffect \(F_b\otimes D_b\) by
\(\lambda_{\min}(D_b)F_b\otimes I_2\). This preserves its optimum
and fits the effect budget. The two small diagonal entries of \(E\)
bound each of the two total row weights by \(1/2\).
For terminal acceptance, the positive Alice terms at a refined Bob
reply sum to \(F_b\otimes D_b\preceq E\). The two small entries give
\((F_b)_{00}(D_b)_{11},(F_b)_{11}(D_b)_{00}\le1/2\). Using
\(\det D_b\le(D_b)_{00}(D_b)_{11}\) bounds that reply's success by
\(2\operatorname{tr}(D_b)/25\). Bob's effects on \(H\) have total
trace at most four, giving the same upper bound. The replay checks
the exact singlet branch Grams and both effect budgets.

## A fixed public first effect involving the fifth coordinate

Keep the receiver-held acceptance and fixed-public-context model.
Let \(e=e_4\), \(P=P_H\), and suppose the first effect \(E\) has
\(a=\langle e,Ee\rangle>0\). Put \(h=PEe\) and
\(S=PEP-hh^\dagger/a\) on \(H\). A positive exact singlet rate
is possible precisely when \(S=xx^\dagger\) has rank one and
\[
 h^T h=-a^2,\qquad x^T x=x^T h=0 .
\]
These transposes use the signed-basis complex bilinear form.
The \(x\) condition is invariant under its unimodular choice.
In that case write \(u=h/\sqrt a\), \(q=\|x\widetilde u\|^2+a\|x\|^2\),
and \(\lambda=\lambda_{\max}(E)\). The unconditional optimum
is \(2q/(25\lambda)\).

At a positive accepted Bob term, all effective Alice adjoints
have their output on the corrected singlet line or zero.
Their effects sum to \(E\) because Alice's terminal channel
preserves trace. If the Bob adjoint had range in \(H\), the
two diagonal product constraints would force the \(e\)
components of every Alice term to vanish. That contradicts
\(a>0\).

Use the same output basis rotation on both wings, preserving
the singlet line, so Bob's two columns are \(y\in H\) and
\(v+\beta e\), with \(y,\beta\ne0\). For an Alice term write the
columns as \(x_j+\alpha_j e\). The \(He\) part of the two zero
diagonal products and the zero off-diagonal sum yields
\[
 \alpha_0=0,\qquad
 \beta x_1=-\alpha_1\widetilde v,\qquad
 \beta x_0=-\alpha_1\widetilde y .
\]
Thus every effective Alice adjoint for this Bob term is
proportional to \(KB\). A zero-output term also has \(x_0=0\)
from its \(01\) product, which forces \(\alpha_1=0\) and the
whole term to vanish. Consequently \(E\) is a positive
multiple of \(KBB^\dagger K\), of rank two.

Choose a representative \(A=(x,u+\sqrt a\, e)\) with
\(AA^\dagger=E\). The two zero diagonals and the opposite
off-diagonals of the product with \(KA\) give the three
bilinear identities in the statement by quaternion norm
polarization. Conversely these identities make the two
diagonals zero and the off-diagonals opposite. Each nonzero
product has squared norm \(q\), with a nonzero \(He\) part.
For a refined Bob term with \(BB^\dagger=tKEK\), its mass
after summing Alice's effects is \(2tq/25\). Bob's effect
budget gives \(\sum t\le1/\lambda\). To attain the bound,
realize Alice's first effect by \(A^\dagger\), and let Bob's
accepting adjoint be \(KA/\sqrt\lambda\).
Both unused local effects admit abort completions.

A rational fixture separates public and private first
information. Take \(x=(e_0+i e_1)/2\) and
\(A_\pm=(x,(i e_2\pm e_4)/3)\). Each public effect \(E_\pm\)
has nonzero eigenvalues \(1/2,2/9\), and its optimized
unconditional mass is \(4/225\). The two effects sum to
a valid first submeasurement of rank three. When their
sign label is private at Bob's decision, the resulting
public effect has \(a=2/9\) and \(h=0\), hence zero
receiver-held success. With an additional terminal Alice
accept flag, \(E_+\) is an available subeffect of the coarse
first effect and its \(4/225\) branch is again attainable.
The replay checks the matched singlet products, a crossed
product, and the first and terminal effect budgets.


## Perturbed public effects with a fixed decoder

Use the signed-octonion source \(\rho=G^\dagger G/25\), with
\(G(e_i\otimes e_j)\) given by the signed table. For each public
sign \(s\), let \(U_s\) have the two normalized columns of \(A_s\).
Write \(P_s=U_sU_s^\dagger\), \(Q_s=I-P_s\), and let
\(P_{1},P_{2s}\) be the two column projections of \(U_s\). The
nominal effect is \(E_s=P_1/2+2P_{2s}/9\). Assume
\(F_s\succeq0\), \(F_++F_-\preceq I\), and
\(\|F_s-E_s\|_{\rm op}\le\delta\) for each sign.

Alice implements the signs with \(S_s=\sqrt{F_s}\) and the abort
with \(\sqrt{I-F_+-F_-}\). Bob accepts with \(B_s^\dagger\), where
\(B_s=\sqrt2 K A_s\) and \(K=\operatorname{diag}(1,-1,-1,-1,-1)\).
Since \(B_s^\dagger B_s=\operatorname{diag}(1,4/9)\), his accepting
effect \(D_s=B_sB_s^\dagger\) admits an abort completion. Alice's
decoder uses \(U_s^\dagger\) and \(|0\rangle\langle q|\) for an
orthonormal basis of \(\operatorname{ran}Q_s\). The decoder effects
sum to \(P_s+Q_s=I\).

For the accepted subnormalized output \(\sigma_s\), write
\(p_s=\operatorname{tr}\sigma_s\) and
\(f_s=\operatorname{tr}(P_-\sigma_s)\), where \(P_-\) projects onto
\((|01\rangle-|10\rangle)/\sqrt2\). Trace preservation of the
decoder gives
\[
 C_s=\operatorname{tr}_B[(I\otimes D_s)\rho],\qquad
 p_s=\operatorname{tr}[(F_s\otimes D_s)\rho]
     =\operatorname{tr}(F_s C_s).
\]
The first sign alone has probability \(\operatorname{tr}(F_s)/5\),
since \(\rho_A=I/5\). The accepted state after pooling is
\((\sigma_++\sigma_-)/p\), where \(p=p_++p_-\). Its squared singlet
fidelity is \(f/p\), where \(f=f_++f_-\). Nominally each sign gives
\(\sigma_s=(4/225)P_-\), so \(p=f=8/225\). The decoder output and
Bob's accepting map determine \(f\). Applying a \(Z\) to Bob's
nominal output preserves \(D_s\) and \(p_s\) and gives \(f_s=0\).

Let \(N_s=\operatorname{tr}_B[(I\otimes
B_s\operatorname{diag}(1,1/2)B_s^\dagger)\rho]\). A decoder kernel
term resets Alice to \(|0\rangle\), for which Bob's \(|1\rangle\)
weight contributes half to the singlet. Thus its total
nonsinglet contribution after summing the kernel terms is
\(\operatorname{tr}(S_s Q_s S_s N_s)=\|N_s^{1/2} S_s Q_s\|_F^2\).
Direct signed-table multiplication gives the following data for
both signs. The matrices \(225C_s\) and \(225N_s\) have constant
diagonals \(13\) and \(11\), respectively. Their upper-triangular
entries off the diagonal vanish except at \(01,23,24\), where
they are \((9i,-9i,-4si)\) and \((9i,-9i,-2si)\). After subtracting the
diagonal, the \(2\times2\) block has
eigenvalues \(\pm9\) and the \(3\times3\) block has eigenvalues
\(0,\pm\sqrt{97}\) for \(C_s\) and \(0,\pm\sqrt{85}\) for \(N_s\).
Hence
\[
 0\preceq C_s\preceq \frac{23}{225}I,\qquad
 0\preceq N_s\preceq \frac{21}{225}I,\qquad
 P_s N_s P_s=\frac{2P_1+9P_{2s}}{225},\qquad
 \operatorname{tr}(Q_s N_s)=\frac{44}{225}.
\]

Suppress the sign and put \(R=S-\sqrt E\). The identity
\(\sqrt E R+RS=F-E\) gives
\(u^\dagger R=u^\dagger(F-E)(\sqrt{\lambda}I+S)^{-1}\) for each
normalized support eigenvector \(u\) of \(E\) with eigenvalue
\(\lambda>0\). Thus \(\|U^\dagger R\|_F^2\le(13/2)\delta^2\).
On a purification of \(\rho\), the squared change in the support
output vector is \(\operatorname{tr}(R P R C)\le(299/450)\delta^2\).
The nominal vector lies in the singlet sector and has norm \(2/15\).
Projection onto the singlet sector yields \(f_s\ge
L=(2/15-5\delta/6)^2\) over the intervals below. Projection onto
its complement bounds the support nonsinglet mass by
\((299/450)\delta^2\).

For arbitrary ranks write \(SQ=H+J\) with \(H=PSQ=PRQ\) and
\(J=QSQ\). The support compression of \(N\) gives
\(\|N^{1/2}H\|_F^2\le(13/50)\delta^2\).
Since \(J^2\preceq QFQ\preceq\delta Q\),
\(\|N^{1/2}J\|_F^2\le44\delta/225\). The triangle inequality
therefore bounds \(p_s-f_s\) by
\[
 W_{\rm free}=\frac{299}{450}\delta^2+
 \left(\sqrt{\frac{44\delta}{225}}+\sqrt{\frac{13}{50}}\,\delta\right)^2 .
\]
If \(F\) has rank two and \(\delta<2/9\), Weyl's inequality gives
its least positive eigenvalue at least \(2/9-\delta\).
With \(F^+\) the Moore–Penrose inverse,
\(QFQ=(QF)F^+(FQ)\). Since \(QF\) has rank at most two and
operator norm at most \(\delta\),
\(\operatorname{tr}(QFQ)\le2\delta^2/(2/9-\delta)\).
Using \(N\preceq(21/225)I\) then gives
\[
 W_2=\frac{299}{450}\delta^2+\frac{21}{225}\frac{2\delta^2}{2/9-\delta}
\]
as an upper bound on \(p_s-f_s\). The kernel expression keeps
\(SQS\) in its original order for noncommuting effects.

Pooling yields \(p\ge f\ge2L>0\) and \(f/p\ge L/(L+W)\) for the
applicable \(W\). On each stated interval \(L\) decreases and
\(W\) increases. At the rank-free endpoint,
\(\sqrt{44\delta/225}<7/500\) and \(\sqrt{13/50}<51/100\), so
rational arithmetic gives the table.

| Operator-norm tolerance for each effect | Lower bound on \(p\) and \(f\) | Lower bound on \(f/p\) | Simpler fidelity bound |
|---|---:|---:|---:|
| \(\delta\le 1/1000\) | \(2809/80000\) | \(1580062500/1599070909\) | \(247/250\) |
| \(\delta\le 1/100\), both perturbed effects of rank two | \(1/32\) | \(26859375/27124793\) | \(99/100\) |

For an endpoint witness use \(F_s=E_s+\delta Q_s\) at both signs.
Each perturbation has norm \(\delta\) and each \(F_s\) has rank five
for \(\delta>0\). The summed effect has eigenvalues
\(1,2\delta,2/9+\delta,2\delta,2/9+\delta\) along the shared first
support line, its complex conjugate, and \(e_2,e_3,e_4\).
It fits the effect budget for \(0\le\delta\le1/2\).
Here \(S_s=\sqrt{E_s}+\sqrt{\delta}\,Q_s\), and the kernel decoder
produces \(\delta |0\rangle\langle0|\otimes
\operatorname{diag}(4/25,16/225)\). In addition to the nominal
singlet this gives \(p_s=(4+52\delta)/225\) and
\(f_s=(4+8\delta)/225\). At \(\delta=1/1000\) the pooled squared
fidelity is \(1002/1013<99/100\). The witness loss
\(11\delta/(1+13\delta)\) attains the leading coefficient of the
uniform rank-free upper bound \(W_{\rm free}/(L+W_{\rm free})
=11\delta+O(\delta^{3/2})\).

## Calibrated accepting maps and singlet analyzer

Keep the fixed source, effect budget, and public sign feed-forward above.
Write \(V_s\) for the isometry with the fixed decoder's Kraus labels in
an environment and \(B=B_s^\dagger\) for the nominal Bob map on sign \(s\).
Let \(W_s=V'_s S_s\) be Alice's actual accepting dilation, where
\(W_s^\dagger W_s=F_s\) and \(V'_s\) is isometric on
\(\operatorname{ran}F_s\). Let \(T_s\) be Bob's actual accepting
contraction. The two maps act as \(W_s\otimes T_s\) on this sign.
Compare in the physical qubit bases and aligned environment embeddings,
padding the nominal maps when necessary. The map tolerances are induced
Euclidean operator norms
\[
 \|(V'_s-V_s)|_{\operatorname{ran}F_s}\|_{\rm op}\le a_s,\qquad
 \|T_s-B\|_{\rm op}\le b_s .
\]
The first bound measures the change of Alice's decoder on the accepted
support. A rotation of the unobserved Kraus labels can change these
matrix distances while preserving the CP maps. Calibration of the input
effects alone gives neither map bound.
For instance, multiplying Alice's output by \(Z=\operatorname{diag}(1,-1)\)
preserves all sign, accept, and abort probabilities for every input.
At nominal effects and with nominal Bob, both signs then give the
orthogonal Bell state and the pooled acceptance is still \(8/225\).

Let \(D'_s=T_s^\dagger T_s\) and let \(\sigma'_s\) be the accepted
two-qubit output after tracing out the environments. Write
\(\sigma'=\sum_s\sigma'_s\), \(p'=\operatorname{tr}\sigma'\) and
\(f'=\operatorname{tr}(P_-\sigma')\). The final analyzer is a
two-outcome measurement after heralding with effect \(0\preceq M\preceq I\)
and \(\|M-P_-\|_{\rm op}\le\eta\). Its positive outcome has mass
\(m'=\operatorname{tr}(M\sigma')\) per original input. For \(p'>0\),
its conditional probability is \(m'/p'\). The counts are
\[
 \frac{N_{\rm accept,\ analyzer+}}{
       N_{\rm accept,\ analyzer+}+N_{\rm accept,\ analyzer-}},
\]
with both signs pooled after Bob's matching accept decision. Every
accepted trial enters one of these two counts, including no-clicks
assigned to the negative outcome. Selecting on a separate readout flag
changes the conditioning event. For finite data this ratio is an
empirical fraction. The bounds below concern its underlying conditional
probability.

For the effect-\(F_s\) reference using \(V_s\) and \(B\), set
\(p_s^F=\operatorname{tr}[(F_s\otimes D_s)\rho]\) and
\(q_s=\operatorname{tr}(F_s)/5\). Operator order and the maximally mixed
marginals give
\[
 \begin{aligned}
 p'_s&=\operatorname{tr}[(F_s\otimes D'_s)\rho],\\
 |p_s^F-4/225|&\le(13/45)\delta,\qquad q_s\le13/90+\delta,\\
 |p'_s-p_s^F|&\le q_s\min(1,2b_s).
 \end{aligned}
\]
Here \(\operatorname{tr}D_s=13/9\), and the difference of Bob's input
effects has norm at most \(2b_s\) by expanding the difference of the
two products. The bound by \(1\) follows because both are effects.

On a unit purification, expand
\(W_s\otimes T_s-V_s S_s\otimes B
=(V'_s-V_s)S_s\otimes B+W_s\otimes(T_s-B)\).
The two terms have norms at most \(a_s\sqrt{p_s^F}\) and \(b_s\sqrt{q_s}\)
on that vector, by operator order. Thus the purified output changes by
at most \(d_s=a_s\sqrt{p_s^F}+b_s\sqrt{q_s}\).
A direct dilation bound \(\|W_s-V_s S_s\|_{\rm op}\le\gamma_s\) also
permits \(\gamma_s\sqrt{13/45}\) as the first term in \(d_s\).
For representation-independent calibration, diamond-norm bounds
\(\epsilon_{A,s},\epsilon_{B,s}\) on the differences of the subnormalized
accepting CP maps from their respective references instead give a
branch trace-norm error at most \((13/45)\epsilon_{A,s}+q_s\epsilon_{B,s}\).
This follows by expanding the difference of the two product maps
and using the input trace of each term. The table uses the dilation bounds.

Project the two purified outputs onto the singlet and its complement.
The reference bounds \(L,W\) above and the triangle inequalities give
\(f'\ge\ell=\sum_s[\sqrt L-d_s]_+^2\) and
\(p'-f'\le u=\sum_s(\sqrt W+d_s)^2\), where \([x]_+=\max(0,x)\).
For \(p'>0\) this gives \(f'/p'\ge\ell/(\ell+u)\), with a lower bound
of zero when \(\ell=0\). Operator order gives
\(|m'-f'|\le\eta p'\), so \(m'/p'\ge\max(0,\ell/(\ell+u)-\eta)\)
with the same convention. An acceptance upper bound \(p'\le P_{\max}\)
also gives \(m'\ge[\ell-\eta P_{\max}]_+\) per original input.
A perfect singlet with \(M=(1-\eta)P_-\) attains the linear analyzer loss. If \(M\) is a rank-one projector and
\(0\le\eta\le1\), projecting the singlet and its complement onto the
analyzer line instead gives
\[
 m'/p'\ \ge\ [\sqrt{1-\eta^2}\sqrt r-\eta\sqrt{1-r}]_+^2,\qquad r=f'/p'.
\]
The coefficients bound the overlap with the singlet and the norm of
\(M(I-P_-)\), respectively. The lower bound is increasing in \(r\).

For \(a_s,b_s,\eta\le1/10000\) on both signs, the upper bounds
\(\sqrt{p_s^F}\le29/200\) and \(\sqrt{q_s}\le79/200\) throughout the
two intervals give \(d_s\le27/500000\). Over each interval \(\sqrt L\)
decreases and \(W\) increases. Rational upper bounds on \(\sqrt W\)
at the two endpoints are \(727/50000\) and \(1243/100000\), respectively.

| Alice effect tolerance | Pooled acceptance \(p'\) interval | Lower bound on \(m'/p'\) | Strict floor |
|---|---:|---:|---:|
| \(\delta\le 1/1000\), arbitrary ranks | \([87299/2500000,814309/22500000]\) | \(21925209279031/22193659690000\) | \(9879/10000\) |
| \(\delta\le 1/100\), both \(F_s\) rank two | \([7429/250000,93139/2250000]\) | \(39024815451707/39418382930000\) | \(99/100\) |

The rank-five witness above belongs to the arbitrary-rank uncertainty
set with exact maps and analyzer. Its fraction \(1002/1013\) still
rules out a uniform \(99/100\) floor in that set.

## Joint map and analyzer calibration

Keep the fixed source, public sign feed-forward and either effect regime above.
For each sign assume both aligned map errors \(a_s,b_s\le\tau\), and use the
same complete analyzer with \(\|M-P_-\|_{\rm op}\le\eta\). Take
\(A=2/15-5\delta/6\), \(w=\sqrt W\) for the applicable leakage bound, and
\[
 d=\tau\left(\sqrt{4/225+(13/45)\delta}+\sqrt{13/90+\delta}\right)
 \le 27\tau/50 .
\]
For \(c>0\) and \(v=c+\eta<1\), a sufficient calibration region is
\[
 d\le A\sqrt{1-v}-w\sqrt v .
\]
Uniform rational bounds \((A_{\rm lower},w_{\rm upper})\) are
\((53/400,727/50000)\) for arbitrary rank at \(\delta\le1/1000\), and
\((1/8,1243/100000)\) for rank two on both signs at \(\delta\le1/100\).
Any upper bound on \(d\) can be used.

For each sign let \(x,y\) be the singlet and complement projection norms
of the reference purification, and let \(x',y'\) be the actual norms.
Then \(x\ge A,\ y\le w\) and reverse triangle in each orthogonal sector
gives \((x'-x)^2+(y'-y)^2\le d_s^2\le d^2\).
The pairing of \((x',y')\) with the unit normal
\((\sqrt{1-v},-\sqrt v)\) is at least \(A\sqrt{1-v}-w\sqrt v-d\).
The region implies \(x'\ge A-d>0\) and
\((x')^2\ge v((x')^2+(y')^2)\). Pooling yields \(f'/p'\ge v\), and
\(|m'-f'|\le\eta p'\) yields \(m'/p'\ge c\). A strict cone inequality
gives a strict floor. This is a sufficient region for physical instruments.

For rational bounds, write \(J=A^2(1-v)-d^2-w^2v\).
Squaring the nonnegative sides twice gives the equivalent tests
\(J\ge0\) and \(J^2\ge4d^2w^2v\), with both comparisons strict for a
strict floor. At rank two and \(\delta=1/100\), the pair
\((\tau,\eta)=(1/8000,1/10000)\) gives \(m'/p'>99/100\) and
\(53461/1800000\le p'\le74539/1800000\).
The replay checks these bounds and a calibrated rank-two fixture with
unequal branch acceptances and unequal analyzer fractions. It uses
\(F_s=r_s^2E_s\), with \((r_+,r_-)=(99/100,1)\), Bob's map
\((1-\tau)B\) on each sign, and \(M=(1-\eta)P_-\). Alice applies
\(\operatorname{diag}(1,(1-t_s^2+2it_s)/(1+t_s^2))\) to the reference
decoder output with \((t_+,t_-)=(1/16000,1/32000)\).

### Original herald and later retention

The original herald \(H\) consists of Alice's public sign and Bob's
matched accept. On every \(H\) trial the calibrated analyzer supplies
one label \(Y\), with no-click assigned to failure. The pooled pass
and fail masses are \(m'\) and \(p'-m'\), so their sum \(p'>0\) is the
observable denominator. Sum the masses before dividing. The population
analyzer fraction \(m'/p'\) differs from the conditional squared singlet
fidelity \(f'/p'\) by at most \(\eta\).

If a later flag \(R\) selects from the same completed readout law,
write \(u=\Pr(Y=+\mid H)\) and \(r=\Pr(R\mid H)>0\).
The retained pass mass conditional on \(H\) lies between
\(\max(0,r+u-1)\) and \(\min(u,r)\) by containment. Retaining failures
or passes first attains the two endpoints, with thinning within a class.
Dividing by \(r\) gives the sharp retained fraction interval
\[
 [\max(0,1-(1-u)/r),\ \min(1,u/r)].
\]
The replay certifies \(u>495001/500000\) at the same rank-two budgets,
so \(r\ge4999/5000\) on this law suffices for a retained floor strictly
above \(99/100\). Conditional independence of \(R\) and \(Y\) given
\(H\) preserves \(u\). Equal retention by sign permits outcome
selection. In the replay, keeping \(1/100\) on each sign yields a
fraction below \(99/100\) when failures are kept first, and one when
passes are kept first. A state-changing filter before analysis needs a
verified joint readout law or calibration for the filtered experiment.

### Rank-two retention at the joint calibration budgets

Keep the same source, complete first submeasurement, matched public
signs, physical qubit bases and aligned dilation environments. Require
rank two for each \(F_s\), and use the bounds
\[
 \delta=1/100,\qquad a_s,b_s\le\tau=1/8000,\qquad \eta=1/10000 .
\]
For every flag on the original completed readout law satisfying
\(r=\Pr(R\mid H)\ge270543/500000\), the retained conditional pass
probability is strictly greater than \(99/100\).

Suppress the sign in the reference estimates. Let \(P_j\) project onto
the normalized eigenvectors \(u_j\) of \(E\), with eigenvalues
\(\lambda_1=1/2,\lambda_2=2/9\), and \(Q=I-P_1-P_2\).
The support-label nonsinglet mass is at most
\((299/450)\delta^2\) by the square-root identity and support-row
estimate above. The kernel labels contribute
\(\operatorname{tr}(N SQS)\), with \(S=\sqrt F\). Those environment
labels are orthogonal to the support label.

Write \(P_F\) for the range projection and \(F^+\) for the
Moore–Penrose inverse. Since \(QF=Q(F-E)\), we have
\(FQF\preceq\delta^2 P_F\) because the left-hand side is supported on
\(P_F\) and has norm at most \(\delta^2\). Conjugating by
\((F^+)^{1/2}\) gives \(SQS\preceq\delta^2 F^+\).
For the two positive eigenpairs \((\mu_j,v_j)\) of \(F\),
Weyl's inequality gives \(\mu_1\ge49/100,\mu_2\ge191/900\).
The identity
\[
 (\mu_j I-E)(I-P_j)v_j=(I-P_j)(F-E)v_j
\]
and the separation of \(\mu_j\) from the other nominal eigenvalues
give \(\|(I-P_j)v_j\|\le\epsilon_j\), where
\(\epsilon_1=9/241,\epsilon_2=9/191\). The lower
bounds for these separations are \(241/900\) and \(191/900\).

The displayed signed-table marginal \(N\) satisfies
\(Nu_1=(2/225)u_1\), \(\langle u_2,Nu_2\rangle=9/225\) and
\(\|(I-P_2)Nu_2\|=9/(225\sqrt2)<29/1000\). Decompose each
unit \(v_j\) along \(u_j\) and its orthogonal complement, using
\(N\preceq21I/225\). This gives
\[
 \begin{aligned}
 n_1&=(2+19\epsilon_1^2)/225,\\
 n_2&=9/225+2(29/1000)\epsilon_2+(12/225)\epsilon_2^2,\\
 \langle v_j,Nv_j\rangle&\le n_j .
 \end{aligned}
\]
Consequently the reference nonsinglet mass on each sign is at most
\[
 W=\frac{299}{450}\delta^2+
 \delta^2\left(\frac{n_1}{49/100}+\frac{n_2}{191/900}\right)
 =\frac{2631713747652497}{29745517292998500000}.
\]

A sharper lower bound for the original acceptance uses the positive
kernel compression of \(C\). In the orthonormal basis containing
\(u_1,u_2,e_3\), the operator \(225(C-QCQ)\) has scalar \(4\) on
\(u_1\), the block
\(\begin{pmatrix}9&-9/\sqrt2\\-9/\sqrt2&0\end{pmatrix}\)
on \(u_2,e_3\), and zero on the remaining directions. Its trace norm
is \(4+9\sqrt3\). Since \(QE=0\), \(QFQ\succeq0\), and \(C\succeq0\),
\[
 p_s^F=\operatorname{tr}(FC)\ge
 \frac{4-\delta(4+9\sqrt3)}{225}.
\]
Indeed \(\operatorname{tr}((F-E)QCQ)=\operatorname{tr}(QFQ C)\ge0\),
and trace duality bounds the remaining change from
\(\operatorname{tr}(EC)=4/225\).

The rank-two eigenvalue upper bounds give
\(q_s=\operatorname{tr}(F_s)/5\le13/90+2\delta/5<(193/500)^2\).
Alice's isometry on the actual support preserves the accepting norm.
Bob's map perturbation changes that norm by at most
\(\tau\sqrt{q_s}\). Thus the actual sign acceptance satisfies
\[
 p'_s>p_*=
 \left[\sqrt{\frac{4-(4+9\sqrt3)/100}{225}}
       -\frac{193}{4000000}\right]^2>0.
\]
The quantity inside the square is positive. The product-map expansion
above bounds the norm of the difference of the two purified output
vectors by \(\tau(\sqrt{p_s^F}+\sqrt{q_s})\). The bound
\(p_s^F\le4/225+(13/45)\delta<(18/125)^2\)
makes this change strictly smaller than
\(d=53/800000\). Project onto the nonsinglet sector to obtain
\(p'_s-f'_s<(\sqrt W+d)^2\). Sum over the two signs and use the
complete analyzer effect inequality \(|m'-f'|\le\eta p'\).
With \(n'=\operatorname{tr}((I-M)\sigma')\), the original pooled
readout satisfies \(p'=m'+n'\) and
\[
 1-u=\frac{n'}{p'}<
 \eta+\frac{(\sqrt W+d)^2}{p_*}=\frac{r_*}{100}.
\]
Outward rational square-root bounds in the replay certify
\[
 \frac{541085}{1000000}<r_*<\frac{270543}{500000}.
\]
For \(r\ge r_*\) the retained failure fraction is at most
\((1-u)/r<1/100\), including when \(r=r_*\).
For the rational upper enclosure \(r_{\rm hi}\) of \(r_*\) in the replay,
the reserve at \(r_0=270543/500000\) is at least
\((r_0-r_{\rm hi})/(100r_0)>1/200000000\) above the target pass fraction. This uses
the worst selection on the entire pooled original law, including
selection correlated with the sign and analyzer outcome.

### A calibrated instrument and a sharp flag on its law

Retain the same physical budgets. Use the raw norm-\(\sqrt2\) vectors
\[
 u_0=e_0+i e_1,\quad q=e_0-i e_1,\quad
 v_s=i e_2+s e_4,\quad
 k_s=\frac{17}{19}(i e_2-s e_4)-\frac{12}{19}e_3 .
\]
For each sign these four vectors are mutually orthogonal. For
\(t_0=1/100,t_1=9/400\) define rational rotations
\(c_j=(1-t_j^2)/(1+t_j^2)\), \(h_j=2t_j/(1+t_j^2)\).
Set \(a=c_0u_0+h_0q\), \(b_s=c_1v_s+h_1k_s\), and
\[
 F_s=aa^\dagger/4+b_s b_s^\dagger/9,\quad
 V'_s=V_s,\quad T_s=B_s^\dagger,\quad M=(1-\eta)P_- .
\]
Each \(F_s\) has eigenvalues \(1/2,2/9,0,0,0\).
The first tilted line is shared on both signs and lives in the first
two coordinates. Its summed effect is a projection. The other two
lines lie in the last three coordinates and their summed effect is
at most \(4I/9\) there. Hence the positive abort exists.
The norm of a difference of rank-one projections in a two-plane
is the sine of the angle between the lines, by its two eigenvalues.
The two orthogonal blocks of \(F_s-E_s\) have norms
\(h_0/2=100/10001\) and \(2h_1/9=1600/160081\), both below
\(1/100\). The map errors are zero. The analyzer has eigenvalues
\(1-\eta,0,0,0\), and its complementary effect has eigenvalues
\(\eta,1,1,1\). In particular both effects are positive and
\(\|M-P_-\|_{\rm op}=\eta\).

Under the prescribed square-root instrument and fixed decoder,
the adjoint columns in Alice's support label are
\((c_0a/2,c_1b_s/3)\). Use \(q/\sqrt2,k_s/\sqrt2\) as the first
two kernel basis vectors. Their reset labels have adjoint columns
\((h_0a/2,0)\) and \((h_1b_s/3,0)\), and the third kernel label
vanishes. The sum over kernel labels is basis invariant.
Bob's adjoints are the columns of \(\sqrt2 K A_s\). The replay
forms the three signed-product Grams on each sign, adds them with
the source normalization, and computes \(p'_s,f'_s,m'_s,n'_s\).
It independently checks \(p'_s=\operatorname{tr}(F_s C_s)\) and
the complete effects \(M,I-M\).

Both signs have the same original readout masses. The exact pooled
probabilities per original input are
\[
 \begin{aligned}
 p'&=\frac{7524161312437903949768}{208188219890886729417225},\\
 m'&=\frac{26678762296949761581690785225257391}
               {740974449137386494613234191446281250},\\
 n'&=\frac{908145859516023876691184207493481}
               {6668770042236478451519107723016531250},
 \qquad m'+n'=p'.
 \end{aligned}
\]
Define
\[
 r_w=100n'/p'=
 \frac{908145859516023876691184207493481}
      {2410170065320638781119082512348100}.
\]
Here \(376797/10^6<r_w<376798/10^6\). On a completed \(H\)
trial keep every failure, and retain each pass with probability
\[
 \alpha=\frac{99 n'}{m'}=
 \frac{908145859516023876691184207493481}
      {2425342026995432871062798656841581}.
\]
On trials outside \(H\), set \(R=0\). Conditional on \(H\), the
four cells for (pass retained, pass discarded, fail retained, fail
discarded) on each of the two signs are
\((99n',m'-99n',n',0)/(2p')\). They are nonnegative and their row
sums reproduce the original sign-resolved analyzer probabilities.
Their total over signs is one. Per input, Alice aborts with
probability \(32/45\) and each matched Bob rejection has mass
\(13/90-p'/2\). Thus the flag extends a normalized complete
experiment. It gives \(\Pr(R\mid H)=r_w\), with equal retention
by sign, and \(\Pr(Y=+\mid H,R)=99/100\).
At \(r=3/8<r_w\) the same failure-first construction yields
a fraction strictly below \(99/100\).

For any fixed original law with pass fraction \(u\), put
\(x=\Pr(Y=+,R\mid H)\). The four cells are
\(x,u-x,r-x,1-u-r+x\). Their nonnegativity is equivalent to
\(\max(0,r+u-1)\le x\le\min(u,r)\). Thinning by the pooled outcome
class realizes either endpoint while preserving the sign-resolved
marginal. Dividing by \(r>0\) yields the sharp fixed-law interval.
In particular
every flag at retention \(r>0\) gives a strict \(99/100\) floor
exactly when \(r>100(1-u)\). If separate sign retention rates
\(r_s\) are prescribed, with \(\pi_s=\Pr(s\mid H)\) and
\(u_s=\Pr(Y=+\mid H,s)\), the attainable interval has lower
and upper numerators
\(\sum_s\pi_s\max(0,r_s+u_s-1)\) and
\(\sum_s\pi_s\min(r_s,u_s)\), each divided by
\(\sum_s\pi_s r_s>0\). The conditional law given each sign
supplies both attaining rules.

For the uniform physical problem let
\(r_{\rm unif}=\sup_{\rm calibrated\ instruments}100(1-u)\)
under the stated budgets. We have \(r_w\le r_{\rm unif}\le r_*\),
and the sufficient theorem holds at \(r_*\) as well.
The exact value of \(r_{\rm unif}\) remains open. For \(r>r_{\rm unif}\)
the strict floor holds uniformly, and for \(r<r_{\rm unif}\) some
calibrated law admits a failing flag. Strictness at \(r=r_{\rm unif}\)
depends on attainment of the supremum. At the lower obstruction \(r_w\)
the strict floor already fails. The attained sharpness is for the
displayed instrument's completed law. The uniform bound concerns
population analyzer outcomes with a flag on the same law.
State-changing filters require their own verified readout law,
and retained-state fidelity requires additional quantum-output
premises.

### Improved uniform retention bracket

With the rank-two instrument, budgets and same-law retention above,
write \(r_{\rm new}\) for the stronger fixed-law obstruction below.
The uniform cutoff satisfies
\[
 r_{\rm new}\le r_{\rm unif}\le
 U=\frac{290528722820569}{675785257056900}<\frac{43}{100}.
\]
Every flag with \(r\ge U\) gives a retained pass fraction strictly
above \(99/100\). The strict floor fails on the displayed new law
at \(r=r_{\rm new}\) and below it.

#### Triplet Gram for the support label

For a fixed sign let \(a_0=e_0+i e_1\), \(a_1=i e_2+s e_4\),
and \((k_0,k_1)=(2,3)\). Use \(u_j=a_j/\sqrt2\),
\(\lambda_j=2/k_j^2\), \(S=\sqrt F\), and \(J=S-\sqrt E\).
The square-root identity \(SJ+J\sqrt E=F-E\) implies
\[
 (S+\sqrt{\lambda_j}I)Ju_j=(F-E)u_j .
\]
Consequently \(w_j=\sqrt{\lambda_j}Ju_j\) satisfies
\(\|w_j\|\le\delta\) because
\(S+\sqrt{\lambda_j}I\succeq\sqrt{\lambda_j}I\).
The changed Alice adjoint column on the support label is
\(Ju_j=k_j w_j/\sqrt2\). Bob's reference adjoint column is
\(\sqrt2 K a_\ell/k_\ell\).

The nominal reference output on this label is a singlet with mass
\(4/225\) on each sign. After projection onto its orthogonal complement,
only the change in the purified output contributes. Including the
source normalization, its signed-product columns are
\[
 x_{j\ell}=\frac{k_j}{5k_\ell}G(w_j\otimes K a_\ell).
\]
The triplet vectors \(|00\rangle\),
\((|01\rangle+|10\rangle)/\sqrt2\) and \(|11\rangle\) are real in these
bases, so conjugation of the product columns in the purification
preserves the projected mass. That mass is
\[
 \|x_{00}\|^2+\tfrac12\|x_{01}+x_{10}\|^2+\|x_{11}\|^2 .
\]
In block order \((w_0,w_1)\) let \(L_s\) be the Hermitian Gram of
this quadratic form. The signed table gives the certificate
\[
 \operatorname{diag}\bigl((183/1000)I_5,(295/1000)I_5\bigr)-L_s\succ0
 \qquad(s=+1,-1).
\]
The replay constructs the ten-by-ten matrix in the standard input
coordinates and checks ten positive Gaussian-rational Schur pivots
on each sign, with minimum \(98703/12949880\) on both. Thus the support
label contributes at most \((239/500)\delta^2\).

Use the reset estimate and reference acceptance bounds from the
rank-two retention proof above. The two orthogonal environment contributions now
give
\[
 W_{\rm new}=\delta^2\left(\frac{239}{500}
              +\frac{n_1}{49/100}+\frac{n_2}{191/900}\right)
   =\frac{62313753090357749}{892365518789955000000}.
\]
By rational squaring,
\(\sqrt{W_{\rm new}}<83565/10^7\),
\(\sqrt3<1732051/10^6\), and
\(\sqrt{p_s^F}>1300276/10^7\).
The same two-map perturbation bounds give a triplet amplitude below
\(83565/10^7+53/800000\) and an accepting amplitude above
\(1300276/10^7-193/4000000>0\) on each sign. After summing over signs,
the analyzer adds at most \(\eta\) to the pooled failure fraction.
Hence
\[
 1-u<\eta+\frac{(83565/10^7+53/800000)^2}
                   {(1300276/10^7-193/4000000)^2}
     =\frac{290528722820569}{67578525705690000}=\frac{U}{100}.
\]
The failure-first formula proves strictness at \(r=U\). At
\(r\ge43/100\) the surplus over \(99/100\) exceeds
\(29468856949/14529383026723350>1/500000\).

#### Stronger calibrated witness

Use the same two-line construction, square-root instrument, reference
maps and analyzer as the preceding witness. In that construction use
\[
 t_0=\frac{10001}{1000000},\qquad t_1=\frac{2251}{100000},\qquad
 k_s=-\frac{23}{27}(i e_2-s e_4)+\frac{20}{27}e_3 .
\]
The four raw vectors are again orthogonal of norm \(\sqrt2\) since
\(2(23/27)^2+(20/27)^2=2\). The shared line and the two lines in the
orthogonal three-plane give the same bounds on the sum of the effects.
The exact displacements satisfy \(h_0/2<1/100\) and \(2h_1/9<1/100\),
and both map errors vanish. The analyzer \(M=(1-\eta)P_-\)
has the calibrated norm error \(\eta\) and complete complement \(I-M\).

Let \(p_{\rm new},f_{\rm new},m_{\rm new},n_{\rm new}\) be the pooled
acceptance, singlet, pass and failure masses computed from the three
support and reset column pairs above, with these new parameters.
The replay computes these four masses as rationals and checks the
acceptance independently by \(\operatorname{tr}(F_s C_s)\) on each sign.
The two signs again have equal masses,
\(m_{\rm new}=(1-\eta)f_{\rm new}\) and
\(n_{\rm new}=p_{\rm new}-m_{\rm new}\).
Their full outside-herald law has Alice abort mass \(32/45\) and
matched Bob rejection mass \(13/90-p_{\rm new}/2\) on each sign.

Keep all failures, thin passes at rate \(99n_{\rm new}/m_{\rm new}\)
and take \(R=0\) outside \(H\). The four conditional cells on each sign
are \((99n_{\rm new},m_{\rm new}-99n_{\rm new},n_{\rm new},0)/(2p_{\rm new})\).
They preserve the sign-resolved original marginal and give retained pass
exactly \(99/100\) at
\[
 r_{\rm new}=\frac{100n_{\rm new}}{p_{\rm new}}=
 \frac{226672531697869121975730741259193878218150998052639820538436338254051}
      {589215589832042098191112559893806173059374666241282503660633825405100}.
\]
Here \(r_w<19/50<3847/10000<r_{\rm new}<3848/10000\).
Failure-first retention gives strict failure for every
\(0<r<r_{\rm new}\), including \(19/50\).

### Joint acceptance and leakage bound

Under the same rank-two budgets, the strict \(99/100\) retained
pass floor holds for every same-law flag at
\[
 r\ge U_{\rm joint}=\frac{42818023446721222233361}{105591446415140625000000}.
\]
This improves the sufficient retention from
\(2149781185201960193/5279572320757031250\) in #2865, approximately
\(40.71885\%\), to approximately \(40.55066\%\). The uniform threshold
satisfies
\[
 r_{\rm joint}<r_{\rm tilt}\le r_{\rm unif}<U_{\rm joint}.
\]
The calibrated instrument from #2865 below attains \(99/100\) at
\(3863/10000<r_{\rm joint}<3864/10000\), improving the lower
obstruction \(r_{\rm new}\) above. The unrestricted witness below attains
the stronger lower obstruction \(r_{\rm tilt}\).

#### Joint reference certificate

Fix a sign and suppress its index. Write \(\mathcal U=(u_0,u_1)\),
\(P=\mathcal U\mathcal U^\dagger\) and \(Q=I-P\). Set
\(\Delta=F-E\), \(S=\sqrt F\), \(S_0=\sqrt E\), \(L_0=S-S_0\), and
\(w_j=\sqrt{\lambda_j}L_0u_j\).
Let \(p^F\) and \(\ell^F\) denote the success mass and the unnormalized
nonsinglet mass for \(V S,B_s\). The replay obtains the compressed effects
\(C,N\) from the signed table. For a reference Bob acceptance with
Alice decoded by the reference isometry, the success mass is \(\operatorname{tr}(FC)\). If Alice
outputs \(|0\rangle\), the nonsinglet effect weights the Bob outputs by
\(1,1/2\), giving \(N\) and the reset leakage \(\operatorname{tr}(N S Q S)\).
In the standard coordinates, \(225 C\) and \(225 N\) have diagonals \(13\)
and \(11\). Their only nonzero entries above the diagonal are
\((0,1)=9i\), \((2,3)=-9i\), and \((2,4)=-4si\) for \(225 C\) or
\(-2si\) for \(225 N\). Both are positive. In particular
\[
 \operatorname{tr}(EC)=p_0=\frac4{225},\qquad
 \mathcal U^\dagger N \mathcal U=\operatorname{diag}(2/225,9/225),\quad
 Q N u_0=0,\quad \|Q N u_1\|=\frac{9}{225\sqrt2},\quad \|N\|<21/225.
\]
Since \(F=E+S_0L_0+L_0S_0+L_0^2\) and \(L_0^2\succeq L_0PL_0\),
\[
 p^F\ge p_{\rm lb}(w)=p_0+2\operatorname{Re}\sum_j\langle w_j,C u_j\rangle
                    +\sum_j w_j^\dagger Cw_j/\lambda_j.
\]
The support-label nonsinglet mass equals \(w^\dagger L_s w\), where \(w\)
is the stack of the two \(w_j\). Indeed, the nominal support triplet is
zero, and the four change columns are
\(x_{jl}=k_j G(w_j\otimes K a_l)/(5 k_l)\). The norms of the \(00\) and
\(11\) columns and of \((x_{01}+x_{10})/\sqrt2\) give the three triplet
masses. The replay compares all 100 entries of \(L_s\) for each sign
with a direct signed-product evaluation.

Let \(P_F\) project onto \(\operatorname{ran}F\) and put
\(\epsilon=\delta/\lambda_1=9/200\). The identity
\((I-P_F)E=-(I-P_F)\Delta\) gives
\(\|(I-P_F)u_j\|\le\delta/\lambda_j\) and
\(\|(I-P_F)P\|\le\epsilon\) by inversion of \(E\) on \(P\).
The two supports have equal rank. On each principal-angle plane,
\(P_F\) has diagonal entries \(1-v^2,v^2\) and off-diagonal entry
\(v\sqrt{1-v^2}\), where \(0\le v\le\epsilon\). For
\(0<b<1-\epsilon^2\) and \(a=b\epsilon^2/(1-b-\epsilon^2)\), the matrix
of \(P_F-bP+aQ\) on that plane has positive first diagonal and
determinant \(a(1-b-v^2)-bv^2\ge0\). The inequality also holds on the
shared support and the remaining orthogonal complement, so
\(P_F\succeq bP-aQ\).

The square-root identity is
\(\Delta u_j=(I+S/\sqrt{\lambda_j})w_j\).
On \(\operatorname{ran}F\) the added weight in this squared norm is
at least \(2\sqrt{\mu/\lambda_j}+\mu/\lambda_j\), where
\(\mu=\lambda_1-\delta=191/900\). Thus, with
\((d_0,d_1)=(43/25,29/10)\),
\[
 w_j^\dagger D_j w_j\le\|\Delta u_j\|^2\le\delta^2,\qquad
 D_j=(1+d_j b)P+(1-d_j a)Q .
\]

The range of \(F\) is a graph \(Y=\mathcal U+X\) with \(X=QX\), since
\(H=\mathcal U^\dagger P_F\mathcal U\succeq(1-\epsilon^2)I\).
The projector onto this graph gives \(H^{-1}=I+X^\dagger X\).
Then \(X^\dagger X\preceq (I-H)/(1-\epsilon^2)\) gives
\(\|Xe_0\|<g_0=201/10000\) and \(\|X\|<g_1=451/10000\), using
the separate estimate for \(u_0\). Write \(B=QS\mathcal U\), so
\(QS=BY^\dagger\) by Hermiticity of \(S\) and its range.
The reset mass is \(\operatorname{tr}(B Y^\dagger N Y B^\dagger)\)
and \(B e_j=Qw_j/\sqrt{\lambda_j}\). For \(y=(y_0,y_1)\), the cross term
in \(y^\dagger Y^\dagger N Y y\) is bounded above by
\(2\kappa |y_1|(g_0|y_0|+g_1|y_1|)\) since \(QNu_0=0\) and
\(\|QNu_1\|<\kappa=283/10000\).
Use \(2|y_0 y_1|\le\gamma |y_0|^2+|y_1|^2/\gamma\) and
\(X^\dagger N X\preceq n g_1^2 I\) with \(n=21/225\). This yields
\[
 \ell^F\le w^\dagger\mathcal H_s w,\qquad
 \mathcal H_s=L_s+\operatorname{diag}(\beta_0 Q/\lambda_0,\beta_1 Q/\lambda_1),
\]
where
\[
 \beta_0=2/225+n g_1^2+\kappa g_0\gamma,\qquad
 \beta_1=9/225+n g_1^2+\kappa(2g_1+g_0/\gamma).
\]

For each sign, set \(c_{\rm raw}=(C a_0,C a_1)\) as a stacked column.
Take \((\alpha_0,\alpha_1)=(19660,48751)/10^5\),
\(t=389/100000\), \(b=3/10\), and \(\gamma=49/50\).
The exact \(11\times11\) certificate is positive definite:
\[
 \begin{pmatrix}
 \operatorname{diag}(\alpha_j D_j+t C/\lambda_j)-\mathcal H_s
     & t c_{\rm raw} \\
 t c_{\rm raw}^\dagger & 2[t p_0-(\alpha_0+\alpha_1)\delta^2]
 \end{pmatrix}\succ0.
\]
All eleven Gaussian-rational Schur pivots exceed \(1/10^9\) for each
sign in block and standard-coordinate order. Evaluate on
\((w,1/\sqrt2)\) and insert the two budgets \(w_j^\dagger D_jw_j\le\delta^2\).
This gives \(\ell^F<t p_{\rm lb}(w)\le t p^F\) for either sign
under the full rank-two calibration.

#### Calibrated maps and completed-law retention

The trace norm of \(C-QCQ\) is \((4+9\sqrt3)/225\). Its nonzero
block, in coordinates \(u_0,u_1,e_3\) and in units of \(1/225\), is the
direct sum of \(4\) and
\(\left(\begin{smallmatrix}9&-9/\sqrt2\\-9/\sqrt2&0\end{smallmatrix}\right)\).
Positivity of \(\operatorname{tr}(F Q C Q)\) therefore gives
\(p^F\ge(4-\delta(4+9\sqrt3))/225\), giving
\(\sqrt{p^F}>a_*=1300276/10^7\). The marginal and Weyl give
\(\sqrt q<q_*=193/500\) for \(q=\operatorname{tr}(F)/5\).

Let \(p\) and \(\ell\) be the actual accepting and nonsinglet masses
for the current sign. On a purification of the input, compare \(V'_s S_s\otimes T_s\) and
\(V_s S_s\otimes B_s\) using the two terms
\((V'_s-V_s)S_s\otimes B_s\) and \(V'_s S_s\otimes(T_s-B_s)\).
Their norms on the state are at most \(\tau\sqrt{p^F}\) and
\(\tau\sqrt q\), respectively. Projection onto nonsinglet outputs
is a contraction, so \(\sqrt{\ell}<(\sqrt t+\tau)\sqrt{p^F}+\tau\sqrt q\).
The Alice isometry preserves acceptance mass, hence
\(\sqrt p\ge\sqrt{p^F}-\tau\sqrt q>0\).
For \(x>h\ge0\) the ratio \(((z+\tau)x+h)/(x-h)\) is nonincreasing
in \(x\) and increasing in \(h\) for \(z>0\).
Use \(z=623699/10^7>\sqrt t\), \(x\ge a_*\), and \(h=\tau\sqrt q<\tau q_*\).
The analyzer inequality \(I-M\preceq I-P_-+\eta I\) gives
\[
 \Pr(Y=\mathrm{fail}\mid H,s)
 < \eta+\left(\frac{(z+\tau)a_*+\tau q_*}{a_*-\tau q_*}\right)^2
 = U_{\rm joint}/100.
\]
The denominator is the sum of the two positive sign-specific
acceptance masses. For each original copy, Alice records a sign or
abort, Bob records accept or reject for the matched sign, and the
complete analyzer records \(Y\) on every \(H\) trial, assigning no-click
to failure. The later flag \(R\) extends that completed law. Its retained
failure mass conditional on \(H\) is bounded above by the original
failure mass. Pooling by sign masses gives a pass fraction strictly
greater than \(1-U_{\rm joint}/(100r)\) on \(H\cap R\). A filter applied
before the analyzer requires a separately verified completed law.

#### Calibrated observable witness

Write \(c(t)=(1-t^2)/(1+t^2)\), \(h(t)=2t/(1+t^2)\).
For each sign let \(q_0=e_0-i e_1\), \(z_s=i e_2-s e_4\), and
\[
 x=99/500,\quad
 z_A=-\frac{1-2x^2}{1+2x^2}z_s+\frac{4x}{1+2x^2}e_3,\qquad
 z_B=\frac7{11}z_s-\frac{12}{11}e_3 .
\]
Take \(t_0=10001/10^6,\ t_1=225114/10^7\).
With \(a=c(t_0)a_0+h(t_0)q_0\), \(b=c(t_1)a_1+h(t_1)z_A\), set
\(F_s=aa^\dagger/4+bb^\dagger/9\).
Both rotated raw vectors have norm \(\sqrt2\) and occupy orthogonal
blocks. The two signs share the first line, which uses its projection
when added. Their second blocks add to at most \(4I/9\).
The effect displacements are \(h(t_0)/2\) and \(2h(t_1)/9\) on the two
blocks, both less than \(1/100\) by the rank-one projection distance
formula for equal eigenvalues.

Use the nominal kernel basis with first two vectors \(q_0/\sqrt2\),
\(z_A/\sqrt2\), and any orthogonal third vector, with their corresponding
reset labels. For a fixed alternative kernel basis, an isometric
coordinate change on the reset labels gives the same instrument and
distances. The nonzero adjoint columns of \(V_s S_s\), in qubit order
within each label, are included in the three pairs
\[
 (c(t_0)a/2,c(t_1)b/3),\qquad (h(t_0)a/2,0),\qquad (h(t_1)b/3,0).
\]
Number the six displayed columns from zero. Right-multiply this
adjoint by the direct sum of the real rotation
\(\left(\begin{smallmatrix} c & h \\ -h & c\end{smallmatrix}\right)\)
on pairs \((0,2)\) and \((1,4)\), and the identity elsewhere.
Here \(c=c(\tau/2)\), \(h=h(\tau/2)\). The Alice map is still isometric
on the accepting support and has calibration displacement bounded by
\(\sqrt{2(1-c)}<\tau\).

Choose the adjoint columns of Bob's new map to be
\[
 \frac{\sqrt2}{2}K[c(-\tau/2)a_0+h(-\tau/2)q_0],\qquad
 \frac{\sqrt2}{3}K[c(3\tau/4)a_1+h(3\tau/4)z_B].
\]
They are orthogonal with norms \(1,2/3\), so the map is a contraction.
The displacement columns are orthogonal and their squared norms are
\(2[1-c(-\tau/2)]\) and \((8/9)[1-c(3\tau/4)]\), both less than
\(\tau^2\).

Use the complete analyzer with \(M=(1-\eta)P_-\).
The replay computes the two sign-resolved Born laws by direct signed
products and by the existing branch Gram routine. Both calculations
and both signs give equal results. With \(p,f,m,n\) denoting pooled accept,
singlet, analyzer pass, and analyzer fail, respectively, we have
\(m=(1-\eta)f\) and \(n=p-m\). The Alice abort probability is \(32/45\).
The matched Bob reject probability on each sign
is \(13/90-p/2\). Keep all failures, each pass with probability
\(\alpha=99n/m\), and nothing off \(H\). Conditional on \(H\), the four
cells on each sign in order pass-retain, pass-discard, fail-retain,
fail-discard are \((99n,m-99n,n,0)/(2p)\). This gives retained pass
\(99/100\) at the exact fraction
\[
  r_{\rm joint}=\frac{100n}{p}
  =\frac{49224360187292405739799650282754636483899783178565959621593947697135357922952408167174916073001132538942425013532147201271298689571119729734467}
        {127401489831180879217550843272819115963128546004114088356997500288885672807164837991676609945570856611316083869118459871722590748307454573446700}.
\]
Failure-first thinning violates the strict floor at every
\(0<r<r_{\rm joint}\), including \(193/500\), which lies above
\(r_{\rm new}\).

#### Unrestricted witness with a tilted analyzer

Start with the preceding witness and put \(d_+=1\),
\(d_-=1-10^{-12}\). Multiply the second supported square-root
eigenvalue by \(d_s\), so its effect eigenvalue is \(2d_s^2/9\).
Let \(U\) act on the ordered pair \(q_0,(1+i)e_3\) by
\(\left(\begin{smallmatrix}c&-h\\h&c\end{smallmatrix}\right)\) with
\((c,h)=(c(10^{-6}),h(10^{-6}))\), and act as the identity on its
orthogonal complement. These equal-length orthogonal vectors lie in
both reference kernels. Conjugate both scaled effects by \(U\).
The common first line and the bound \(4I/9\) on the second blocks
give the paired effect budget before conjugation. Rank two persists
since \(d_s>0\), and the replay checks positive Schur pivots in both
\(\delta I\pm(F_s-E_s)\) after the change. The traces differ, ruling
out cross-sign reflection. Both \((0,3)\) entries are nonzero, ruling
out commutation with \(\operatorname{diag}(1,1,-1,-1,-1)\).

For the Alice decoder, \(U\) fixes the nominal support and transports
the reset labels by a unitary \(L_s\) with \(V_sU=(I\otimes L_s)V_s\).
If \(V'_s\) is the preceding calibrated decoder, use
\((I\otimes L_s)V'_sU^\dagger\) on the rotated actual support.
Its distance from \(V_s\) there equals the preceding aligned distance.
The label unitary disappears when tracing out the environment, so the
replay applies \(U\) to the scaled Alice adjoint columns. Use the
preceding matched Bob maps.

Write \(\psi_\pm=(|01\rangle\pm|10\rangle)/\sqrt2\), set
\(v=-43/10^8\), \(z=c(v)\psi_-+h(v)\psi_+\), and take the common analyzer
\(M=\ell P_z\) with \(\ell=1-\eta+h(v)^2/\eta\). The replay checks
\(0<\ell\le1\) and \(\ell h(v)^2\le\eta(\ell-1+\eta)\). On the Bell
plane the trace and determinant of \(M-P_-\) are \(\ell-1\) and
\(-\ell h(v)^2\). The two inequalities give \(-\eta I\preceq M-P_-\preceq
\eta I\), with zero difference off the plane.

Compute each sign's accepting mass \(p_s\) and its pass mass \(m_s\)
by signed products and independently by the branch Gram. Write
\(n_s=p_s-m_s\), \(p=\sum_s p_s\), \(m=\sum_s m_s\), and \(n=\sum_s n_s\).
Complete \(M,I-M\) on every herald. After this readout keep every
failure and keep each pass with probability \(\alpha=99n/m\).
The four cells on sign \(s\), conditional on \(H\), are
\((\alpha m_s,(1-\alpha)m_s,n_s,0)/p\). Their outcome marginals are
\(m_s/p,n_s/p\), using the pooled denominator even though \(p_+\ne p_-\).
Off \(H\), Alice abort and matched Bob reject have masses
\(1-\sum_s\operatorname{tr}F_s/5\) and \(\operatorname{tr}F_s/5-p_s\),
respectively.

The replay gives \(r_{\rm tilt}=100n/p\) exactly, with
\[
 r_{\rm joint}<\frac{96593}{250000}<r_{\rm tilt}
 <\frac{386373}{10^6},\qquad r_{\rm tilt}-r_{\rm joint}>\frac{7}{10^7}.
\]
The retained pass fraction is \(99/100\) at \(r_{\rm tilt}\) and falls
strictly below \(99/100\) at \(96593/250000\) under failure-first
thinning. The scalar maxima of the unrestricted and diagonal classes
remain open.

#### Diagonal submodels

Suppose both effects commute with \(J=\operatorname{diag}(1,1,-1,-1,-1)\).
The two blocks each have a nominal positive line of weight
\(\lambda_j>\delta\), so rank two forces one positive line per block.
The principal-angle and square-root bounds in each block now use
\(\epsilon_j=\delta/\lambda_j\), \(\mu_j=\lambda_j-\delta\), and
\((d_0,d_1)=(59/20,29/10)\). The reset quadratic form has zero mixed
term between the two blocks. The norm of \(N\) in the first block is
\(20/225\). Thus the reset weights become
\[
 \beta_0=2/225+(20/225)g_0^2,\qquad
 \beta_1=9/225+n g_1^2+2\kappa g_1 .
\]
Use \(b=31/100\), \((\alpha_0,\alpha_1)=(19498,48480)/10^5\),
and \(t=773/200000\) in the same pencil, restricted to the two
coordinates of \(w_0\) in the first block, the three of \(w_1\) in the
second, and the scalar coordinate. Each of the six pivots exceeds
\(1/10^9\) on both signs. The transfer with \(z=621692/10^7>\sqrt t\)
gives this submodel's strict upper endpoint
\[
 U_J=\frac{10637949381628318429501}{26397861603785156250000}.
\]
The calibrated witness above lies in this submodel.

There is a separate reduction when \(F_-=D F_+D\) for
\(D=\operatorname{diag}(1,1,1,1,-1)\). With \(P_\pm=(I\pm D)/2\),
the effect budget becomes \(2P_\pm F_+P_\pm\preceq P_\pm\).
The signed table is covariant under \(D\otimes D\), and this
reflection interchanges the reference signs, with the corresponding
unitary identification of the reset labels. Each pooled ratio is
an acceptance-weighted average of the sign ratios. Either branch
can be reflected to the other with the same analyzer, so the
worst pooled ratio in this submodel equals its worst single-sign
ratio under the displayed effect budget. The witness above has
this reflection symmetry as well. The full bound applies under
reflection alone, and \(U_J\) applies when the effects also commute
with \(J\). Whether the reflection-constrained maximum equals the
full maximum remains open.

### Attainment of the uniform endpoint

In fixed finite aligned environments the supremum defining
\(r_{\rm unif}\) is a maximum. Write \(W_s=V'_s\sqrt{F_s}\) and use
\[
 W_s^\dagger W_s=F_s,\qquad
 (W_s-V_s\sqrt{F_s})^\dagger(W_s-V_s\sqrt{F_s})\preceq\tau^2 F_s.
\]
The second inequality is the aligned calibration because \(\sqrt{F_s}\)
maps onto the actual support. Conversely \(W_s(\sqrt{F_s})^+\) is
isometric on that support by the first equality. The two positive
eigenvalues have the fixed lower bounds above, so rank two remains
closed within the calibrated class. These constraints, the contraction
and analyzer constraints, and the effect budgets give a closed bounded
set of matrices. Its pooled failure fraction is continuous since the
pooled acceptance has a uniform positive lower bound.

If arbitrary aligned environment dimensions with reference padding are
allowed, keep the reference subspaces fixed and compress the additional
environment components isometrically. Per sign there are at most four
additional Alice components from a rank-two input support and two
output coordinates, and at most ten Bob components from five input
coordinates and two output coordinates. The reference spans on the
two signs together have dimensions at most eight for Alice and two
for Bob. Environments of dimensions \(16\) and \(22\), respectively,
therefore suffice and preserve the map norms and Born probabilities.
In these classes the worst calibrated law attains \(99/100\) at
\(r_{\rm unif}\) by the failure-first flag, so the strict uniform
floor holds exactly for \(r>r_{\rm unif}\). The maximizing instrument
and the exact cutoff value remain open.

## Exact replay

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-separable-herald.py
~~~

The replay follows the signed table and verifies the branch Grams,
both failure-effect decompositions, the rank-two leakage constants,
and the numerical upper brackets. For the perturbation bounds it
checks the conditional marginals, rational endpoints, and the
rank-five witness with the pooled acceptance denominator.
It also checks the simultaneous calibration endpoints and pools both
analyzer outcomes in an exact two-sign fixture with unequal branch
acceptance probabilities.
The joint calibration check verifies the larger rank-two map budget,
the complete analyzer denominator and the retention examples.
The rank-two retention check certifies the sharpened radical bound,
the strict reserve at the rational cutoff, and the attaining physical
fixed-law flag with both analyzer effects and all abort probabilities.
The improved bracket check certifies the two projected support Grams,
the rational sufficient endpoint, and the stronger complete witness
with its fixed-law equality flag.
The joint bound checks the positive eleven-by-eleven full certificate and
six-by-six family-diagonal certificate for each sign, the outward rational
calibration bounds, and the complete observable witness with its
post-analyzer flag and equality point. The unrestricted witness check verifies the
tilted analyzer, both effect displacements, and the strict improvement
with the full sign-resolved law.
