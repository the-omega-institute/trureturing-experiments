# Exact singlet success with a separable instrument

One copy of the canonical normalized five-by-five octonion Gram admits a complete separable instrument that heralds the two-qubit singlet with probability $513/800$. Its eight success maps and its failure maps are all products after refining their flags. Finite fixed local instruments and one-way local communication have sharp rate $16/25=512/800$ on the same input. For complete separable instruments the rate lies in $[513/800,18/25]$. The positive semidefinite witness below also gives $56/75$ as an upper bound under the sole joint success-effect constraint. [Canonical Gram and local-instrument bound](flat-product-fixed-herald-singlet.md)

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

## Upper bound for complete separable instruments

Partial transposition of the input and output replaces Bob's factor of each product Kraus map by its coordinate conjugate. The resulting map on the output with classical flags is completely positive and trace-preserving by the partially transposed completeness identity. It contracts the trace norm on Hermitian inputs. The success flags contribute trace norm $2p$, since the two-qubit singlet has partially transposed trace norm $2$. The other flags contribute at least their total trace $1-p$.

The signed table gives raw Gram eigenvalues $5,4,4,4,2,2,2,2$ and seventeen zeros, by the multiplicities of the eight signed output labels. The complement identity gives $\rho^\Gamma=(2I-C)/25$, so its negative eigenvalues sum to $-9/25$ and its trace norm is $43/25$. Thus $1+p\le43/25$, giving $p\le18/25$. This bound also applies to finite-round local operations with classical communication, whose branch maps are product Kraus terms and whose full instrument is complete. [Finite-dimensional LOCC and separable instruments](https://arxiv.org/abs/1210.4583)

For one-way communication the sharper $16/25$ bound follows from the existing per-sender-flag estimate. For each sender flag $a$ the receiver may choose a fresh finite instrument with $\sum_b B_{b\mid a}B_{b\mid a}^\dagger\preceq I$. The bound $25\sum_b p_{ab}\le4\operatorname{tr}(P_H A_a A_a^\dagger)$ only uses that budget for the fixed $a$. Summing over $a$ gives $16/25$. Signed octonion conjugation relates the swapped restricted Gram to the original by local unitaries, so either wing can send. The two-success-outcome construction attains the bound with the receiver holding the final accept bit. In this schedule both wings can draw their settings independently at a prescribed later time on every trial. [Sharp finite local instruments](flat-product-fixed-herald-singlet.md)

The exact optimum of complete separable instruments and the optimal success of interactive local filtering on this input remain open. The preparation and phase-preserving transport of the two registers in the chapter's spacetime model remain open. [Chapter issue #8449](https://github.com/the-omega-institute/trureturing-books/issues/8449)

## Exact replay

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-separable-herald.py
~~~

The replay follows the existing signed table and verifies the branch Grams, both effect bounds and the failure-effect decomposition.
