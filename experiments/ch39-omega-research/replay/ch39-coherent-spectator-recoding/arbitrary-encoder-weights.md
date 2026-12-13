# Necessary public weights with arbitrary Kraus supports

Every exact three-public realization of the decoded endpoint on \((A,B,S)=(0,32,16)\) has \(p_j>13967/100000\) for each label. The encoder and decoder Choi ranks at label \(j\) are each at least \(\lceil16p_j\rceil\ge3\), and their sum is at most 16. These ranks are consequences of the channel equations. The weight proof allows arbitrary complex CPTP branches, including overlapping and noncommuting Kraus supports.

The channel model uses three positive input-independent probabilities summing to one, inert references, and two stages whose only shared systems are the decoded cut and the public label. Each stage has a fresh environment, independent across stages conditional on the label, and discards it. Each standalone average is exactly \(D\otimes\mathrm{id}_S\), where \(D(M)=\operatorname{tr}(M)I_4/4\). The matched average is exactly \(\Lambda_*\otimes\mathrm{id}_S\), with
\[
\Lambda_*(M)=D(M)-\frac14\sum_{\alpha=1}^3 k_\alpha
   [\sigma_\alpha\otimes I,[I\otimes\sigma_\alpha,M]],
\qquad (k_1,k_2,k_3)=(6/41,6/41,23/164).
\]
The specialized common Bell-shift encoder hypothesis gives a separate exclusion for all positive weights through the bound \(267/584<153/328\). For arbitrary supports, three-public feasibility above the weight cutoff and the optimal cutoff remain open. [Calibrated endpoint](https://github.com/the-omega-institute/trureturing-experiments/blob/896d5c60ec82f6329c980ef06552c90271dc86d8/experiments/ch39-omega-research/replay/ch39-coherent-spectator-recoding/replay.py#L171-L187) · [Common Bell-shift bound](common-bell-shift.md)

## Choi effects and the singlet-row bound

Use unnormalized, reference-first Choi matrices \(J(\Phi)\) and Hilbert–Schmidt vectors \(|M)\) with inner product \((M|N)=\operatorname{tr}(M^\dagger N)\). The calibrated Bell chart has \(e_0=(Y\otimes I)|\Phi^+\rangle\) and \(e_\alpha=-i(Y\otimes\sigma_\alpha)|\Phi^+\rangle\) in \(X,Y,Z\) order. The payload Choi matrix has rank 15 and kills \(|H)\) for \(H=\operatorname{diag}(-30,64,64,66)\) in this chart. Write \(\Pi_0=|e_0\rangle\langle e_0|\). Its singlet return is \(q_*=\operatorname{tr}[\Pi_0\Lambda_*(\Pi_0)]=153/328\). [Pinned payload Choi construction](https://github.com/the-omega-institute/trureturing-experiments/blob/59f9a304243646a50b385795ab0a2b50e2dae963/experiments/ch39-omega-research/replay/ch39-four-label-serial/replay.py#L55-L82)

In each standalone positive Choi sum, the weighted branch lies below the reset Choi operator, whose spectator factor has support \(\mathbb C|I_S)\). Each branch Kraus operator therefore factors with \(I_S\). The resulting payload CPTP maps \(A_j,B_j\) satisfy
\[
\sum_jp_jA_j=\sum_jp_jB_j=D,\qquad \sum_jp_j B_jA_j=\Lambda_*.
\]
Tensoring with the spectator identity preserves Choi rank.

Denote left multiplication on the payload Hilbert–Schmidt space by \(L\). Set \(X=L_{\Pi_0}\), \(T=L_{H/66}\), \(\mu=5/11\) and \(c=1-\mu^2=96/121\). Then \(XT=TX=-\mu X\) and \(T^2\preceq I-cX\). For Kraus operators \(A_{ja},B_{jb}\), define the weighted effects
\[
E_j=4p_j\sum_a|A_{ja}^\dagger)(A_{ja}^\dagger|,\qquad
F_j=4p_j\sum_b|B_{jb})(B_{jb}|.
\]
The two reset equations give \(\sum_jE_j=\sum_jF_j=I_{16}\). Both effects have trace \(16p_j\) by trace preservation, and their ranks equal those of the corresponding Choi matrices since adjoint preserves the dimension of the Kraus span. The matched kernel implies \(\operatorname{tr}(HB_{jb}A_{ja})=0\) for every pair at label \(j\), since the kernel quadratic form of the positive matched sum is a sum of squared Kraus amplitudes. Also \((B_{jb}|T|A_{ja}^\dagger)=\overline{\operatorname{tr}(HB_{jb}A_{ja})}/66\). Thus \(F_j\) annihilates \(T\operatorname{ran}E_j\), so
\[
F_j\preceq I-P_{T\operatorname{ran}E_j},
\]
where \(P\) denotes the orthogonal projection onto the indicated subspace. Invertibility of \(T\) gives the rank sum bound 16. Since each effect is a positive contraction of trace \(16p_j\), each rank is at least \(\lceil16p_j\rceil\) and \(p_j\le1/2\).

Let \(G_j=(XE_jX)|_{\operatorname{ran}X}\) and \(C_j=(XF_jX)|_{\operatorname{ran}X}\). In the column coordinates of the singlet row these are \(4p_j\overline{A_j(\Pi_0)}\) and \(4p_j\overline{B_j^*(\Pi_0)}\), with adjoint channel \(B_j^*\). Consequently
\[
\sum_jG_j=\sum_jC_j=I_4,\quad
\operatorname{Tr}G_j=4p_j,\quad 0\preceq C_j\preceq4p_j I_4,\quad
x_j=p_j\operatorname{tr}[\Pi_0 B_jA_j(\Pi_0)]
    =\frac{\operatorname{Tr}(G_j C_j)}{16p_j}\le p_j.
\]
Here \(\operatorname{Tr}\) denotes the trace on the compressed space, and \(\sum_j x_j=q_*\).

For an isometry \(W\) onto \(\operatorname{ran}E_j\), let \(K=XW\) with range in the compressed space. We have \(G_j\preceq KK^\dagger\) because \(E_j\) is a contraction. The projection onto \(T\operatorname{ran}E_j\) is \(TW(W^\dagger T^2W)^{-1}W^\dagger T\). Its compression obeys
\[
\mu^2 K(W^\dagger T^2W)^{-1}K^\dagger
\succeq\mu^2 K(I-cK^\dagger K)^{-1}K^\dagger
=\mu^2 KK^\dagger(I-cKK^\dagger)^{-1}
\succeq\mu^2 G_j(I-cG_j)^{-1}.
\]
The two order comparisons use order reversal of inversion and \(t/(1-ct)=((1-ct)^{-1}-1)/c\). Subtraction from \(I_4\) gives \(C_j\preceq f(G_j)\) for \(f(t)=(1-t)/(1-ct)\). The second derivatives of \(f(t)\) and \(tf(t)\) are \(-2c\mu^2/(1-ct)^3\) and \(-2\mu^2/(1-ct)^3\). Scalar Jensen on the spectrum of \(G_j\) therefore gives \(\langle w,C_jw\rangle\le f(\langle w,G_jw\rangle)\) for unit \(w\) and \(x_j\le f(p_j)/4\) after taking the trace against \(G_j\).

## Pair bound

Fix an arbitrary label of weight \(p\) and order its complementary weights \(u\le v\). Subscripts \(p,u,v\) denote the chosen labels, with ties assigned in either order. For \(Z=G_u-G_v\), let \(Z_\pm\) be the positive and negative parts, both positive semidefinite. The two reset sums give
\[
\operatorname{Tr}(G_u C_u+G_v C_v)
=\tfrac12\operatorname{Tr}[(I-|Z|-G_p)(I-C_p)]
 +\operatorname{Tr}(Z_+ C_u+Z_- C_v).
\]
The map \(w\mapsto(G_u^{1/2}w,G_v^{1/2}w,G_p^{1/2}w)\) is an isometry. Compressing \(\operatorname{diag}(I,-I,0)\) and its square gives \(Z^2\preceq I-G_p\), by inserting the isometry's range projection below the identity in the square. Spectral calculus yields \(|Z|\preceq(I+Z^2)/2\), so \(I-|Z|\succeq G_p/2\). Expand the trace and apply this bound against \(C_p\succeq0\). The upper bound is
\[
\tfrac12\operatorname{Tr}(I-|Z|)
+\operatorname{Tr}(Z_+ C_u+Z_- C_v)-2p+4p x_p.
\]
In the eigenbasis of \(Z\), let \(d\) be the absolute eigenvalue, \(a\) the larger of the two complementary encoder diagonals, and \(b=\langle w,G_pw\rangle\). Then \(d=2a-1+b\) and \(0\le b\le1-a\). The decoder diagonal selected by the sign of \(Z\) is at most \(f(a)\), so the first two trace terms contribute at most \((1-d)/2+d f(a)\) on that vector. After subtracting \(b/4\) the expression is affine in \(b\). At \(b=0\) it is \((1+\mu^2)a f(a)\le(1+\mu^2)/(1+\mu)^2=73/128\) by \((1-(1+\mu)a)^2\ge0\). At \(b=1-a\) it is \((1-a)/4+a f(a)\), whose deficit from \(73/128\), multiplied by \(1-ca\), is
\[
(97/121)a^2-(243/242)a+41/128>0.
\]
The discriminant is \(-8825/468512\). Summing and using \(\sum_w b=4p\) proves
\[
16u x_u+16v x_v\le 73/32-p+4p x_p.
\]
For \(p\le13/100\), use \(u\ge1/2-p\), \(x_p\le p\), and \(x_u\le f(1/2-p)/4\). Dividing the pair bound by \(16v\) and adding \((1-u/v)x_u+x_p\) gives
\[
q_*\le p+\frac{73/32-p+4p^2}{16v}
 +\left(1-\frac uv\right)\frac{f(1/2-p)}4.
\]
With \(u=1-p-v\), the \(1/v\) coefficient is negative. Its first contribution is at most \(73/512\), and the subtracted contribution is at least \((87/100)f(1/2)/4>73/512\), using that \(f\) decreases. Hence \(v=1/2\) upper bounds this expression by \(73/256+7p/8+p^2/2+p f(1/2-p)/2\), increasing on the test interval. At \(p=13/100\), the upper bound is \(159103049/341920000\), below \(q_*\) by \(15994991/14018720000\).

## Weighted pair bound

Let \(\rho=u/v\in(0,1]\) and \(Z_\rho=G_u-\rho G_v\). Write \(M=G_u-(Z_\rho)_+\). The exact complementary trace identity is
\[
16u(x_u+x_v)=\operatorname{Tr}[M(I-C_p)]
 +\operatorname{Tr}[(Z_\rho)_+C_u+(Z_\rho)_-C_v].
\]
Solving for \(G_u\) from \(G_u+G_v=I-G_p\) gives
\[
M=m_0(Z_\rho)-\frac{\rho}{1+\rho}G_p,\qquad
m_0(z)=\min\!\left\{\frac{z+\rho}{1+\rho},\frac{\rho(1-z)}{1+\rho}\right\}.
\]
Put \(\kappa=\rho/(1+\rho)^2\). For \(z\in[-\rho,1]\), both terms of the minimum are at least \(\kappa(z+\rho)(1-z)\) by \(1-z\le1+\rho\), \(z+\rho\le1+\rho\), and \(\rho\le1\). The isometry used above with \(\operatorname{diag}(I,-\rho I,0)\) yields \(Z_\rho^2\preceq G_u+\rho^2G_v\). Therefore
\[
(Z_\rho+\rho I)(I-Z_\rho)
=\rho I+(1-\rho)Z_\rho-Z_\rho^2
\succeq \rho G_p,\qquad M\succeq-\kappa G_p.
\]
It follows that \(-\operatorname{Tr}(M C_p)\le16p\kappa x_p\). This order comparison controls the full trace, including off-diagonal entries.

In each unit eigenvector \(w\) of \(Z_\rho\), denote the diagonals of \(G_u,G_v,G_p\) by \(a,d,b\) respectively, so \(a+d+b=1\) and each entry is nonnegative. The diagonal of \(M\) is \(\min(a,\rho d)\). Applying the decoder diagonal bound to the positive and negative parts gives
\[
\begin{aligned}
16u(x_u+x_v)&\le\sum_w L_\rho(a_w,d_w)+16p\kappa x_p,\\
L_\rho(a,d)&=
\begin{cases}
a f(a)+\rho d(1-f(a)),&a\ge\rho d,\\
\rho d f(d)+a(1-f(d)),&a\le\rho d.
\end{cases}
\end{aligned}
\]
The single observable \(Z_\rho\) supplies the eigenbasis. The other effects enter through operator order or individual quadratic forms.

## Rational cutoff certificate

If \(p\le p_0=13967/100000\), then \(v\le1/2\) gives \(\rho=(1-p-v)/v\ge1-2p\ge\rho_0=36033/50000\). In this interval the affine majorant \(L_\rho(a,d)\le A(\rho)+B(\rho)a+C(\rho)b\) uses linear interpolation of the following coefficients.

| \(\rho\) | \(A\) | \(B\) | \(C\) |
| --- | --- | --- | --- |
| \(36033/50000\) | \(89889/250000\) | \(13967/50000\) | \(-1469/25000\) |
| \(1\) | \(73/128\) | \(0\) | \(-7/25\) |

Extend the first branch formula to the whole triangle \(a,d\ge0,\ a+d\le1\). At fixed \(a\) it is affine in \(d\), so test \(d=1-a,0\) against the proposed plane. For the second branch fix \(d\) and test \(a=1-d,0\). With \((1-t)(1-f(t))=\mu^2t f(t)\), the edge tests have the form \(K t f(t)\le I_0+I_1t\) for the four triples
\[
(1+\rho\mu^2,A,B),\quad(\rho+\mu^2,A+B,-B),\quad
(1,A+C,B-C),\quad(\rho,A+C,-C).
\]
Multiplication of the deficit by \(1-ct>0\) gives the quadratic
\[
(K-c I_1)t^2+(I_1-cI_0-K)t+I_0.
\]
At each endpoint in \(\rho\) the leading coefficients are positive and the discriminants are nonpositive, as checked by the replay. Because each coefficient depends affinely on \(\rho\), the inequalities hold on the full closed interval.

Summing the plane uses \(\sum_w a_w=4u\) and \(\sum_w b_w=4p\). Divide by \(16u\), add \(x_p\) and use \(x_p\le p\) and \(u=\rho(1-p)/(1+\rho)\) to obtain
\[
q_*\le p+\frac{B(\rho)}4+
\frac{(1+\rho)(A(\rho)+C(\rho)p)}{4\rho(1-p)}
+\frac{p^2}{(1-p)(1+\rho)}.
\]
The first three terms increase in \(p\) at fixed \(\rho\) because \(A(\rho)+C(\rho)>0\) at both endpoints and hence throughout. Take \(p=p_0\) in those terms. The final term is at most \(195077089/14803354178\), its value at \(p=p_0,\rho=\rho_0\). Subtract this upper bound on the sum from \(q_*=153/328\) and multiply by \(4\rho(1-p_0)\). The result is a quadratic in \(\rho-\rho_0\) with coefficients, constant first,
\[
\frac{25405904399372137}{881838250000000000000},\qquad
-\frac{17323495185982063}{61583174188750000000},\qquad
\frac{60468673}{279340000}.
\]
Completing the square gives a positive lower bound. Dividing that lower bound by \(4(1-p_0)\), an upper bound on \(4\rho(1-p_0)\), gives a gap strictly greater than \(1/130000\). Thus the upper bound on the return for \(p\le p_0\) is strictly below \(2486209/5330000=153/328-1/130000\). The contradiction applies to each label. Since \(16p_0>2\), the trace rank inequalities imply the stated lower bound of three on both stages.

## A feasible singlet-compression control

The singlet compression alone permits equal public weights and return \(153/328\). Let \(v_1=(1,0)\), \(v_2=(-1/2,\sqrt3/2)\), and \(v_3=(-1/2,-\sqrt3/2)\). The rank-two projections \(P_j=|v_j\rangle\langle v_j|\otimes I_2\) sum to \(3I_4/2\). With \(p_j=1/3\), set
\[
G_j=2P_j/3,\qquad C_j=aG_j+(1-a)I_4/3,\qquad a=71/82.
\]
Both families sum to \(I_4\) and each effect has trace \(4/3\). On \(P_j\) and its complement the two eigenvalues of \(C_j\) are \(51/82\) and \(11/246\). These meet the bounds \(C_j\preceq f(G_j)\) and \(C_j\preceq4p_j I_4\). The total singlet return is \((1+a)/4=153/328\). The same compression attains \(1/2\) at \(a=1\). These matrices provide a feasible point for the four-dimensional effect inequalities. The general three-label problem retains the uncompressed Kraus support equations and full matched Choi target.

## Reproduce

Run from this directory with Python 3 and its standard library.

~~~sh
python3 -IB arbitrary-encoder-weights.py
~~~

The replay obtains the complete Bell-coordinate payload Choi matrix from physical Pauli actions and checks its full numerator digest against the pinned four-label target, in row-major reference-first order with denominator 328. It checks trace preservation, the kernel and all principal minors in the four XOR sectors. It also transforms back to computational coordinates and checks the decoded output digest on all 64 matrix units, including all 32 off-diagonal in \(S\), against the pinned coherent recoding target. The remaining checks are the scalar arithmetic in the two pair bounds and the singlet-compression control. [Pinned payload construction](https://github.com/the-omega-institute/trureturing-experiments/blob/59f9a304243646a50b385795ab0a2b50e2dae963/experiments/ch39-omega-research/replay/ch39-four-label-serial/replay.py#L55-L82) · [Pinned decoded action and output order](https://github.com/the-omega-institute/trureturing-experiments/blob/896d5c60ec82f6329c980ef06552c90271dc86d8/experiments/ch39-omega-research/replay/ch39-coherent-spectator-recoding/replay.py#L199-L242) · [Exact replay output](arbitrary-encoder-weights.json)
