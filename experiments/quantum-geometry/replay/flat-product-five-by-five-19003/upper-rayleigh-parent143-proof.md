# Fixed Rayleigh exclusion for R115 parent 143

At the inclusive score $19003/1000$, the result excludes every actual collision triple in the closed hull
\[
[93/2048,1491/32768]\times[271/2048,2169/16384]\times[5133/32768,321/2048].
\]
The coordinates are $(s,t,r)$. The six closed canonical leaves have empty suffixes and tags 559, 560, 561, 908, 909 and 1180. Their R116 binary addresses are 000100, 100000, 100100, 100010, 100110 and 110100, respectively. The global threshold remains open.

## Physical collision and covariance

Let $C_{\rm amb}$ be a real PSD Gram of arbitrary rank on $\mathbb R^5\otimes\mathbb R^5$ with unit cap on all real product vectors, and let $S$ be the raw leading-five eigenvalue sum with multiplicity and zero padding. With orthonormal leading eigenvectors $v_j$, set $A(z)=\sum_j z_j\sqrt{\lambda_j}\operatorname{mat}(v_j)$. Positivity of the omitted modes bounds the squared norm of the five product evaluations by $\|x\|^2\|y\|^2$. Thus $\|A(z)\|_{\rm op}\le\|z\|$ and the coefficient covariance is $M=\operatorname{diag}(\lambda_1,\ldots,\lambda_5)$. The #2722 subclass bound $S\le19$ for $\lambda_1\ge4$ gives $s^2=4-\lambda_1>0$.

The rational-cover reduction gives a unit direction $a$ with equal fourth and fifth singular values. If a strict gap held everywhere, the leading four-plane bundles over $\mathbb{RP}^4$ would satisfy $E_L\simeq E_R\otimes L$ for the tautological line $L$. Put $x=w_1(L)$. A line complement gives $w(E_R)=1+\alpha(x+x^2+x^3+x^4)$, while the twist has $w_2=(\alpha+3\alpha+6)x^2=0$. Equality of $w_1$ then makes both line complements trivial. The twisted $w_4=x^4\ne0$ contradicts $w_4(E_L)=0$.

Apply the full orthogonal left and right singular-frame changes for $A(a)$ to every slice. The pinned Lean skew theorem applies to the real linear skew map on the four-dimensional coefficient complement of $a$. Normalize the supplied nonzero parameter to a unit $b$. Then $P=A(a)$ is diagonal nonnegative and $W=A(b)=H+K$ has $H$ symmetric and $K$ skew of rank at most two. The cap gives
\[
(x^TPy)^2+(x^T(H\pm K)y)^2\le\|x\|^2\|y\|^2
\]
by coefficient orthonormality and transposition. For $X=I-P$, $Y=I+P$, test the symmetric part of the pencil at $(1-v^2,-2v)$. This gives $X+2vH+v^2Y\succeq0$ for all real $v$. The #2722 PSD block completion gives $Z$ with symmetric part $H$ and $Z=X^{1/2}LY^{1/2}$ for a single real contraction $L$. Its cone separation argument uses the rank-one tests with columns $(u,vu)$ and the vertical PSD blocks, by regularization of the dual block. Since $Y>0$, the Schur complement produces the contraction, with zero rows when $X$ is singular.

For the collision branch, put $d_j=1-p_j^2$. The collision slice has energy at least $\lambda_5\ge S-4\lambda_1>3$, hence $\sum_j d_j<2$. The weighted completion and $\|K\|_F^2\le2$ bound the pair's energy by 7 plus its positive edge corrections. There must be a positive edge, since the pair's energy is at least $S-3\lambda_1>7$. Positivity requires $d_j+d_k>1$. The two largest deficits are both $d=1-t>1/2$ and their mutual correction vanishes. An edge among the other three indices would force the total deficit above two. Two distinct neighbors of the repeated pair would give two disjoint positive edges. Thus one other index of deficit $r$ supports both positive edges. Permute to $P=\operatorname{diag}(p_1,p_2,\sqrt{1-r},\sqrt{t},\sqrt{t})$ and retain the same witness and completion. These are the coordinates in the canonical ledger.

The R101 cutoff uses the same ambient coefficient spectrum. Its auxiliary slice choices apply to the contractive leading-five pencil. If $\lambda_4\ge7957/2000$, it gives $\lambda_5\le5128/1721<3$, contradicting the energy floor. Write $\Lambda=\lambda_1=4-s^2$, $h=3/1000+3s^2$, $k=2t-r$, $D=2-p_1^2-p_2^2$, $q=3+k-D$, $w^2=\|W\|_F^2$ and $C=\operatorname{tr}(PH)$. Compression to $(a,b)$ then gives
\[
 (3+h+43/2000)I\prec\Gamma=
 \begin{pmatrix}q&C\\C&w^2\end{pmatrix}\preceq\Lambda I .
\]
The floor comes from $S-3\Lambda-\lambda_4$ and the trace satisfies $x_0=\operatorname{tr}\Gamma-7-h\ge0$ by the bound on the other three coefficient energies. In particular $0\le D<k-h-43/2000$. On the hull this gives the upper endpoint $40599569/524288000<\min(t_{\rm lo},r_{\rm lo},1/2)$.

## Fixed Rayleigh direction

Use the single-contraction estimates of the parent127 proof. Set $F=\sqrt{(1-t)r}-\sqrt{t(1-r)}-(r-t)$, $\epsilon=F-h$, $\ell=2-\|K\|_F^2$, and use its mismatch cost $m_b$ and budget $R=\epsilon-m_b$. The weighted completion gives $x_0+\ell+\mu_i V_i/2+\mu_B V_B/2+S_R+S_C\le R$ with nonnegative terms. This step uses rank at most two, and $\ell\le\epsilon<2$ then proves rank exactly two before the support projector is used. The coordinate guards give $0<h<F\le 2\sqrt{(1-t)r}$ and $0\le f=m_b/\epsilon\le1$.

Let $J=\{1,2\}$, $E=\{3,4,5\}$ and $T_I=\operatorname{tr}(P_IH_{II})$. The parent127 inequalities give a lower singular bound $g>0$ for $H_{EE}$, a floor $\mathcal L$ for $|T_E|$, and $y^2\le G(R-x_0-\ell)$ for $y=\|H_{EJ}\|_F$. Averaging the two product deficits gives $S_*=I-H^2-K^TK\succeq0$. With orthonormal columns $U$ spanning the skew support, $\|HU\|_F^2\le\ell$ and $g\|U_E\|_F\le\sqrt\ell+y$. At $e_j$ the two-column Gram deficits give $p_j^2H_{jj}^2\le(1-p_j^2)(S_*)_{jj}$, including $p_j=1$. Applying Cauchy–Schwarz to $T_J$ yields
\[
 |T_J|^2\le D[\ell+(1-\ell/2)\|U_E\|_F^2-y^2-2H_{12}^2]
 \le D(R-x_0)(1+(1+G)/g^2).
\]
The band kernel bounds the multiplier by $V$, giving $|C|\ge\mathcal L-\sqrt{VD}$.

Take $a_0=1/3$, $\beta=1-a_0^2$ and choose the sign of $a$ to make the mixed term nonnegative, with positive sign at zero. The Rayleigh value in the unit direction proportional to $b+\operatorname{sign}(C)a_0a$ is at least
\[
 \frac{7+h_{\rm lo}-\beta(3+k_{\rm hi})+
       2a_0\mathcal L+\beta D-2a_0\sqrt{VD}}{1+a_0^2}.
\]
The quadratic in $\sqrt D$ attains its minimum at the clamp of $a_0^2V/\beta^2$ to the band in $D$. Directed rational arithmetic and squared comparisons cover 12 closed intervals in $D$ and 12 in $f$. The least certified lower bound exceeds $4+1/200$ by an amount in $[211384475,211384476]/10^{12}$. Hence the largest eigenvalue of $\Gamma$ exceeds $\Lambda$ by more than $740513/104857600$, contradicting the physical compression. This excludes the entire closed hull in the original Gram model.

For any contractive real square pencil at a unit coefficient $z$ put $E(z)=\|A(z)\|_F^2$. The individual caps $\sigma_i^2\le1$ give $\operatorname{rank}A(z)\ge\lceil E(z)\rceil$ and bound the sum of the smallest $j$ squared singular values below by $E(z)-(n-j)$ in size $n$. Multiplying the factors $1-(1-\sigma_i^2)$ gives $\det A(z)^2\ge\max(0,E(z)-n+1)$. On a coefficient plane with compression eigenvalues $\theta_+>\theta_-$, a singular direction has squared sine from the leading line at least $(\theta_+-(n-1))/(\theta_+-\theta_-)$ when $\theta_+>n-1$, by the two-eigenvalue Rayleigh formula.

## Canonical membership

The opt-in replay checks the input partition digest and authenticates the tagged stream. Each selected row matches its original projection bytes and is a whole R116 open leaf. The hull has empty closed intersection with tags 902, 903, 52768 and 34466. Other partition leaves can share boundary faces with these six.

| Predecessor | Excluded after transfer | Closed residual after transfer |
|---|---:|---:|
| Closed 357 | 177815 | 33876 |
| Through tag 52768 | 177816 | 33875 |
| Through tag 34466 | 177817 | 33874 |

The first retained tag is 562 on every branch. The six-leaf transfer has coordinate volume $3/8796093022208$. The native-stage audit reconstructs the predecessor geometry and checks the three resulting partition summaries.
