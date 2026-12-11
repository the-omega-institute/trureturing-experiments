# Real five-by-five equality and leading planes

Use the row-major identification $x\otimes y\leftrightarrow xy^{\mathsf T}$ with the Frobenius inner product. The premises are real symmetric $G\succeq0$ and the cap
$$
\langle x\otimes y,G(x\otimes y)\rangle\le \|x\|^2\|y\|^2
\quad\text{for all real }x,y\in\mathbb R^5 .
$$
The five largest eigenvalues sum to at most 19. At equality they are $(5,4,4,4,2)$ and there are at most three further positive eigenvalues, each at most 2. The equality analysis also supplies the skew and anticommuting compression used below. [Exact upper bound](https://github.com/the-omega-institute/trureturing-experiments/blob/97adfd4087bd646b9b84452fdae2eb722a693d3a/experiments/quantum-geometry/replay/flat-product-five-by-five-exact-prefix/README.md) · [Equality spectra](https://github.com/the-omega-institute/trureturing-experiments/blob/7a38ef6fe9f25be7f3a8b3dac4002762978bf44b/experiments/quantum-geometry/replay/flat-product-five-by-five-maximizer-spectra.md)

## Necessity

Write the scaled Frobenius-orthogonal eigenmatrices as $A_r=\sqrt{\lambda_r}V_r$. The cap bounds the sum of $(x^{\mathsf T}A_ry)^2$, hence $\|A_r\|_{\rm op}\le1$. Since $\|A_1\|_F^2=5$, its five singular values equal one. Local orthogonals acting by $A\mapsto LAR^{\mathsf T}$ can set $A_1=I$. The cap saturates on $x=y$, so $x^{\mathsf T}A_rx=0$ for $r>1$. Polarization makes every other mode skew.

Choose the first $4$-mode $J$. Its two skew singular pairs both equal one. It vanishes on a line $\mathbb Re$ and is an orthogonal complex structure on $U=e^\perp$. Write another mode as $A=\begin{pmatrix}B&a\\-a^{\mathsf T}&0\end{pmatrix}$. For unit $u\in U$, the pair $(Ju,u)$ saturates the cap on $J$. Thus $u^{\mathsf T}J^{\mathsf T}Bu=0$. Since $J,B$ are skew, $BJ=-JB$. In the frame $J=\begin{pmatrix}0&-I_2\\I_2&0\end{pmatrix}$, block multiplication gives $B=\begin{pmatrix}pD&qD\\qD&-pD\end{pmatrix}$ with $D=\begin{pmatrix}0&-1\\1&0\end{pmatrix}$. Thus $B^{\mathsf T}B=b^2 I_4$ for $b^2=p^2+q^2$.

For each of the other two $4$-modes, $4b^2+2\|a\|^2=4$. If $a\ne0$, the squared action of $A$ on $(a/\|a\|,0)$ gives $b^2+\|a\|^2=1+\|a\|^2/2>1$. Therefore their borders vanish and their compressions are orthogonal. They have common kernel $\mathbb Re$. Product saturation against each $4$-mode gives pairwise anticommutation on $U$. If $J,K$ are the first two, $(u,Ju,Ku,JKu)$ is an orthonormal frame for any unit $u$. The third mode takes $u$ to $JKu$ or $-JKu$ by the pairwise orthogonality. Continuity on the unit sphere fixes one sign. In this frame the $4$-eigenspace $C$ consists of left multiplication by imaginary quaternions, extended by zero on $e$. Every residual mode has zero compression since its image of each $u$ projects to a vector in $U$ perpendicular to $u,Ju,Ku,JKu$.

## Parameterization and equality

Write $S(w)=\begin{pmatrix}0&w\\-w^{\mathsf T}&0\end{pmatrix}$ and $\Phi(w)=S(w)/\sqrt2$. This is an isometry onto the border space. In normalized coordinates the complete family is
$$
G(T)=5P_{\mathbb RI}+4P_C+2\Phi T\Phi^*,\qquad 0\preceq T\preceq I_U,\quad \lambda_{\max}(T)=1.
$$
For $x=(u,s)$ and $y=(v,t)$, let $z=tu-sv$. Quaternionic orthogonality gives
$\sum_{Q=I,J,K,JK}(u^{\mathsf T}Qv)^2=\|u\|^2\|v\|^2$ on $U$. Including the $st$ in the $I_5$ reading gives
$$
\|x\|^2\|y\|^2-\langle x\otimes y,G(T)(x\otimes y)\rangle=z^{\mathsf T}(I_U-T)z.
$$
Every $z\in U$ is attained by $x=(z,0),y=e$. Thus $T\preceq I_U$ is exactly the cap, $T\succeq0$ is exactly positivity of its block, and for a positive contraction the leading prefix equals 19 precisely when $T$ has eigenvalue 1. For every permitted real tail use $T=\operatorname{diag}(1,\tau_6/2,\tau_7/2,\tau_8/2)$. The orthogonal complement of the displayed blocks has dimension 17 and is in the kernel. The rank is $4+\operatorname{rank}T$. Flatness occurs at $T=I_U$, giving trace 25 and normalized leading mass $19/25$.

The unique feasible flat majorant of $G(T)$ is $G(I_U)$ in the same frame. Indeed for $H\succeq G(T)$ satisfying the cap, the PSD difference annihilates $x\otimes x$ and $u\otimes v$ for $u,v\in U$. These products already saturate the cap. Every eigenmatrix of the difference with positive eigenvalue is therefore skew with zero $U$-compression. Hence $H$ has the same formula with $T'\succeq T$, and the exact deficit forces $T'=I_U$ when $H$ is flat.

A leading five-plane is $E_\ell=\mathbb RI\oplus C\oplus\Phi(\ell)$ for a line $\ell\subset W=\ker(I_U-T)$, with a single choice when $W$ is one-dimensional. Its projector is $P_{\mathbb RI}+P_C+\Phi P_\ell\Phi^*$ and its trace against $G(T)$ is 19. With $\ell$ fixed the parameter is $T=P_\ell+H$, with $H$ any positive contraction on $\ell^\perp$ extended by zero on $\ell$. For a fixed Gram the leading plane is unique exactly when $\tau_6<2$. The full set of choices is $\mathbb{RP}^{\dim W-1}$.

The plane itself determines the core and the border split. The only line of nonzero scaled orthogonal matrices in $E_\ell$ is $\mathbb RI$. Indeed $A=cI+M$ for skew $M$ gives $A^{\mathsf T}A=c^2I-M^2$. A real skew matrix in odd dimension has a kernel, so a scalar $A^{\mathsf T}A$ requires $M=0$. In the skew slice $C$ consists of zero and the rank-four matrices with equal positive singular values. For $M=Q+S(w)$ and nonzero $w$, write $Q^{\mathsf T}Q=k^2I_U$ on $U$. Then $\|M\|_{\rm op}^2\ge k^2+\|w\|^2>\|M\|_F^2/4$ by evaluation on $w/\|w\|$ and the Frobenius norm formula. For $w=0$ each nonzero $Q\in C$ has the equal pair. The common kernel of $C$ recovers the border direction $e$ up to sign.

## Local orthogonals

For $R\in SO(U)$, conjugation by $\operatorname{diag}(R,1)$ preserves the core, sends $\Phi(w)$ to $\Phi(Rw)$, and takes $(T,\ell)$ to $(RTR^{\mathsf T},R\ell)$. To see that it preserves $C$, write $R=L_{R(1)}D$ on the quaternions. Left multiplication by a unit quaternion is orthogonal and has determinant $+1$ by connectedness. The map $D$ fixes 1 and restricts to an orientation-preserving map of the imaginary quaternions. It preserves their dot and cross products and hence their multiplication rule. Both $D$ and $L_{R(1)}$ conjugate $C$ to itself.

The real spectral theorem gives $R\in SO(U)$ conjugating any two parameters with the same spectrum. Match orthonormal eigenbases, starting the eigenvalue-one block with vectors spanning the two selected lines, and adjust one sign for the determinant. The Gram spectrum gives the converse. Across the family every selected plane is in a single local orthogonal orbit because $SO(U)$ is transitive on lines. For a fixed $T$, $SO(W)$ acting by the identity on $W^\perp$ commutes with $T$ and acts transitively on the leading lines. In dimension one there is a single line. The action stays inside the border space, while the two retained blocks have eigenvalues 5 and 4.

## Exact replay

From this directory run

    python3 -IBS replay.py witnesses.json

The Python standard-library verifier reconstructs the 25-by-25 Gram and projector from rational $T$ and a rational nonzero line vector. Entries are JSON integers or rational strings. It checks the quaternion matrices and Frobenius norms, all principal minors of $T$ and $I_U-T$, $Tw=w$, the product-deficit coefficients, the exact spectral blocks, and the traced rank-five projection. Optional rational eigenbasis data certifies a stated ordered spectrum. The Gram and plane transports are checked via the supplied rational orthogonals and their tensor action. The witness file covers all four ranks and all four multiplicities of eigenvalue 1, including a flat case and a parameter with off-diagonal entries. For $T=\operatorname{diag}(1,1,1/3,0)$ the lifted $3/5,4/5$ rotation in the first two coordinates fixes the Gram and moves $\mathbb R(1,0,0,0)$ to $\mathbb R(3,4,0,0)$.

An independent check of the universal real assertion needs the fixed model, the accepted global and equality premises, and the analytic necessity and transitivity arguments above. The finite replay verifies each supplied rational witness without external dependencies or numerical tolerances. The analytic formulas also apply to irrational real parameters and orthogonals. A finite replay for particular irrational entries requires an exact representation of those entries and verification of the same equations and inequalities in that domain.
