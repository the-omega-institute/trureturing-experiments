# Single-frame gate weights of the tetrahedral readout

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph that lets a measurement choose the prototile address (values $1/\kappa_\eta=8$, about $12.01127$ and about $16.30781$, and the weight $1/64$ for $I_8/8$), and the later paragraph on real integer amplitudes (values $1/r_\eta=16/[1+(2/3)^{3/2}]\approx10.36047$, about $13.97705$ and about $16.30781$).

## Setting

A frame is $\mathbb C^8=(\mathbb C^2)^{\otimes3}$ with the computational basis. For $0\le\eta\le1$ let

$$
\mathcal D_\eta(\rho)=(1-\eta)\rho+\eta\operatorname{diag}\rho .
$$

Let $\boldsymbol\sigma=(X,Y,Z)$ be the Pauli matrices and let $U$ be the four unit vectors $(+++),(+--),(-+-),(--+)$ divided by $\sqrt3$. For $u\in U$ put $F_u=(I+u\cdot\boldsymbol\sigma)/4$. Since $\sum_{u\in U}u=0$, the four effects sum to $I$. Readings $s_1,s_2,s_3\in\{0,1,2,3\}$ give the gate $g=16s_1+4s_2+s_3$, with effect $E_g=F_{u(s_1)}\otimes F_{u(s_2)}\otimes F_{u(s_3)}$. The frame is dephased once and then measured, so the probability of $g$ for a frame state $\rho$ is

$$
\operatorname{Tr}\bigl(\mathcal D_\eta(\rho)E_g\bigr)=\operatorname{Tr}(\rho M_g),\qquad M_g=\mathcal D_\eta(E_g),
$$

because $\mathcal D_\eta$ is self-adjoint for the Hilbert–Schmidt inner product. Define

$$
\kappa_\eta=\lambda_{\max}(M_g),\qquad r_\eta=\lambda_{\max}(\operatorname{Re}M_g),
$$

where $\operatorname{Re}$ is taken entrywise in the computational basis. Lemma 1 shows that neither depends on $g$.

## Lemma 1. All gates have the same $\kappa_\eta$ and the same $r_\eta$

Conjugation by $X$, $Y$, $Z$ changes the signs of the Bloch vector by $(+,-,-)$, $(-,+,-)$, $(-,-,+)$. Each of these maps $U$ to itself, and together with the identity they act transitively on $U$. So for any two gates there is a tensor product $P$ of local Paulis with $PE_gP^\dagger=E_{g'}$.

Each local Pauli is, up to a global phase, a real signed permutation matrix: $X$ and $Z$ are, and $Y=i\begin{pmatrix}0&-1\\1&0\end{pmatrix}$. A global phase cancels in $P(\cdot)P^\dagger$. Write $P=cO$ with $|c|=1$ and $O$ a real signed permutation. Conjugation by $O$ permutes the basis up to signs, so it commutes with taking the diagonal part and with taking entrywise real parts. Hence $M_{g'}=OM_gO^{\top}$ and $\operatorname{Re}M_{g'}=O(\operatorname{Re}M_g)O^\top$. Orthogonal conjugation preserves the spectrum. $\square$

## Lemma 2. The weight of the maximally mixed frame

$\operatorname{Tr}F_u=1/2$, so $\operatorname{Tr}E_g=1/8$. Since $\mathcal D_\eta$ preserves the trace, $\operatorname{Tr}(M_g I_8/8)=\operatorname{Tr}(E_g)/8=1/64$ for every $\eta$ and every $g$. $\square$

## Proposition 3. The secular equation for $\kappa_\eta$

Put $a=(1+1/\sqrt3)/2$ and $b=1-a$, and let $q_\ell=a^{3-\ell}b^\ell$ for $\ell=0,1,2,3$.

For $\eta<1$, $8\kappa_\eta$ is the unique root $\lambda>\eta a^3$ of

$$
(1-\eta)\sum_{\ell=0}^{3}\binom3\ell\frac{q_\ell}{\lambda-\eta q_\ell}=1 .
$$

For $\eta=1$, $8\kappa_1=a^3$. In particular $1/\kappa_0=8$ and $1/\kappa_1=8/a^3$.

*Proof.* Since $|u|=1$, $F_u=\tfrac12|u\rangle\langle u|$, where $|u\rangle$ is the unit spinor with Bloch vector $u$. Take the representative gate $g=0$, with $u=(1,1,1)/\sqrt3$ on all three qubits. Then $E_0=\tfrac18|\psi\rangle\langle\psi|$ with $\psi=|u\rangle^{\otimes3}$. Since $|\langle0|u\rangle|^2=(1+u_z)/2=a$ and $|\langle1|u\rangle|^2=b$, the basis vector with $\ell$ ones has $|\psi_i|^2=q_\ell$, and $\binom3\ell$ basis vectors have this value.

Write $\psi=\Phi v$ with $\Phi$ a diagonal unitary and $v_i=\sqrt{q_\ell}\ge0$. Conjugation by $\Phi$ commutes with $\operatorname{diag}$. So $8M_0$ is unitarily equivalent to

$$
A_\eta=(1-\eta)vv^\top+\eta\operatorname{diag}(q).
$$

If $\eta=1$, $A_1=\operatorname{diag}(q)$ and its largest eigenvalue is $q_0=a^3$, because $a>b$.

Let $\eta<1$. The Rayleigh quotient of $A_\eta$ at the basis vector $e_0$ is $(1-\eta)q_0+\eta q_0=a^3>\eta a^3$. So $\lambda=\lambda_{\max}(A_\eta)>\eta a^3$, and $\lambda$ is not an eigenvalue of $\eta\operatorname{diag}(q)$. For an eigenvector $x$,

$$
(\lambda I-\eta\operatorname{diag}q)x=(1-\eta)(v^\top x)v .
$$

The left side is nonzero, so $v^\top x\neq0$ and $x=(1-\eta)(v^\top x)(\lambda I-\eta\operatorname{diag}q)^{-1}v$. Taking the inner product with $v$ and dividing by $v^\top x$ gives the secular equation. Its left side decreases strictly from $+\infty$ to $0$ on $(\eta a^3,\infty)$, so the root there is unique. At $\eta=0$ the equation reads $\sum_iq_i/\lambda=1$, so $\lambda=1$. $\square$

## Proposition 4. Real amplitudes

Let a frame be prepared in a real unit vector $x\in\mathbb R^8$. Then the probability of $g$ is $x^\top M_gx=x^\top(\operatorname{Re}M_g)x$, because $M_g$ is Hermitian and the imaginary part of a Hermitian matrix is antisymmetric. Normalized nonzero integer vectors are dense in the real unit sphere. So $r_\eta$ is the supremum of the probability of $g$ over normalized integer amplitude vectors.

At $\eta=0$, $1/r_0=16/[1+(2/3)^{3/2}]$. At $\eta=1$, $r_1=\kappa_1$.

*Proof of the two values.* At $\eta=1$ the matrix $M_g$ is diagonal and real, so $r_1=\kappa_1$.

At $\eta=0$, $M_g=\tfrac18|\psi\rangle\langle\psi|$. Write $\psi=\alpha+i\beta$ with real vectors $\alpha,\beta$. Then $\operatorname{Re}(\psi\psi^\dagger)=\alpha\alpha^\top+\beta\beta^\top$. Its nonzero eigenvalues are those of the Gram matrix $\begin{pmatrix}\alpha\cdot\alpha&\alpha\cdot\beta\\\alpha\cdot\beta&\beta\cdot\beta\end{pmatrix}$, whose trace is $|\psi|^2=1$. Since $\psi^\top\psi=\alpha\cdot\alpha-\beta\cdot\beta+2i\,\alpha\cdot\beta$, its eigenvalues are $(1\pm|\psi^\top\psi|)/2$.

For a product, $\psi^\top\psi=\prod_{k}\psi_{u_k}^\top\psi_{u_k}$. For one qubit, $\psi_u^\top\psi_u=\langle\bar\psi_u|\psi_u\rangle$, and the complex conjugate spinor $\bar\psi_u$ has Bloch vector $(u_x,-u_y,u_z)$. So

$$
|\psi_u^\top\psi_u|^2=\frac{1+u\cdot(u_x,-u_y,u_z)}{2}=\frac{1+1/3}{2}=\frac23 .
$$

Hence $|\psi^\top\psi|=(2/3)^{3/2}$ and $r_0=\bigl(1+(2/3)^{3/2}\bigr)/16$. $\square$

## Numerical values

The program `tetrahedral-gate-weights.py` builds all 64 effects. It checks that they sum to $I_8$ and that $I_8/8$ gives every gate weight $1/64$. For $\eta=0,1/2,1$ it computes $\lambda_{\max}(M_g)$ and $\lambda_{\max}(\operatorname{Re}M_g)$ for every gate by Jacobi rotations and checks that they agree across gates. It also checks $\kappa_\eta$ against the root of the secular equation, which it finds by 60-digit decimal bisection, and checks the closed forms. The values are

| $\eta$ | $1/\kappa_\eta$ | $1/r_\eta$ |
| --- | --- | --- |
| $0$ | $8$ | $16/[1+(2/3)^{3/2}]=10.36047288\ldots$ |
| $1/2$ | $12.01127296\ldots$ | $13.97704761\ldots$ |
| $1$ | $8/a^3=16.30780618\ldots$ | $16.30780618\ldots$ |

The eigenvalues are computed in double precision, which fixes the digits shown. The value at $\eta=1/2$ for $1/\kappa_\eta$ is also fixed by the secular equation. The value at $\eta=1/2$ for $1/r_\eta$ rests on the floating-point computation alone.

## Sources

The tetrahedral measurement is a symmetric informationally complete POVM on one qubit. J. M. Renes, R. Blume-Kohout, A. J. Scott and C. M. Caves, "Symmetric informationally complete quantum measurements", *J. Math. Phys.* 45 (2004) 2171, doi:10.1063/1.1737053. The secular equation for a rank-one perturbation of a diagonal matrix is standard.

First posted as a discussion comment on the book repository.
