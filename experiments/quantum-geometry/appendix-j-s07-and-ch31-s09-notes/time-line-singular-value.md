# The time line shared by the two rotations of the small trihedron

Supports §31.9.1 of *Geometric Intuition for Quantum Computing*: the sentence that, when the Cayley angle $2\arctan(1/(2t))$ is used as the step of the trihedron of §29.5, the time-line singular value is asymptotic to $1/(2\sqrt2\,t^2)$.

Section 29.5 of the book joins two unit vectors $A$ and $C$ in two ways: by one great-circle arc, and by two steps of length $\epsilon$ along perpendicular coordinate walls. Each way is a rotation of space. Both rotations act on quaternions by conjugation and fix the real axis. This note calls that axis the time line and asks how well the pair of rotation matrices determines it.

## 1. Definitions

Fix $0<\epsilon\le\pi/2$ and put $p=\cos(\epsilon/2)$, $b=\sin(\epsilon/2)$, $c=\cos\epsilon$, $s=\sin\epsilon$. Let
$$
A=(s,c,0),\qquad B=(0,1,0),\qquad C=(0,c,s).
$$

- $X$ is the rotation about $A\times C$ that carries $A$ to $C$ along the shorter arc. Its angle $\chi$ satisfies $\cos\chi=A\cdot C=c^2$.
- $R_1$ is the rotation in the $e_1e_2$ plane carrying $A$ to $B$, $R_2$ the rotation in the $e_2e_3$ plane carrying $B$ to $C$, both by the angle $\epsilon$, and $Y=R_2R_1$.

A rotation $R$ of $\mathbb R^3$ acts on quaternions $x_0+\mathbf x$ as $\hat R=1\oplus R$. Stack the two $4\times4$ matrices as
$$
M=\begin{pmatrix}\hat X-I\\ \hat Y-I\end{pmatrix}\in\mathbb R^{8\times4}.
$$
The real axis $e_0$ lies in the kernel of $M$. The *time-line singular value* $\Gamma(\epsilon)$ is the least nonzero singular value of $M$.

## 2. Result

**Theorem.** Put $\alpha=8p^2b^2$, $\beta=4b^2(1+p^2)$ and $1-r^2=2b^2/((1+c^2)(1+p^2))$. The kernel of $M$ is exactly the real axis, and
$$
\Gamma(\epsilon)^2=\frac{2\alpha\beta(1-r^2)}{\alpha+\beta+\sqrt{(\alpha-\beta)^2+4\alpha\beta r^2}} .
$$
As $\epsilon\to0$, $\Gamma(\epsilon)/\epsilon^2\to1/(2\sqrt2)$. With $\epsilon=2\arctan(1/(2t))$ this gives $t^2\Gamma\to1/(2\sqrt2)$ as $t\to\infty$.

## 3. Proof

For a rotation $R$ by the angle $\theta$ about the unit vector $n$, $R+R^{\mathsf T}=2\cos\theta\,I+2(1-\cos\theta)nn^{\mathsf T}$. Hence
$$
(R-I)^{\mathsf T}(R-I)=2I-R-R^{\mathsf T}=2(1-\cos\theta)(I-nn^{\mathsf T}).
$$

For $X$ the axis is $A\times C=(cs,-s^2,cs)$, proportional to $n=(c,-s,c)$, and $2(1-\cos\chi)=2(1-c^2)=2s^2=8p^2b^2=\alpha$.

For $Y$ use unit quaternions. The two wall rotations are $u_{12}=p-b\,e_1e_2$ and $u_{23}=p-b\,e_2e_3$ in the even Clifford algebra, as in §29.5. Their product is $u_{23}u_{12}=p^2-pb(e_1e_2+e_2e_3)-b^2e_1e_3$, so the angle $\theta_Y$ of $Y$ satisfies $\cos(\theta_Y/2)=p^2$. Then $2(1-\cos\theta_Y)=4(1-p^4)=4b^2(1+p^2)=\beta$. The bivector part is dual to an axis proportional to $m=(p,-b,p)$; the program checks $Ym=m$ directly.

The two unnormalised axes have $n\times m=(bc-ps,0,ps-bc)=(-b,0,b)$, since $ps-bc=b(2p^2-c)=b$. Hence
$$
1-r^2=\frac{\lvert n\times m\rvert^2}{\lvert n\rvert^2\lvert m\rvert^2}=\frac{2b^2}{(1+c^2)(1+p^2)},
$$
where $r$ is the cosine of the angle between the axes. Since $b>0$ the axes differ.

Now $M^{\mathsf T}M=0\oplus S$ with $S=\alpha(I-\hat n\hat n^{\mathsf T})+\beta(I-\hat m\hat m^{\mathsf T})$ for the unit axes $\hat n,\hat m$. The vector $\hat n\times\hat m$ is an eigenvector with eigenvalue $\alpha+\beta$. On the plane spanned by $\hat n,\hat m$ the restriction of $S$ has trace $\alpha+\beta$ and determinant $\alpha\beta(1-r^2)>0$. Its eigenvalues are
$$
\lambda_\pm=\frac{\alpha+\beta\pm\sqrt{(\alpha-\beta)^2+4\alpha\beta r^2}}2 ,
$$
because $(\alpha+\beta)^2-4\alpha\beta(1-r^2)=(\alpha-\beta)^2+4\alpha\beta r^2$. All three eigenvalues of $S$ are positive, so the kernel of $M$ is the real axis, and $\Gamma^2=\lambda_-=2\alpha\beta(1-r^2)/(\alpha+\beta+\sqrt{\cdots})$.

For small $\epsilon$, $b=\epsilon/2+O(\epsilon^3)$ and $p,c=1+O(\epsilon^2)$. So $\alpha=2\epsilon^2+O(\epsilon^4)$, $\beta=2\epsilon^2+O(\epsilon^4)$, $1-r^2=\epsilon^2/8+O(\epsilon^4)$ and the square root is $\alpha+\beta+O(\epsilon^4)$. Hence $\Gamma^2=\epsilon^4/8+O(\epsilon^6)$ and $\Gamma/\epsilon^2\to1/(2\sqrt2)$. Finally $2\arctan(1/(2t))=1/t+O(t^{-3})$. $\square$

## 4. Scope

The theorem is a statement about two fixed rotation matrices. Choosing the Cayley angle of a height $t$ as the step $\epsilon$, and reading both matrices in one calibrated frame, are modelling choices of the book. They do not depend on the location of zeros of $\zeta$.

## Program

`time-line-singular-value.py` builds $X$, $R_1$, $R_2$ and $Y$ from the rotation formula at seven step sizes. It checks that they carry $A$ to $B$ to $C$, that $\cos(\theta_Y/2)=p^2$, that $Ym=m$, the value of $1-r^2$, that $e_0$ is in the kernel, and that the three spatial eigenvalues of $M^{\mathsf T}M$ are $\lambda_-,\lambda_+,\alpha+\beta$ through the coefficients of the characteristic polynomial. It then evaluates $t^2\Gamma$ at $t=10,100,1000,10000$. The last line is `PASS 40 checks`.

First posted as a discussion comment on the book repository.
