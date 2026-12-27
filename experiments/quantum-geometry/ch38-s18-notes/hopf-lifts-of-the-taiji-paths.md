# Hopf lifts of the S arc and the outer semicircle

This note supports the paragraphs of [section 38.18.2](https://github.com/the-omega-institute/trureturing-books/blob/f04267c2f5d621fd8e78449435de9baca3a35388/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md) of *Geometric Intuition for Quantum Computing* on attitude reports at two and at three times and on the two phases that recover a common translation. The results are written proofs. The program `hopf-lifts-of-the-taiji-paths.py` checks the numbers.

## 0. The horizontal lifts

Place the two paths in the complex plane with common ends $-1$ and $1$. The outer path is the upper unit semicircle. The S path consists of the upper semicircle of radius $1/2$ from $-1$ to $0$ and the lower one from $0$ to $1$. Both are run at constant speed in the same time. The section $\psi(z)=(1,z)/\sqrt{1+|z|^2}$ of the Hopf bundle is written as the unit quaternion $\hat q(z)=(1+jz)/\sqrt{1+|z|^2}$. The horizontal lift is $\hat q(z)e^{-i\int A}$ with $A=\operatorname{Im}(\bar z\,dz)/(1+|z|^2)$, and the start is $q_0=\hat q(-1)=(1-j)/\sqrt2$.

**Outer path.** On $z=e^{i\vartheta}$ the form is $A=d\vartheta/2$, and $\vartheta$ runs from $\pi$ to $0$. At half way the phase is $e^{i\pi/4}$ and $z=i$, at the end the phase is $e^{i\pi/2}$ and $z=1$. With $ji=-k$ this gives

$$
q_O=\frac{(1-k)(1+i)}2=\frac{1+i-j-k}2,\qquad q_O'=\frac{(1+j)i}{\sqrt2}=\frac{i-k}{\sqrt2}.
$$

**S path.** On the first half put $z=(e^{iu}-1)/2$ with $u$ from $\pi$ to $0$. Then $A=\frac{1-\cos u}{2(3-\cos u)}\,du$. The phase at half way is $e^{i\alpha}$ with

$$
\alpha=\int_0^\pi\frac{1-\cos u}{2(3-\cos u)}\,du=\frac\pi2-\int_0^\pi\frac{du}{3-\cos u}=\frac\pi2\Bigl(1-\frac1{\sqrt2}\Bigr),
$$

and $z=0$, so $q_S=e^{i\alpha}$. The half turn $z\mapsto-z$ maps the first half to the second one with reversed order of time, and it preserves $A$. The integral over the whole path is therefore minus itself, so $0$, and the end is $q_S'=(1+j)/\sqrt2$. Note $\alpha\approx0.460<\pi/4$.

**Reports.** A trial has an unknown native gate $q\mapsto aq\bar b$, an unknown fibre phase $q\mapsto qe^{i\varphi}$ and an unknown fixed laboratory frame. All three stay fixed within the trial. A report is the rotation of $g\,q\,e^{i\varphi}\bar b$, where $g$ is an arbitrary unit quaternion that absorbs $a$ and the laboratory frame. Two rotations given by unit quaternions $x,y$ differ by the principal angle $2\arccos|x\cdot y|$. Each report may be wrong by a principal angle of at most $\epsilon$.

## 1. Two reports: start and half way

**Proposition 1.** The rotations from start to half way have the angles $\beta_O=\pi/2$ and $\beta_S=\arccos\frac{\cos2\alpha-1}2\approx101.370352^\circ$. If $\epsilon<\epsilon_\ast=(\beta_S-\beta_O)/4\approx2.842588^\circ$, the two reports determine the path. At $\epsilon=\epsilon_\ast$ both paths can give the same two reports.

*Proof.* The relative rotation of two reports is conjugate to the rotation of $\bar q_0q$, so its angle does not depend on the unknowns. We have

$$
\bar q_0q_O=\frac{(1+j)(1+i-j-k)}{2\sqrt2}=\frac{1-k}{\sqrt2},\qquad
\bar q_0q_S=\frac{(1+j)e^{i\alpha}}{\sqrt2}=\frac{\cos\alpha+i\sin\alpha+j\cos\alpha-k\sin\alpha}{\sqrt2}.
$$

A rotor with real part $r$ has angle $\beta$ with $\cos\beta=2r^2-1$. This gives $\cos\beta_O=0$ and $\cos\beta_S=\cos^2\alpha-1=(\cos2\alpha-1)/2$. The angle between the two reports differs from the true one by at most $2\epsilon$. If $\epsilon<\epsilon_\ast$, the midpoint $(\beta_O+\beta_S)/2$ separates the cases.

For the last statement, let the relative rotations have a common axis $n$. Choose the laboratory frames so that the true attitudes are the rotations about $n$ by $0,\beta_O$ in the first case and by $-2\epsilon_\ast,\beta_S-2\epsilon_\ast$ in the second. The rotations by $-\epsilon_\ast$ and $\beta_O+\epsilon_\ast$ are then at distance $\epsilon_\ast$ in both cases, because $\beta_S-2\epsilon_\ast=\beta_O+2\epsilon_\ast$. It remains to make the axes equal. With $\bar q_0q$ replaced by $b\,e^{-i\varphi}\bar q_0q\,e^{i\varphi}\bar b$, the axis is first turned about $i$ by any chosen angle and then permuted by the rotation of $b$. The two axes are $-k$ and $(i\sin\alpha+j\cos\alpha-k\sin\alpha)/\sqrt{1+\sin^2\alpha}$. The first can be turned to any unit vector orthogonal to $i$. The second can be turned to any unit vector with $i$-coordinate $s/\sqrt{1+s^2}$, $s=\sin\alpha$. The rotations of the eight elements $b=(1\pm i\pm j\pm k)/2$ include one that maps $i,j,k$ to $j,k,i$ and one that maps them to $-k,-i,j$. The first sends a vector of the second kind to $(-i+sj)/\sqrt{1+s^2}$, for the choice $(si-k)/\sqrt{1+s^2}$. The second sends the vector $(j+sk)/\sqrt{1+s^2}$ of the first kind to the same one. $\square$

## 2. Three reports: start, half way and end

Let $\tau\in(0,\alpha)$ be the solution of $\cos(\alpha-\tau)=(1+\cos\tau)/2$. It is unique, because the left side increases on $(0,\alpha)$, the right side decreases, and their order changes. Put $\eta_\ast=\alpha-\tau\approx10.909103^\circ$.

**Proposition 2.** If every one of the three reports has an error below $\eta_\ast$, they determine the path. At error $\eta_\ast$ both paths can give the same three reports, with the same gate and suitable fibre phases and laboratory frames.

*Proof.* Let $d(x,y)=\arccos|x\cdot y|$, half the principal angle. If the same reports arise from both paths with errors at most $\epsilon$, then after one unknown calibration for each path the attitudes satisfy $d(o_t,s_t)\le\epsilon$ at the three times. Applying the inverse of the calibration of the S path to both, we may take $s_0,s_1=(1\mp j)/\sqrt2$ and $s_h=e^{i\alpha}$, and $(o_0,o_h,o_1)$ is the image of $(q_0,q_O,q_O')$ under an isometry $q\mapsto lq\bar r$. Since $q_0\cdot q_O'=0$ and $q_O=(q_0+q_O')/\sqrt2$, we have $o_0=(m-n)/\sqrt2$, $o_h=m$, $o_1=(m+n)/\sqrt2$ with orthogonal unit quaternions $m,n$.

*Lower bound.* Suppose $\epsilon<\eta_\ast$. First, $\tau>\alpha/2$, because $\cos(\alpha/2)<(1+\cos(\alpha/2))/2$. So $\eta_\ast<\alpha/2<\pi/8$. Change the signs of $o_0,o_h,o_1$ so that $o_t\cdot s_t\ge0$. The angle on the sphere between $o_t$ and $s_t$ is then at most $\epsilon$. The angle between $s_h$ and either end is $\arccos(\cos\alpha/\sqrt2)<\pi/3$. The angle between $o_h$ and either end is $\pi/4$ or $3\pi/4$, and it differs from the former by at most $2\epsilon<\pi/4$. Hence it is $\pi/4$ for both ends. So $o_h\cdot o_0=o_h\cdot o_1=1/\sqrt2$, and $o_0,o_1$ are still orthogonal. This forces $o_h=(o_0+o_1)/\sqrt2$, and the form with $m,n$ is preserved. Now let $m\cdot1=\cos\vartheta$. The mean of $o_0\cdot s_0$ and $o_1\cdot s_1$ is $(m\cdot1+n\cdot j)/2\le(1+\cos\vartheta)/2$, and $o_h\cdot s_h=m\cdot e^{i\alpha}\le\cos(\alpha-\vartheta)$ by the triangle inequality on the sphere. If $\vartheta\le\tau$ the second bound gives $o_h\cdot s_h\le\cos\eta_\ast$. If $\vartheta\ge\tau$ the first gives $\min(o_0\cdot s_0,o_1\cdot s_1)\le\cos\eta_\ast$. In both cases some angle is at least $\eta_\ast$, a contradiction.

*Attainment.* The choice $m=e^{i\tau},n=j$ gives equality in all bounds: $o_0\cdot s_0=o_1\cdot s_1=(1+\cos\tau)/2=\cos\eta_\ast=o_h\cdot s_h$. It can be realised with the same gate. With $m_0=q_O$ and $n_0=(q_O'-q_0)/\sqrt2=(-1+i+j-k)/2$ we have $\bar m_0n_0=-k$. A fibre phase changes this to $-e^{-i\varphi}ke^{i\varphi}=-ke^{2i\varphi}$, which can be any unit vector in the plane of $j,k$. The target is $\overline{e^{i\tau}}j=e^{-i\tau}j$, which lies in this plane. So there are $\varphi$ and a unit quaternion $l$ with $lm_0e^{i\varphi}=e^{i\tau}$ and $ln_0e^{i\varphi}=j$. The factor $l$ is absorbed by the laboratory frame. Applying any common gate on both sides keeps the distances. For each of the three times take as report the midpoint of the shortest rotation between the two attitudes. Its principal distance from each is $\eta_\ast$. $\square$

The tangent form $\tan\frac\tau2=\dfrac{1-\cos\alpha}{\sin\alpha+\sqrt{1-\cos\alpha}}$ follows by substituting $\tan(\tau/2)$ in the equation and solving the quadratic.

## 3. Two phases recover a common translation

Let $\Omega$ be the region enclosed by the S path and the reversed outer path. It is run counterclockwise. By the half-turn symmetry of the S path its area is that of the upper half disc, $\pi/2$. Translate both paths by $\delta=a+ib$ and keep the connection. By Stokes' theorem the phase of the S end relative to the outer end is $e^{-i\Phi(\delta)}$ with

$$
\Phi(\delta)=\int_{\Omega+\delta}\kappa,\qquad \kappa(z)=\frac2{(1+|z|^2)^2},
$$

because $dA=\kappa\,dx\,dy$. In section 0 the end phases are $1$ and $i$, so $\Phi(0)=\pi/2$.

**First derivative.** For a translation, $d\Phi=\oint_{\partial\Omega}\kappa\,(da\,dy-db\,dx)$ at $\delta=0$. On the outer arc $\kappa=1/2$, and the reversed arc contributes $0$ to $\oint\kappa\,dy$ and $-1$ to $\oint\kappa\,dx$. The two halves of the S path contribute equally. On the first half $\kappa=8/(3-\cos u)^2$ and $dz=\frac i2e^{iu}du$, so the S path contributes

$$
\oint\kappa\,dy:\ -8\int_0^\pi\frac{\cos u\,du}{(3-\cos u)^2}=-\frac\pi{2\sqrt2},\qquad
\oint\kappa\,dx:\ 8\int_0^\pi\frac{\sin u\,du}{(3-\cos u)^2}=2 .
$$

Here we used $\int_0^\pi\frac{du}{3-\cos u}=\frac\pi{\sqrt8}$ and $\int_0^\pi\frac{du}{(3-\cos u)^2}=\frac{3\pi}{8\sqrt8}$. Together $d\Phi=-\frac\pi{2\sqrt2}da-db$.

**Second derivative.** For the radial function $\kappa$ the Hessian has the eigenvalues $8(5r^2-1)/(1+r^2)^4$ and $-8/(1+r^2)^3$. Both are at most $8$ in absolute value, since $|5t-1|\le(1+t)^4$ for $t\ge0$. Hence the Hessian of $\Phi$ has norm at most $8\cdot\frac\pi2=4\pi$ everywhere.

**Proposition 3.** Turn the untranslated picture by a quarter turn about the centre and then apply the same translation $\delta$. The second phase is $\Phi(-i\delta)$. Let $G(\delta)=(\Phi(\delta),\Phi(-i\delta))$ and $s=\sqrt{1+\pi^2/8}$. For all $\delta,\delta'$ in the closed disc of radius $s/(8\sqrt2\,\pi)\approx0.04204919$,

$$
\tfrac s2|\delta-\delta'|\le\|G(\delta)-G(\delta')\|\le\tfrac{3s}2|\delta-\delta'| .
$$

*Proof.* The integral of the radial function $\kappa$ over $i\Omega+\delta$ equals that over $\Omega-i\delta$. With $p=-\pi/(2\sqrt2)$ and $q=-1$, the derivative of $G$ at $0$ has the rows $(p,q)$ and $(-q,p)$. It is $s$ times a rotation. By the bound on the Hessian each row changes by at most $4\pi|\delta|$, so $\|dG_\delta-dG_0\|\le4\sqrt2\,\pi|\delta|\le s/2$ in the disc. Integrate along the segment from $\delta'$ to $\delta$. $\square$

So the two phases, read as continuous real numbers, determine $\delta$ inside this disc.

First posted as discussion comments on the book repository.
