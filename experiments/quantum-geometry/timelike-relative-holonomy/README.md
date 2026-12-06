# Relative spin holonomy along common-endpoint timelike paths

Run `python3 experiments/quantum-geometry/timelike-relative-holonomy/ch39-timelike-relative-holonomy.py` from the repository root. The exact rational replay checks the leading six-parameter differential in the Schwarzschild exterior, along with the flat control.

Let $p$ be an event in a smooth time-oriented Lorentzian four-manifold. Assume the curvature map $R_p\colon\Lambda^2 T_pM\to\mathfrak{so}(T_pM,g_p)$ is invertible. Work in a normal chart with an orthonormal coordinate frame at $p$ and choose a spin lift on a contractible neighborhood. Write $P_\gamma$ for parallel transport from $p$ along $\gamma$. The comparison of a reference path $\gamma$ with a varied path $\gamma_s$ sharing its two endpoint events is $H(s)=P_\gamma^{-1}P_{\gamma_s}$. Both paths are future-directed timelike. The inverse in the comparison brings their transported components back to the same spin space.

For an endpoint-fixed variation with $X=\partial_t\gamma$ and $Y=\partial_s\gamma_s|_{s=0}$, fix the convention $R(X,Y)=[\nabla_X,\nabla_Y]-\nabla_{[X,Y]}$. Let $V$ be parallel along every varied path with the same initial value. Then $\nabla_t\nabla_s V=R(X,Y)V$. The initial variation of $V$ is zero and the fixed endpoints identify its final variation with the derivative of transport. Expressed in the reference parallel frame, the result is

$$
 D H(0)[Y]=\int_0^1P_\gamma(t)^{-1}R_{\gamma(t)}(X(t),Y(t))P_\gamma(t)\,dt .
$$

Choose, in chart coordinates, $\gamma_\epsilon(t)=\epsilon\Gamma(t)$ with $\Gamma(0)=0$. Give $\Gamma$ coordinate time velocity one and three plateaus with velocities $e_0$, $e_0+v e_1$ and $e_0+v e_2$ for $0<v<1$. Smooth interpolations can keep the spatial velocity in the ball of radius $v$. Choose six disjoint interior supports across these plateaus with smooth nonnegative scalar bumps of integral one. Use the first plateau for three variations $\epsilon f_j(t)e_1,\epsilon f_j(t)e_2,\epsilon f_j(t)e_3$, the second for two in directions $e_2,e_3$, and the third for one in direction $e_3$. Adding their small independent multiples to $\gamma_\epsilon$ leaves its endpoints fixed. The scaled velocities have a uniform timelike margin for sufficiently small parameters and $\epsilon>0$.

After division by $\epsilon^2$, the six differential columns tend to $R_p$ applied to

$$
 e_0\wedge e_1,\quad e_0\wedge e_2,\quad e_0\wedge e_3,\quad
 (e_0+v e_1)\wedge e_2,\quad(e_0+v e_1)\wedge e_3,\quad(e_0+v e_2)\wedge e_3 .
$$

The change-of-basis determinant is $v^3$. The spin projection identifies the Lie algebras, so for sufficiently small $\epsilon$ the inverse function theorem yields an open identity neighborhood of spin holonomies obtained by comparison with the same reference path. There is a fixed Lie-algebra neighborhood $W$ of zero such that the attainable neighborhood contains $\exp(\epsilon^2 W)$ for all sufficiently small positive $\epsilon$. Indeed the comparison lift $\widetilde H_\epsilon$ is smooth in the parameters and in $\epsilon$ through zero and starts at $+I$. In normal coordinates and the induced frame, connection coefficients vanish at the chart origin. Along the scaled paths the connection evaluated on the tangent is $O(\epsilon^2)$. Thus $\epsilon^{-2}\log\widetilde H_\epsilon$ has a smooth extension by Taylor's formula, and the parameterized inverse function theorem applies to it at $\epsilon=0$.

In the Schwarzschild exterior put $s=\sqrt{1-2M/r}$. For the static coframe $(s\,dt,dr/s,r\,d\theta,r\sin\theta\,d\phi)$, Cartan's connection has components $(M/r^2)K_{01}\,dt$, $sJ_{12}\,d\theta$ and $(s\sin\theta J_{13}+\cos\theta J_{23})\,d\phi$. Here $K_{0i}$ exchanges $e_0,e_i$, while $J_{ij}e_i=e_j$ and $J_{ij}e_j=-e_i$. At the equator the curvature $d\omega+\omega\wedge\omega$ is diagonal on the ordered pairs $(01,02,03,12,13,23)$, with coefficients $(2,-1,-1,1,1,-2)M/r^3$ in the corresponding boost and rotation generators. Therefore the limiting determinant is $-4(M/r^3)^6 v^3$. The replay evaluates the connection brackets and determinant at $M=1$, $r=8/3$, $v=3/5$. It computes the zero determinant at $M=0$, where every such local comparison is the identity. [Hall and Lonie on vacuum holonomy, §3](https://arxiv.org/abs/gr-qc/0310076)

In particular two sufficiently small null rotations with distinct fixed null directions can be realized by two varied paths and a common reference, all with the same endpoint events. Their shared-clock lower bound applies to those comparisons. The determinant certifies local reachability through the variation argument. Computing explicit path parameters for a given target and deriving the spacetime connection from the finite world operator remain open here. [Shared-clock question #1004](https://github.com/the-omega-institute/trureturing-experiments/issues/1004)
