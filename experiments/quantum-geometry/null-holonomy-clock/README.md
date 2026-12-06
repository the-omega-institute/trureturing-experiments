# Spin-clock return around a null holonomy loop

Run `python3 experiments/quantum-geometry/null-holonomy-clock/ch39-null-holonomy-clock.py` from the repository root. The replay uses standard-library rational arithmetic, including for complex matrix entries. It imports the Lorentz null-rotation control from the neighboring [marked holonomy experiment](../world-operator-holonomy-markings/). The [transported detector experiment](../transported-observer-pinching/) gives the corresponding pointwise covariance identity.

Fix a calibrated null dyad. Write the spin lift of the marked Lorentz loop as $S=I+zE_{12}$, where $z=s_x+i s_y$ is the complex screen coefficient. The identification of a vector $(u,v,x,y)$ with the Hermitian matrix $\left(\begin{smallmatrix}2v&x+iy\\x-iy&u\end{smallmatrix}\right)$ makes $T\mapsto STS^\dagger$ the earlier Lorentz null rotation. After $k\in\mathbb Z$ traversals, a Hermitian clock form $h=\left(\begin{smallmatrix}a&b\\\bar b&d\end{smallmatrix}\right)>0$ returns as $h_k=(S^{-k})^\dagger hS^{-k}$. The norm using the carried form satisfies $(S^k v)^\dagger h_k (S^k v)=v^\dagger h v$.

To compare the carried form with the base form on the same rays, take the largest relative squared-norm difference, $\Delta=\sup_{v\ne0}|v^\dagger(h_k-h)v|/(v^\dagger h v)$. Direct calculation gives

$$
\det(h_k-\lambda h)=\det(h)\,[\lambda^2-(2+q)\lambda+1],
\qquad q=\frac{a^2 k^2|z|^2}{\det h}.
$$

The generalized eigenvalues are positive and reciprocal, so $\Delta=(q+\sqrt{q^2+4q})/2$. In particular every positive clock form changes when $kz\ne0$. For $\det h=1$, let $T$ be the future unit timelike vector represented by $h^{-1}$ and $T_k$ the vector represented by $h_k^{-1}$. In the Lorentz metric $g$, the squared displacement is $g(T_k-T,T_k-T)=-2(g(T,T_k)+1)=q$.

If the condition number of $h$, computed in the calibrated dyad, is at most $K\ge1$, then $a\ge\lambda_{\min}(h)$ gives $a^2/\det h\ge1/K$. Thus the exact minimum is obtained by substituting $q=k^2|z|^2/K$. At determinant one, $h=\operatorname{diag}(K^{-1/2},K^{1/2})$ attains it and is the unique minimizer when $kz\ne0$. For any tolerance $\epsilon>0$, keeping $\Delta\le\epsilon$ is possible exactly when $K\ge\max(1,k^2|z|^2(1+\epsilon)/\epsilon^2)$. Without a condition-number bound the infimum is zero, approached as the optimal observer's timelike direction tends projectively to the fixed null direction. Under a simultaneous spin-frame change $C$, the loop becomes $CSC^{-1}$ and each form becomes $(C^{-1})^\dagger h C^{-1}$. The relative defect is unchanged. The condition-number budget refers to the chosen calibration and must travel with it if the frame changes.

The replay checks signed loops and the flat control against the earlier Lorentz matrices. For $z=1/7-4i/25$, two traversals at $K=4$ give $q=1409/30625$ at the minimizer. For $z=3$, one loop at the same $K$ has generalized eigenvalues $4,1/4$ and the vector $(1,-1)$ attains $\Delta=3$. It also checks a clock form with a nonreal off-diagonal entry and a simultaneous dyad rescaling.

The geometry uses the pp-wave holonomy described in [Leistner and Schliebner, §3](https://arxiv.org/abs/1306.0120). The clock-dependent positive spin inner product follows [Palmer, Takahashi and Westman, §5.3.1](https://arxiv.org/abs/1108.3896).
