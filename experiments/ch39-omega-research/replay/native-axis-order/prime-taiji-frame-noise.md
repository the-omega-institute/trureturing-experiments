### How much error can an orthonormal pair of output axes tolerate?

Use the two [Taiji route protocols](prime-weighted-taiji-route-classifier.md) with raw terminal pairs of orthonormal vectors in a single oriented frame. Suppose that the measuring instrument always returns an orthonormal pair even after perturbation. Bound its Euclidean error on the two columns together by $\epsilon$ and the independent calibrated scalar error by $\eta$, with both bounds closed and nonnegative.

For two exact $3\times2$ frames $U,V$, the error needed for a common orthonormal report $C$ is at least $\sqrt{4-\|U+V\|_*}$, where $\|\cdot\|_*$ is the sum of the singular values. Indeed $\|C-U\|_F^2=4-2\langle C,U\rangle_F$, and $\langle C,U+V\rangle_F\le\|U+V\|_*$. For the frames of these experiments the bound is attained. When $U+V$ has full column rank, choose its polar factor $C=(U+V)[(U+V)^\mathsf T(U+V)]^{-1/2}$. The two errors agree because $(U-V)^\mathsf T(U+V)=U^\mathsf T V-V^\mathsf T U$ is skew-symmetric and its product with a symmetric matrix has trace zero. If one column agrees and one reverses, keep the common column and take the other along the perpendicular to both input axes. If both columns reverse, rotate the original two columns through a quarter turn in their plane. These choices also attain the bound.

The four possible relative configurations are listed below. For a three-cycle the two diagonal entries of $U^\mathsf T V$ vanish, and precisely one off-diagonal entry is $\pm1$. Hence $(U+V)^\mathsf T(U+V)$ has eigenvalues $3$ and $1$.

| Relative position of the two frames | Original gate pairs | Extended gate pairs | Error for a common frame |
| --- | ---: | ---: | --- |
| Both axes agree | 96 | 384 | $0$ |
| Signed three-cycle of the coordinate axes | 640 | 2560 | $\epsilon_*=\sqrt{3-\sqrt3}$ |
| Exactly one axis reverses | 192 | 768 | $\sqrt2$ |
| Both axes reverse | 96 | 384 | $2$ |

For a fixed cutoff write $r_0$ for half the minimum scalar difference over cross-route pairs in the first row, and $r_c$ for the corresponding quantity in the second. For the four cutoffs in the next table, all active odd-prime signs are among the measured registers. Every candidate and each conflicting pair can be realized by prime conductors. For $0\le\epsilon<\epsilon_*$ the sharp scalar requirement is $\eta<r_0$. For $\epsilon_*\le\epsilon<\sqrt2$ it is $\eta<\min(r_0,r_c)$. At $\epsilon\ge\sqrt2$ there are opposite routes starting with the same arithmetic conductor and gate whose terminal frames differ by a one-axis reversal, so even an exact scalar cannot distinguish all routes. At the two switch values the common orthonormal report specified above is attained. A common corrected scalar is attained at or above half the relevant arithmetic difference.

| Gates | Exposure | $r_0$ (interval or exact value) | $r_c$ (interval or exact value) |
| --- | ---: | --- | --- |
| 32 | 8 | $(0.03474839551884,0.03474839551885)$ | $0$ |
| 32 | 14 | $(0.00712877561159,0.00712877561160)$ | $(0.00261585012691,0.00261585012692)$ |
| 64 | 14 | $(0.00261585012691,0.00261585012692)$ | $0$ |
| 64 | 18 | $(0.00281949310729,0.00281949310730)$ | $(0.00281949310729,0.00281949310730)$ |

In the entire first-exposure intervals $7<X\le11$ and $13<X\le17$, the three-cycle minimum is exactly zero. In the original protocol one can keep every sign negative apart from $2$, and switch only the unmeasured sign at $13$. In the extended protocol one can keep every sign negative and switch only the unmeasured sign at $17$. These pairs have cyclically related frames and identical scalars. With confinement throughout either interval, identification therefore holds exactly for $\epsilon<\epsilon_*$ and $\eta<r_0(X)$. The [exact calculation](prime-taiji-frame-noise.py) groups the signed coordinate frames and encloses the arithmetic minima with rational bounds for prime logarithms. [Real exposures and the five exceptional values](prime-taiji-real-exposures.md)
