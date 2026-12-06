# Two independently calibrated clocks on one passive source

Can a shared set of harmonic modes produce a measured conditional phase while fitting the independent resource limits of both clocks? Three holds, at times 0, Δ and 2Δ, already discriminate between spectra that fit the individual loss records. All quantities below are dimensionless. The frequencies, occupation numbers and signed couplings stay fixed across the three holds. The feasibility result allows arbitrary positive frequencies and vacuum modes. A measurement of the actual spectrum or temperature can impose further restrictions. [Passive clock response and phase convention](clock-noise-response.md)

For clock i write Lᵢ(k)=−log visibility at kΔ. Let Θ(k) be the unwrapped conditional phase and δ² its centered second difference. Define Uᵢ=2Lᵢ(1), Vᵢ=Uᵢ−δ²Lᵢ(1), and D=δ²Θ(1)/2. With qⱼ=1−cos(ωⱼΔ) and aᵢⱼ=(2nⱼ+1)fᵢⱼ², these are

$$
 U_i=\sum_j a_{ij}q_j,\qquad V_i=\sum_j a_{ij}q_j^2,\qquad
 D=\sum_j f_{Aj}f_{Bj}q_j\sin(\omega_j\Delta).
$$

Bᵢ is an independently calibrated upper bound on ∑aᵢⱼ in this displacement normalization. The direct phase proportional to hold time cancels in D. The cosine and sine refer to the same mode at both clocks.

## Sharp joint condition

Each clock needs Bᵢ≥0, 0≤Vᵢ≤2Uᵢ and Uᵢ²≤BᵢVᵢ. If either Vᵢ=0, the only joint phase curvature is D=0 and any feasible marginal of the other clock is attainable. Otherwise set Wᵢ=2Uᵢ−Vᵢ and sᵢ=Bᵢ−Uᵢ²/Vᵢ. A finite shared vacuum spectrum can reproduce the three histories, with a free direct phase slope, exactly when the individual conditions and the following two inequalities hold.

$$
 D^2\le\min(V_AW_B,V_BW_A),
$$

$$
 |D|\left|\frac{U_A}{V_A}-\frac{U_B}{V_B}\right|
 \le \sqrt{s_A(W_B-D^2/V_A)}+\sqrt{s_B(W_A-D^2/V_B)}.
$$

Consequently, if both resources are at their individual minima and V_A/U_A differs from V_B/U_B, the common phase curvature must vanish. Equality in the individual variance bound pins each active mode to its own value of q. Opposite signs of D can be produced by reversing the sign of one clock's forces.

## Why the bounds suffice

Use a positive matrix-valued frequency measure. A thermal mode contributes the real positive matrix (n+1)ffᵀ at angle +ωΔ and nffᵀ at −ωΔ. Averaging it with its reflection after changing the sign of the B coordinate preserves the measured diagonal cosine moments and the cross sine moments. It removes the unmeasured quadratures. Missing capacity in either Bᵢ can be added at angle zero as a diagonal mass for this completion.

Write B, U, V for the diagonal matrices of individual values, and J for the two-by-two matrix with off-diagonal entries one and diagonal zero. The resulting raw moments at lags zero, one and two have the form M₀=B, M₁=B−U+itJ and M₂=B−4U+2V+2i(t−D)J. The free real number t is the unweighted cross sine moment. Form the block Toeplitz matrix T with entries Mₖ₋ⱼ at the three successive times, M₋ₖ=Mₖ†. Centering the time labels gives the invertible function basis 1, q=1−cos(ωΔ), sin(ωΔ). The coordinates (1_A,q_A,sin_B) and (1_B,q_B,sin_A) are orthogonal after the reflection average. Their Gram matrices are

$$
 G_i=\begin{pmatrix} B_i&U_i&t\\ U_i&V_i&D\\t&D&W_j\end{pmatrix},\quad j\ne i.
$$

Indeed sin²(ωΔ)=2q−q² and q sin(ωΔ)=sin(ωΔ)−sin(2ωΔ)/2. For Vᵢ>0 the Schur complement of its diagonal entry makes t lie in the closed interval with center D Uᵢ/Vᵢ and radius √(sᵢ(Wⱼ−D²/Vᵢ)). Two closed intervals intersect precisely under the displayed overlap condition. If Vᵢ=0 its Gram coordinates force Uᵢ=D=0. The other marginal with V>0 has a realization at q=V/U with resource U²/V.

For the converse, positive T is the Gram matrix of six vectors. Shifting the first two time slices to the last two preserves their Gram matrix and defines an isometry of their spans. Extend it to a unitary in the same finite-dimensional space. Its spectral projections, compressed to the two central clock coordinates, yield positive two-by-two weights with the required moments. Replacing each weight by its real part preserves every moment because Mₖ is symmetric under ordinary transpose. Each resulting real positive weight is a sum of real rank-one matrices ffᵀ and thus gives actual vacuum modes with signed forces. Modes at angle zero contribute no measured loss or curvature and can be dropped within the upper budgets. Choosing the constant direct phase slope recovers the measured first phase. This uses the classical block trigonometric moment representation. [Zagorodnyuk, Theorem 1 and equations (13)–(18)](https://arxiv.org/pdf/1012.1534)

## A phase that passes both separate tests

Take (U_A,V_A)=(1/2,1/4), (U_B,V_B)=(3/2,9/4), and |D|=1/4. Each minimum budget is one. For these data the exact coupled resource frontier is

$$
 \sqrt{(B_A-1)/2}+\sqrt{13(B_B-1)/18}\ \ge\ 1/3 .
$$

At B_A=1 the threshold is B_B=15/13. At equal budgets B_A=B_B=1+s the threshold is s=2/(3+√13)²≈0.045836543. The following two positive-frequency preparations reproduce the same records. Table entries show squared real forces at zero occupation. For D>0 choose the same sign on the shared mode and the positive sine branch. Changing one sign gives D<0.

| Preparation | q | f_A² | f_B² |
|---|---:|---:|---:|
| A at minimum, B at 15/13 | 1/2 | 1 | 1/3 |
| | 13/8 | 0 | 32/39 |
| Three-mode control | 1 | 1/8 | 1/2 |
| | 1/3 | 9/8 | 0 |
| | 7/4 | 0 | 4/7 |

The three-mode control uses budgets (5/4,15/14). At each budget 1.01 the records are excluded. The exclusion persists if each reported U, V and |D| has simultaneous absolute error at most 0.001 and each budget upper estimate can rise by 0.001. Bounding the left side of the overlap inequality from below gives more than 0.32. Its two radii are below 0.13 and 0.11, even after dropping their negative D²/V terms. These errors apply to the inferred moments and resource estimates. A laboratory use needs simultaneous uncertainty coverage from the visibility, phase-unwrapping and calibration procedure. This experiment uses constructed records.

From this directory run `python3 joint_clock_budget.py`. The replay uses rational comparisons at the resource boundary, reconstructs both signs from the actual hold histories and checks 120 independently generated thermal controls.
