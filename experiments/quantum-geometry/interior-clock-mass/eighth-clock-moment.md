# Does an eighth hold count the clock phases?

Suppose phase-resolved clock measurements at the first seven integer spacings give the same complex coherence $m_1=\cdots=m_7=1/2$. Eight occupied sampled phases can produce any **eighth visibility** between $1/8$ and $1$. Complete extinction at that hold requires at least nine. Both conclusions depend on using one stationary spectrum for all holds. [Shell-record experiment](https://github.com/the-omega-institute/trureturing-experiments/issues/1323#issuecomment-7460487722)

Use one proper-time spacing $\Delta$ and a fixed Hamiltonian $H$. The Ramsey overlap is $m_k=\operatorname{tr}(\rho e^{-ik H\Delta/\hbar})=\int x^k\,d\mu(x)$, where $\mu$ is the distribution of $x=e^{-iE\Delta/\hbar}$ under the energy populations. The shell application uses equally spaced branch proper times and independently calibrates the path phases against a common reference. Real and imaginary quadratures of the first seven complex moments enter the test. A visibility measurement by itself discards their relative phases. Energies separated by integer multiples of $2\pi\hbar/\Delta$ give the same spectral point, and degeneracies contribute their total weight. A classical stationary random frequency produces the same moment data.

## The complex eighth-moment disk

Set $m_0=1$, $m_{-j}=\overline{m_j}$, and $z=m_8$. The Gram matrix of $1,x,\ldots,x^8$ has entries $T_{ij}=m_{j-i}$. The seven interior vectors give $B=(I+\mathbf1\mathbf1^*)/2$, whose eigenvalue along $\mathbf1$ is $4$. Each endpoint has inner products $\mathbf1/2$ with the interior. Projecting out those seven directions subtracts $7/16$ from each entry of the endpoint block. The remaining Gram matrix is

$$
\begin{pmatrix}9/16 & z-7/16\\\bar z-7/16 & 9/16\end{pmatrix}.
$$

Thus $|z-7/16|\le 9/16$. Equality gives rank eight for $T$ and strict inequality gives rank nine. An $r$-point spectrum can have Gram rank at most $r$. Conversely, in the Gram space of a positive Toeplitz matrix, the shift $v_j\mapsto v_{j+1}$, $0\le j<8$, preserves all inner products on its domain. Extend it to a unitary by matching orthonormal bases of the two complements. The spectral weights of $v_0$ reproduce the prescribed moments. Since the orbit through $v_8$ spans this space, the number of distinct positive-weight eigenphases equals its dimension. This proves attainability throughout the disk. It also proves that a point on the circular boundary requires exactly eight sampled phases for a minimal realization. This is an application of the classical finite trigonometric moment theorem. [Yang and Xie, Theorem 1](https://arxiv.org/pdf/1605.02431)

## Constructing the spectra

Write $z=(7+9\tau)/16$ with $|\tau|=1$ on the boundary. The projection of each endpoint onto the seven interior vectors is $h(x)=\sum_{j=1}^7 x^j/8$. The two residual vectors satisfy $x^8-h(x)=\tau(1-h(x))$ almost surely. Every occupied phase is therefore a root of
$$
x^8+(\tau-1)\sum_{j=1}^7 x^j/8-\tau=0 .
$$
The rank argument supplies eight distinct roots of positive weight. Since this polynomial has degree eight, they exhaust its roots and determine the entire boundary spectrum. If $v=(1,x,\ldots,x^7)^T$, its spectral weight is $1/(v^*T_8^{-1}v)$ with $T_8=(I+\mathbf1\mathbf1^*)/2$. This follows by inverting its square Vandermonde factorization. Equivalently the weight is $1/(16-2|\sum_{j=0}^7x^j|^2/9)$.

| Spectrum | Eighth complex moment | Visibility |
|---|---:|---:|
| Eight roots at $\tau=1$ | $1$ | $1$ |
| Eight roots at $\tau=-1$ | $-1/8$ | $1/8$ |
| Eight roots at $\tau=i$ | $(7+9i)/16$ | $\sqrt{130}/16$ |
| Weight $1/2$ at $1$, weight $1/16$ on each of the eight roots of $x^8=-1$ | $0$ | $0$ |

In the last row the uniform eight-root component has its first seven moments zero and eighth moment $-1$. Its cancellation of the unit atom gives an exact nine-phase realization of extinction. All rows give the same first seven moments and hence the same eight-branch clock Gram matrix at the reference hold. They predict different longer-hold interference.

## A finite-error test of the nine-phase minimum

At the ideal extinction target the full Gram matrix has an antisymmetric endpoint eigenvector with eigenvalue $1$, and six interior difference vectors of eigenvalue $1/2$. In the normalized symmetric endpoint and interior directions the matrix is
$$
\begin{pmatrix}1&\sqrt{14}/2\\\sqrt{14}/2&4\end{pmatrix}.
$$
Its smaller eigenvalue $(5-\sqrt{23})/2=0.102084238\ldots$ is the smallest eigenvalue of the full target. If the eight true complex moments differ from the target by at most $\delta$ each, every row of the Hermitian error has absolute sum at most $8\delta$. For $\delta=0.01$, the true matrix has minimum eigenvalue at least $0.022084238$. This excludes every stationary realization with only eight visible phases, without asserting a literal zero from finite samples. Applying it to data requires a simultaneous bound on complex errors, including phase-reference, timing, and preparation systematics. A changing spectrum, or path-dependent couplings beyond the common phase law, can invalidate the rank inference.

Run `python3 experiments/quantum-geometry/interior-clock-mass/eighth_clock_moment.py` from the repository root. The replay finds the eight boundary phases for five orientations of the disk, calculates their individual positive weights and sums the complex harmonics $0,\ldots,8$. It also checks the explicit nine-phase null and the finite-error margin. The largest moment residual across the five spectra is below $5\times10^{-15}$ in these synthetic examples.
