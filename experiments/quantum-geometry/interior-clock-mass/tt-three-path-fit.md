# Three equal pair visibilities do not fix the three-path world matrix

Prepare three of the eight paths of §39.13 with equal weights and leave the other five empty. An ordinary linearly displaced field can give exactly the pair visibilities and purity of a scalar pinch on this seed while its three-path record stays at trace distance **0.116559547** from every such scalar model. This value permits a new fit of the strength and of all path phases. A three-copy measurement distinguishes the records. [Source branches](tt-qutrit-source.md) · [Chapter 39 world-operator formula](https://github.com/the-omega-institute/trureturing-books/blob/c4218ca4cc1f2cca120098d5ce5f1ae4ea5e88cc/books/quantum-geometry/en/ch39-s43-world-operator-complementarity-and-quantum-gravity-closure.md) · [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1392)

## An environmental phase around three paths

Let $w=e^{2\pi i/3}$. On path $j$, displace an initially empty unobserved mode to the coherent amplitude $\sqrt\lambda\,w^j$. The same calculation holds for several coherent modes transformed by this common phase, with $\lambda$ their total mean occupation. After removing independent path phases, the reduced path matrix and its Fourier probabilities are

$$\rho_{jk}=\tfrac13\exp[\lambda(w^{j-k}-1)],\quad
p_k=\tfrac13[1+2v\cos(\theta-2\pi k/3)],\quad
v=e^{-3\lambda/2},\quad \theta=\sqrt3\lambda/2.$$

All three off-diagonal magnitudes equal $v/3$. For the equal-path seed the scalar world formula with $1-\eta=v$ has exactly those magnitudes and the same diagonal. Both have $\operatorname{Tr}\rho^2=(1+2v^2)/3$. Yet the product $27\rho_{10}\rho_{21}\rho_{02}=v^3e^{3i\theta}$ is invariant under independent rephasing of each path. For the scalar family the corresponding product is nonnegative real. For finite $\lambda$ the complete records agree up to rephasing precisely at $\lambda=4\pi k/(3\sqrt3)$ for integers $k\ge0$. This comparison enlarges the book's rational pinch to real $\eta\in[0,1]$ and allows arbitrary path rephasings. The preparation or independently checked populations fix the three equal weights.

The environmental overlap can also be implemented exactly by a classical phase plate. Draw $N$ from a Poisson law of mean $\lambda$ and multiply path $j$ by $w^{jN}$, then discard $N$. Averaging gives the displayed matrix. A phase-referenced control can distinguish this dynamics from a scalar pinch. Identifying the environment as gravitational radiation requires an independent source and coupling calibration.

## The best scalar fit

In the occupied subspace every candidate after rephasing is $\sigma=bI+(1-3b)|u\rangle\langle u|$, where $b=\eta/3$ and the three components of $u$ have modulus $1/\sqrt3$. Order the eigenvalues of $\rho$ as $p_H\ge p_M\ge p_L$. A measurement along the lowest eigenvector of $\rho$ gives the trace-distance lower bound $b-p_L$. In the span of the top two eigenvectors one can find a unit vector perpendicular to $u$. Measuring along it gives the second lower bound $p_M-b$. Their maximum is at least $(p_M-p_L)/2$.

Choose $u$ to be a Fourier eigenvector with eigenvalue $p_H$. This is feasible using only path rephasings. Set $b=(1-p_H)/2$, which belongs to $[0,1/3]$. The three eigenvalues of $\rho-\sigma$ are then $0, (p_M-p_L)/2,-(p_M-p_L)/2$. In the convention $D=\|\rho-\sigma\|_1/2$ the exact minimum is therefore

$$D_{\min}=(p_M-p_L)/2.$$

For $0\le\theta\le\pi/3$ this is $e^{-\sqrt3\theta}\sin\theta/\sqrt3$. It peaks at $\theta=\pi/6$. Beyond that interval $D_{\min}\le v/\sqrt3$, already below the earlier peak. At the optimum $\lambda=\pi/(3\sqrt3)$, the three probabilities are 0.566452427, 0.333333333 and 0.100214240. Reversing the three branch phases interchanges the latter two ports at fixed apparatus calibration. The best-fit scalar has $\eta=0.650321360$. The scalar chosen to fit the pair visibility has $\eta=1-v=0.596225886$.

If only three paths are occupied but the weights $q$ have total-variation error $t$ relative to the uniform preparation, a particular scalar candidate at the same $\eta$ and phases moves by at most $\sqrt6\,t$. Indeed the diagonal term moves by $t$, and the pure term's trace distance is at most $\|\sqrt q-\sqrt{(1/3,1/3,1/3)}\|_2\le\sqrt3\|q-(1/3,1/3,1/3)\|_2\le\sqrt6\,t$. Uncontrolled occupation of additional paths requires its own calibration.

## Phase-independent measurements

One-copy state tomography suffices. Alternatively, measuring a swap on two independently prepared copies gives the purity and fixes the scalar candidate's $v$. Measuring the real part of cyclic permutation on three independently prepared copies gives $\operatorname{Tr}\rho^3$. At fixed purity the predicted scalar value exceeds the environmental value by

$$\frac{2v^3}{9}\big[1-\cos(3\theta)\big].$$

The gap is 0.014628605 at the maximum-distance operating point. Its own maximum is $e^{-\pi/\sqrt3}/9=0.018114837$ at $\lambda=2\pi/(9\sqrt3)$. Interferometer phase measurements of the three off-diagonal entries using a consistent path reference can also obtain the loop product. Fourier port probabilities alone determine eigenvalues when the circulant symmetry has been established independently. Shared random noise across the different copies can change a swap or cycle result; the measurements require independent realizations of the same preparation.

Run `python3 experiments/quantum-geometry/interior-clock-mass/tt_three_path_fit.py` from the repository root. It compares coherent-state overlaps and number residues, evaluates the cyclic moments directly, and checks the minimizing fit and sampled alternatives by diagonalizing their Hermitian matrix differences.
