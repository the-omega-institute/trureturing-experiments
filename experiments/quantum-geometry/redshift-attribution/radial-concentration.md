# Eight radial records in two measurement windows

Can eight orthogonal preparations of the same radial shell degree of freedom all give a large probability for one clock reading? In the calibrated Fourier model below, when the window product is $B=2$, the greatest achievable common probability is approximately $0.25$. Even if one percent of the area probability escapes the chosen interval on average, at least one preparation must have clock-window probability at most $0.36$.

## Which shell and which readout?

Take a flat center and two crossing, escaping null shells with fixed exterior ADM mass $H$. At crossing radius $r>2H$ let $0<d<H$ be the intervening mass before crossing, and $f_d=1-2d/r$. Use the reduced incoming canonical coordinates $q=-2r_d^*(r),\ p=-d$ with $\{q,p\}=1$, where $\partial_r r_d^*=1/f_d$. Thus $\{r,d\}=f_d/2$. For $A=r^2$ and $Y=-\log(f_d)/2$ one obtains $\{A,Y\}=1$ since $(\partial_d Y)_r=1/(rf_d)$. The geometric sphere area is $4\pi A$. Here masses are geometric lengths, and the quantum of action for this normalization is $\hbar_{\rm g}=G\hbar/c^3$, in units of area. Holding $H$ fixed leaves $d$ dynamical. [Reduced dynamics of two null shells](https://arxiv.org/abs/gr-qc/0112062)

If $I=[a,b]$ with $a>4H^2$, classical allowed points satisfy $0<Y<L(A)=-\log(1-2H/\sqrt A)/2$. The rectangle with $J=[0,L(a)]$ contains the curved region. The proposed quantum readout takes the radial wavefunction on $A>4H^2$, extends it by zero, and measures squared Fourier amplitude with kernel $\exp(-iAY/\hbar_{\rm g})/\sqrt{2\pi\hbar_{\rm g}}$. This is a normalized positive operator-valued measure on the whole real $Y$ axis. The classical canonical bracket motivates this choice. A test needs an independent calibration of its interference response to coherent radial superpositions, as well as a radius calibration. Static-clock rate ratios calibrate a classical lapse. Measuring a second classical clock rate alone does not implement the proposed Fourier readout.

## Eight equally detectable preparations

Let $P$ project onto $I$, let $F$ denote the full-line Fourier transform after zero extension, and put $K=P F^\dagger 1_J F P$ on $L^2(I)$. Write its eigenvalues in decreasing order and set $S_8=\sum_{i=1}^8\lambda_i$. For eight orthonormal wavefunctions supported on $I$, the sum of their $J$ probabilities is bounded by $S_8$ by the Ky Fan maximum principle. To make even the least likely preparation as detectable as possible, take the first eight normalized eigenfunctions and mix their amplitudes with the orthogonal eight-by-eight Walsh matrix. Each matrix entry has squared modulus $1/8$. The eight output wavefunctions remain orthogonal and every probability equals $S_8/8$. This proves the exact optimum for the minimum. [Slepian and Pollak on finite Fourier concentration](https://doi.org/10.1002/j.1538-7305.1961.tb03976.x)

For globally orthonormal states with mean area leakage $\epsilon=\sum_j\|(1-P)\psi_j\|^2/8$, the eight restricted states can lose orthogonality. Their frame operator $P(\sum_j|\psi_j\rangle\langle\psi_j|)P$ lies between zero and the identity and has trace at most eight. Its trace against $K$ is therefore at most $S_8$. Apply the triangle inequality in the direct sum of eight output spaces, using that the band measurement is a contraction. The least clock-window probability is bounded by the mean, which gives
$$
\min_j p_j\ \le\left(\sqrt{S_8/8}+\sqrt{\epsilon}\right)^2 .
$$

## A certificate for the numerical value

Set $B=|I||J|/(2\pi\hbar_{\rm g})$ and $c=\pi B/2$. Remove the band-center phase and rescale each interval to $[-1,1]$. The kernel of $K$ is $\sin(c(x-y))/[\pi(x-y)]$, whose trace is $B$. Average the rank-one projectors of the normalized plane waves $e^{icxu}/\sqrt2$ uniformly over $-1\le u\le1$, with total weight $B$, to recover $K$. Project onto polynomials through degree seven, equivalently the first eight Legendre polynomials. The integral remainder for the plane wave's degree-seven Taylor polynomial has magnitude at most $|cxu|^8/8!$. Orthogonal projection can only reduce the squared error. Both normalized sixteenth moments of $x,u$ equal $1/17$. The trace missed by this trial space bounds the trace missed by the top eight eigenfunctions:
$$
0\le B-S_8\le B\,{c^{16}\over (8!)^2\,17^2}.
$$
At $B=2$, using $\pi<22/7$ gives $0.24995178<S_8/8\le0.25$. Independently, quadrature at orders 20 and 36 gives $0.249999999992$. Direct Fourier integration verifies each of the eight Walsh preparations. With $\epsilon=0.01$, the rigorous upper bound is $(1/2+1/10)^2=9/25$.

A falsification requires independently verified orthogonality of eight pure states on this *single radial mode* at common ADM mass, and the same calibrated instruments on every preparation. Orthogonal clock energy labels, polarizations, ancillas or different ADM sectors can distinguish the total states while leaving their radial parts identical. A measured violation with these controls would challenge the proposed radial representation or readout. The probabilities above are calculated values. [Experiment registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1276)

Run `python3 experiments/quantum-geometry/redshift-attribution/radial_concentration.py` from the repository root.
