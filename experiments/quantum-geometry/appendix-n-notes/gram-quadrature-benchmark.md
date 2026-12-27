# Replay of the quadrature benchmark

This note supports item 4 of the remark on the Mellin–Plancherel solver for the Nyman–Beurling Gram matrix in Appendix N of *Geometric Intuition for Quantum Computing*: the rows of the benchmark table at and below the Nyquist scale that are well conditioned, the four values of $d_N^2$, and the comparison at $N=128$, $T=1600$ and $T=2000$.

## Setting

With $C=\log(2\pi)-\gamma$ and $V(a,b)=b^{-1}\sum_{k=1}^{b-1}(ak\bmod b)\cot(\pi k/b)$, the scaled Gram matrix $A_N=D^{1/2}G^{\mathrm{NB}}_ND^{1/2}$ has the closed form of Vasyunin,
$$
(A_N)_{ab}=\frac{C(a+b)+(a-b)\log(b/a)-\pi\bigl(V(a,b)+V(b,a)\bigr)}{2\sqrt{ab}}
$$
for coprime $a,b$, and $(A_N)_{ga,gb}=(A_N)_{ab}$. The right-hand side is $\tilde b_a=(\log a+1-\gamma)/\sqrt a$ and $d_N^2=1-\tilde b^\top A_N^{-1}\tilde b$. By the Mellin–Plancherel identity of item 1,
$$
(A_N)_{ab}=\frac1{2\pi}\int_{\mathbb R}\frac{\lvert\zeta(\frac12+it)\rvert^2}{\frac14+t^2}\cos\bigl(t\log(b/a)\bigr)\,dt .
$$
$A^{(T)}_N$ is the same integral over $\lvert t\rvert\le T$, and the quadrature matrix $Q$ uses panels of width $H=\frac18$ with $8$ Gauss–Legendre nodes each. For the exact quadrature solve $x=Q^{-1}\tilde b$ the squared excess is $d_{\mathrm{true}}^2-d_N^2=(x-x_*)^\top A_N(x-x_*)$ with $x_*=A_N^{-1}\tilde b$, the norm excess is $d_{\mathrm{true}}-d_N$, and the squared certificate is $\lVert A_N-Q\rVert_2^2\lVert x\rVert_2^2/\lambda_{\min}(A_N)$.

## Values

| $N$ | $T$ | $\lVert A_N-A^{(T)}_N\rVert_2$ | $\lambda_{\min}(Q)$ | squared excess | norm excess | squared certificate |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 25 | 0.15009 | 1.4005e-5 | 8.1671e-1 | 7.7980e-1 | 7.530383 |
| 16 | 50 | 0.08888 | 3.4052e-2 | 5.1299e-4 | 1.9039e-3 | 0.345785 |
| 32 | 100 | 0.07073 | 1.7102e-2 | 1.5531e-4 | 6.5330e-4 | 0.461165 |
| 64 | 200 | 0.04753 | 9.6613e-3 | 4.0998e-5 | 1.9202e-4 | 0.402251 |
| 128 | 400 | 0.03400 | 4.8135e-3 | 1.5106e-5 | 7.6824e-5 | 0.407677 |
| 128 | 1600 | | 6.411e-3 | 7.1124e-7 | 3.6185e-6 | 0.046040 |
| 128 | 2000 | | 6.497e-3 | 4.6074e-7 | 2.3441e-6 | 0.032749 |

The values of $d_N^2$ rounded to six places are $0.017894$, $0.014052$, $0.011376$ and $0.009659$ for $N=16,32,64,128$. In the original coordinates $G^{\mathrm{NB}}_{128}$ the relative spectral error $\lVert G-\widehat G\rVert_2/\lVert G\rVert_2$ of the quadrature is $0.053419\%$ at $T=1600$ and $0.044300\%$ at $T=2000$, and $Q$ is positive definite in both cases. These numbers agree with the book in every printed digit, and each certificate lies below the printed outward-rounded value.

## What the program checks

[gram-quadrature-benchmark.py](gram-quadrature-benchmark.py) needs python-flint 0.9.0 for $\zeta(\frac12+it)$ and NumPy for the linear algebra. It forms $A_N$ from the closed form, $Q$ from $8$ nodes per panel and $A^{(T)}_N$ from $26$ nodes per panel, whose difference from the exact truncated integral is far below the printed digits, and compares all entries of the table above with the book. The computation is in double precision, which suffices for these rows because $\lambda_{\min}(Q)\ge1.4\times10^{-5}$. It is a floating-point replay, not an interval certificate. The rows with $\lambda_{\min}(Q)<10^{-9}$, which need several hundred to several thousand bits, the step counts of the double-precision CG and Chebyshev runs, and the Schur-pruning comparison are not replayed here.
