# A fixed-point schedule for the Chebyshev solve

This note supports the fixed-point schedule in items 2 and 3 of the remark on the Mellin–Plancherel solver in Appendix N of *Geometric Intuition for Quantum Computing*: the depths $D_{\mathrm{op}}$ and $D_{\mathrm{tot}}$, the constants $X_{\mathrm{env}}$, $\beta_{\mathrm{gate}}$, $\Gamma_{\mathrm{op}}$, the bit count $B$ and the error statements (i)–(iii), and the weight rounding with $Z_{\max}=4+2T$.

## Setting

The notation is that of the remark. $A_N$ has spectrum in $[L,CN]$ with $L=(36NH_N^2)^{-1}$ and $C=\log(2\pi)-\gamma$. The surrogate $S_{\mathbb R}$ satisfies $\lVert A_N-S_{\mathbb R}\rVert_2\le\tau L/6$, so its spectrum lies in $[a,U_*]$ with $a=L/2$ and $U_*=3CN/2$. Put $R_*=\tau\sqrt L/6$, $d=(U_*+a)/2$, $c=(U_*-a)/2$, $\rho_j=T_j(d/c)$, $q=(\sqrt{U_*/a}-1)/(\sqrt{U_*/a}+1)$, and let $k$ be the least integer $k\ge1$ with $2U_*\sqrt{CN}\,q^k/a\le R_*/4$. The Chebyshev iteration is $x_0=0$, $x_1=\tilde b/d$ and
$$
x_{j+1}=x_j+\frac{2\rho_j}{c\rho_{j+1}}(\tilde b-S_{\mathbb R}x_j)+\frac{\rho_{j-1}}{\rho_{j+1}}(x_j-x_{j-1})\qquad(j\ge1).
$$
The schedule uses $u=2^{-B}$, $W'=\max\{2,W_{\mathrm{tot}}+1\}$, $\beta=\beta_{\mathrm{gate}}=2(1+W')$, $D=D_{\mathrm{tot}}=D_{\mathrm{op}}+6$, $X=X_{\mathrm{env}}=1+\sqrt{CN}+2\sqrt{CN}/a$ and $\Gamma_{\mathrm{op}}=\sqrt N(1+3D)\beta^D(1+X)$, with $B$ as in the remark.

## Propagation lemma

Consider a layered network in which every gate forms a linear combination of at most three values of the previous level with coefficients whose absolute values sum to at most $2W'$. Suppose that every input value has absolute value at most $X$ and is stored with error at most $u$, every coefficient is stored with error at most $u\le\frac12$, and every gate output is rounded once with error at most $u$. Then at level $\ell$ every exact value is at most $\beta^\ell X$ in absolute value and every computed value differs from it by at most $(1+3\ell)\beta^\ell(1+X)u$.

*Proof.* Let $m_\ell$ and $e_\ell$ be the two bounds at level $\ell$, so $m_0=X$ and $e_0=u$. For a gate $z=\sum c_ix_i$ the exact value satisfies $\lvert z\rvert\le2W'm_\ell\le\beta m_\ell$. The computed value differs by at most $\sum\lvert\hat c_i\rvert e_\ell+\sum\lvert\hat c_i-c_i\rvert\lvert x_i\rvert+u\le(2W'+3u)e_\ell+3um_\ell+u$. Since $2W'+3u\le\beta$, induction gives $e_{\ell+1}\le(1+3\ell)\beta^{\ell+1}(1+X)u+3\beta^\ell Xu+u\le(1+3(\ell+1))\beta^{\ell+1}(1+X)u$. $\square$

The gates of one Chebyshev step have this form. The collision sums, the FFT additions and the pairwise sums over $(j,\ell)$ have coefficients $\pm1$. A butterfly $v\pm cw$ with $\lvert c\rvert=1$ has real and imaginary parts with three terms and coefficient sum at most $1+\sqrt2$. A Taylor factor $e^{-i\xi_jy_a}(M(y_a-g_a))^\ell/\ell!$ has modulus at most $(\pi/2)^\ell/\ell!\le\pi/2$ because $\lvert M(y_a-g_a)\rvert\le2\pi M/K\le\pi/2$, and a mode factor $(-im/M)^\ell$ has modulus at most $1$, so complex multiplication by either has coefficient sum at most $\pi$. A stored weight is at most $W_{\mathrm{tot}}$. The update has coefficients $1+\rho_{j-1}/\rho_{j+1}$, $-\rho_{j-1}/\rho_{j+1}$ and $2\rho_j/(c\rho_{j+1})$, of absolute values at most $2$, $1$ and $2/c\le2$, and $5\le2W'$ because $W_{\mathrm{tot}}=C+1$. For each pair $(j,\ell)$ the matrix–vector product scales by the Taylor factors, scatters and sums collisions pairwise ($\lceil\log_2N\rceil$ levels), applies the FFT ($\log_2K$ levels) and the mode factors, sums the $J$ values of $\ell$ ($\lceil\log_2J\rceil$ levels) and applies the weights. The reverse pass applies the conjugate mode factors, the adjoint FFT ($\log_2K$ levels), gathers, applies the conjugate Taylor factors and sums over the $Jp$ pairs ($\lceil\log_2(Jp)\rceil$ levels). With the five scaling levels this is $D_{\mathrm{op}}$, and the residual and the update add six levels. Applied to the $N$ output coordinates of a step, the lemma bounds the $\ell^2$ error of one step, one matrix–vector product or one residual evaluation by $\sqrt N(1+3D)\beta^D(1+X)u=\Gamma_{\mathrm{op}}u$. The first term in the definition of $B$ gives $2\beta^D(1+X)\le2^{B-2}$, so with $B$ signed integer bits no value overflows.

## Accumulation over the iteration

Let $\varepsilon_j=x_*-x_j$ with $x_*=S_{\mathbb R}^{-1}\tilde b$, and suppose the computed $x_{j+1}$ carries an additional local error $g_{j+1}$. Using $\rho_{j+1}+\rho_{j-1}=2(d/c)\rho_j$, the vectors $w_j=\rho_j\varepsilon_j$ satisfy
$$
w_{j+1}=2\mu\,w_j-w_{j-1}-\rho_{j+1}g_{j+1},\qquad\mu=\frac{d-S_{\mathbb R}}c .
$$
A perturbation $h$ added at step $m$ reaches step $k$ as $U_{k-m}(\mu)h$, where $U_r$ is the Chebyshev polynomial of the second kind. The spectrum of $\mu$ lies in $[-1,1]$, where $\lvert U_r\rvert\le r+1$, and $\rho_m/\rho_k\le1$ for $m\le k$. Hence the local error of step $m$ contributes at most $(k-m+1)\lVert g_m\rVert$ to $x_k$, and the total error after $k$ steps is at most $\sum_{m=1}^k(k-m+1)\Gamma_{\mathrm{op}}u=\frac{k(k+1)}2\Gamma_{\mathrm{op}}u$.

The exact iterates satisfy $\varepsilon_j=\frac{T_j(\mu)}{T_j(d/c)}\varepsilon_0$, so $\lVert x_j\rVert\le2\lVert x_*\rVert\le2\lVert\tilde b\rVert/a$. Moreover $\lVert\tilde b\rVert^2\le\lambda_{\max}(A_N)\,\tilde b^\top A_N^{-1}\tilde b\le CN$. Thus all inputs of a step, namely $x_j$, $x_{j-1}$ and $\tilde b$, have coordinates at most $X$ as long as the accumulated error is at most $1$, which (ii) below guarantees inductively. The exact residual after $k$ steps is $\lVert S_{\mathbb R}\varepsilon_k\rVert\le U_*\cdot2q^k\lVert x_*\rVert\le2U_*\sqrt{CN}q^k/a\le R_*/4$ by the choice of $k$, since $1/T_k(d/c)\le2q^k$.

## The three error statements

With $u=2^{-B}$ and the three terms in the definition of $B$:

(i) $8N(2Mp)/\Delta_{\mathrm{sur}}\le2^{B-2}$ gives $\delta_w\le2Mpu\le\Delta_{\mathrm{sur}}/(32N)\le\Delta_{\mathrm{sur}}/(8N)$.

(ii) $8\max(1,U_*)\Gamma_{\mathrm{op}}k(k+1)/(2R_*)\le2^{B-2}$ gives $\frac{k(k+1)}2\Gamma_{\mathrm{op}}u\le R_*/(32\max(1,U_*))$. This is at most $1$, and multiplied by $\lVert S_{\mathbb R}\rVert\le U_*$ it is at most $R_*/8$, so the exact residual of the computed iterate is at most $R_*/4+R_*/8=\frac38R_*$.

(iii) The same inequality gives $\Gamma_{\mathrm{op}}u\le R_*/8$, the error of the final residual evaluation, so the computed residual norm plus this error is at most $\frac58R_*$. Outward rounding of the norm in the remaining $\frac38R_*$ gives a certified residual at most $R_*$.

## Weight rounding

DLMF (25.2.8) with cutoff $1$ gives $\zeta(s)=1+\frac1{s-1}-s\int_1^\infty(x-\lfloor x\rfloor)x^{-s-1}dx$, hence $\lvert\zeta(\frac12+it)\rvert\le1+2+2\lvert s\rvert\le4+2\lvert t\rvert$, and $\lvert Z(t)\rvert$ is the same number. For a node with Gauss weight $\alpha\le1$ and weight $\omega=\alpha\lvert\zeta(\frac12+it)\rvert^2/(2\pi(\frac14+t^2))$, an absolute error $\epsilon\le1$ in the value of $\zeta$ changes $\omega$ by at most $\alpha(2Z_{\max}+1)\epsilon\cdot\frac4{2\pi}\le\gamma_{\mathrm{wt}}\epsilon$ with $\gamma_{\mathrm{wt}}=\frac2\pi(2Z_{\max}+1)$ and $Z_{\max}=4+2T$. Value accuracy $u/(4\max(1,\gamma_{\mathrm{wt}}))$, a further $u/4$ for the remaining operations and rounding to the nearest multiple of $u$ (then clipping at zero) give per-weight error at most $u$, hence $\delta_w\le2Mpu$.

## What the program checks

[fixed-point-schedule.py](fixed-point-schedule.py) needs python-flint 0.9.0. Part 1 runs 60 random layered networks in exact rational arithmetic, rounding every gate and perturbing every coefficient, and checks the bounds of the propagation lemma at every level. Part 2 evaluates the schedule for five choices of $(N,\tau,T)$ with $N$ from $16$ to $4096$ and checks that $k$ is the least admissible integer, that (i)–(iii) hold, that no value overflows and that the panel width satisfies $H\le\frac12$ and $H\log N\le1$. This is a written proof with a computer check, not a Lean verification.
