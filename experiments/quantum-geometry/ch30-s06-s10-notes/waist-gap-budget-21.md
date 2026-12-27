# The budget-21 missing arc and its zero-clock test

Supports Section 30.6.3 of *Geometric Intuition for Quantum Computing*, the three paragraphs on words with two body-diagonal gates: minimum costs $20$ and $22$, the control pointer $(-29404,-7023,-12624)/181^2$, and the zero-clock test at $T=10^{18}$ with error $1/(400D)$, $D=181^2 5^{21}$.

Program: [`waist-gap-budget-21.py`](waist-gap-budget-21.py).

## Setting

$p=181$. Words start at a signed coordinate pole and use exactly two letters $13\pm2i\pm2j\pm2k$ (squared norm $181$) with the six letters $1\pm2u$ (squared norm $5$) between, before and after them; free proper signed coordinate permutations are moved to the start. The cost is the number of squared-norm-$5$ letters. The target is $w=(0,32039,-6840)/181^2$, the image of $j$ under the relative spin $(180-19i)/181$; the program checks $(756+65i)(745-144i)=3181(180-19i)$ and computes $w$.

## Cost bounds

1. **Unique descent at $5$.** For a primitive point of denominator $5^h$ or $181\cdot5^e$ ($e>0$), exactly one of the six squared-norm-$5$ letters lowers the exponent of $5$ and the other five raise it. (Write the numerator modulo $25$: on an isotropic vector modulo $5$ exactly one letter cancels both remaining coordinates; the program checks this on all $24$ isotropic vectors modulo $5$.) Hence the prefix before the first squared-norm-$181$ letter can be taken to be a shortest descent from a pole, of length $h$, and similarly for the suffix of length $s$.
2. **The shell.** Between the two squared-norm-$181$ letters the denominator is $181\cdot5^e$. The program enumerates all primitive integer points of squared length $181^2$ (the *shell*, $1080$ points) and finds that each has exactly two squared-norm-$5$ letters keeping it on the shell. The non-backtracking walk (never the inverse of the previous letter) partitions the labelled shell edges into $48$ cycles of length $45$. Off the shell ($e>0$) the unique descending letter gives trees hanging from the shell, so a reduced middle that uses shell edges descends $h'$ times, runs along one cycle, and ascends.
3. **Working backward from $w$.** At least three squared-norm-$5$ letters are needed before a squared-norm-$181$ letter can lower the exponent of $181$ (the program finds $0,0,0,8$ admissible descents after $0,1,2,3$ letters).
4. **Admissible middle lengths.** For the split $(h,s)=(0,3)$ the possible middle lengths are $g\in\{15,19,21,24,28,30\}+45\mathbb Z_{\ge0}$ (forward offsets on the cycles plus depths). If cancellation in the middle is allowed, inserting an inverse pair keeps parity, so the least even and odd middles are $24$ and $15$; a middle of length $17$ is reached by padding the length-$15$ middle, giving cost $0+17+3=20$. If the middle must be reduced and has length $17$, the program shows that only the splits $(1,4)$ and $(2,3)$ admit it, so the cost is at least $17+5=22$, and a replayed word attains $22$. So budget $21$ leaves a missing arc.
5. **Control.** A reduced $17$-letter middle between two copies of the same squared-norm-$181$ letter, starting from $j$, reaches $(-29404,-7023,-12624)/181^2$: same least denominator, and its $k$ coordinate is nonzero, so the Gram rank with $i,j$ is three, as for $w$ (determinant $46785600/1073283121$).

## Zero-clock test

By the classical Riemann hypothesis, proved and frozen in trureturing as `D5/S3/Zeros/GRH.riemannHypothesis`, every nontrivial zero is $\rho=1/2+i\gamma$. Both preparations share a mounting, a phase origin $\alpha$ and a scale $b$ with $|T\log(b/181)|\le1$, $T=10^{18}$. At each ordinate $0<\gamma\le T$ (with multiplicity) the pointer is rotated about $i$ by $\alpha+(\gamma/2)\log b$, and the squared projections on $j$, $k$ and $n=(3j+4k)/5$ are summed with weight $1/T$, giving $m_j,m_k,m_n$. Writing the $(j,k)$ part of the pointer as $u=y+iz$,
$$C=m_j-m_k+\tfrac{i}{12}(25m_n-9m_j-16m_k)=\kappa u^2,\qquad \kappa=e^{2i\alpha}T^{-1}\sum_{0<\gamma\le T}b^{i\gamma}.$$

*Gain.* The explicit Landau estimate with a sharp height cutoff is taken from *OMEGA Unification* (a separate book, `books/omega-unification/` in trureturing-books), Appendix C, Section C.1. With its constant $10^6$ it is a written derivation there, not a frozen statement (the frozen Landau theorem covers only the limit at a fixed base), and it is not re-derived here. It holds without the Riemann hypothesis and says that for $x>1$, $T\ge2$ and $q$ the prime power nearest to $x$,
$|\sum_{0<\gamma\le T}x^\rho+\frac{\Lambda(q)}{2\pi}J_T(\log(x/q))|\le10^6[x\log^2(3xT)+\log(2T)/\log x]$, $J_T(v)=\int_0^Te^{ivt}dt$. The Riemann hypothesis enters only through $b^\rho=\sqrt b\,b^{i\gamma}$. With $x=b$, $180.5<b<181.5$, $q=181$ and $\delta=T\log(b/181)\in[-1,1]$, dividing by $T\sqrt b$ gives
$$e^{-2i\alpha}\kappa=-\frac{\log181}{2\pi\sqrt b}\int_0^1e^{i\delta t}dt+E,\qquad |E|\le\frac{10^6(182\cdot50^2+10)}{13T},$$
using $\log(3bT)<50$, $\log b>5$, $13<\sqrt b<14$. Since $\operatorname{Re}\int_0^1e^{i\delta t}dt\ge\int_0^1(1-t^2/2)dt=5/6$ and $\pi<22/7$, $|\kappa|>25/528-|E|>1/22$.

*Errors.* An absolute error $\epsilon$ in each of $m_j,m_k,m_n$ moves $C$ by at most $(25/6)\epsilon$ (the maximum over the eight corners of the error cube, checked exactly). Every budget-$21$ candidate $v$ has coordinate denominators dividing $D$. For $v\ne\pm w$ the factors of $u_v^2-u_w^2=(u_v-u_w)(u_v+u_w)$ are nonzero Gaussian integers over $D$, so each has modulus $\ge1/D$, and the larger has modulus $\ge|u_w|=1$. Thus $|\kappa||u_v^2-u_w^2|>1/(22D)$, which exceeds $4\cdot(25/6)\epsilon$ for $\epsilon=1/(400D)$, so the two reports (including the error in the reference) cannot meet. The program checks each rational inequality.

All enumerations are exact integer computations.

## Running

```sh
python3 experiments/quantum-geometry/ch30-s06-s10-notes/waist-gap-budget-21.py
```

Standard library only; under a second. Last line `PASS 5792 checks`.

First posted as a discussion comment on the book repository.
