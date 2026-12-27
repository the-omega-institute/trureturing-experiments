# Rerooted frames of the octant address

Supports Section 30.10 of *Geometric Intuition for Quantum Computing* (page "Octant Berry path integral and attention theta gravity"), the certified values attached to the repeated central address 333: the two-frame matching sizes $3901$, $3721$, $4081$; $N_1=22$, $N_2=1366=2\cdot683$ and the replay through frame $25$; the precision $b=6k-1$; and the common scale $D_H$ with bit lengths $604$ and $57{,}337$ at $H=10,100$.

Program: [`octant-center-frames.py`](octant-center-frames.py).

## 1. Reversible two-frame addresses

Each frame has $64$ letters. The three-axis rotation $C_3$ cycles three letters per orbit. On the sphere side there is one fixed letter and $21$ free orbits; on the Chair44 side four fixed letters and $20$ free orbits. A partial bijection that commutes with the rotation maps fixed letters to fixed letters and free orbits to free orbits. Requiring also prefix preservation, with one rotation shared by all frames, at most $20$ free orbit pairs and one fixed pair occur at the first level; each free pair carries full subtrees of depth $k-1$ and the fixed pair repeats the problem, so $M_k=60\cdot64^{k-1}+M_{k-1}$, $M_0=1$, i.e. $M_k=(20\cdot64^k+1)/21$, and $M_2=3901$. With an independent rotation per frame the bound is $61^k$, $61^2=3721$. Testing only the endpoint with a shared rotation, the depth-$k$ words have $1$ and $4^k$ fixed words and the rest lie in free orbits, so the maximum is $64^k-4^k+1$, $4081$ at $k=2$. The program enumerates both alphabets, builds explicit matchings of these sizes and checks prefix preservation and equivariance, and counts the fixed two-frame words ($1$ and $16$).

## 2. The central branch

Starting from the three basis rays, one central step replaces the columns $a,b,c$ by $b+c,c+a,a+b$, i.e. multiplies by $C=J-I$ ($J$ the all-ones matrix); a frame of address 333 is three steps. Since $C$ is symmetric and $C^2=J^2-2J+I=I+J$ (using $J^2=3J$), after $k$ frames the column matrix is $B=C^{3k}$ and
$$B^TB=C^{6k}=(I+J)^{3k}=I+\frac{4^{3k}-1}{3}J,$$
because $J^m=3^{m-1}J$. So every column has squared norm $N_k=(64^k+2)/3$, distinct columns have inner product $N_k-1$, and $\det B=(\det C)^{3k}=2^{3k}=8^k$. The program replays the integer columns through frame $25$ and checks these values, $N_1=22$, $N_2=1366=2\cdot683$, and that the reduced denominator of $((N_k-1)/N_k)^2$ is $N_k^2$.

## 3. Adjacent frames

Put $t=64^k$, $x=1/N_k=3/(t+2)$, $y=1/N_{k+1}=3/(64t+2)$ and $D_k=(1-y)^2-(1-x)^2=(x-y)(2-x-y)$. Then
$$tD_k=\frac{189t^2}{(t+2)(64t+2)}(2-x-y).$$
For $t\ge64$ the first factor lies in $(189/66.1,189/64)\subset(2.85,2.96)$ and the second in $(1.95,2)$, so $5.5<64^kD_k<6$, in particular $4<64^kD_k<8$. Two measurements with error at most $2^{-b}$ separate the candidates exactly when $2^{1-b}<D_k$. For $b=6k-1$, $2^{1-b}=4\cdot64^{-k}<D_k$; for $b=6k-2$, $2^{1-b}=8\cdot64^{-k}>D_k$. So $b=6k-1$ is the least precision. The program checks $4<64^kD_k<6$ and the least precision $6k-1$ exactly for $k=1,\dots,100$.

## 4. Common integer scale

$D_H=\operatorname{lcm}_{1\le k\le H}(N_k)^2$. Since $3N_k=2(2^{6k-1}+1)$ and $2^{m}+1=\prod_{d\mid 2m,\ d\nmid m}\Phi_d(2)$, the least common multiple is a product of cyclotomic values; the program checks that the direct integer lcm equals the cyclotomic product for every $H\le100$, that the bit lengths at $H=10,100$ are $604$ and $57337$, and that at $H=100$ the binary logarithm is within $H\log(2H)$ of $1404H^2/(25\pi^2)$ (a numerical consistency check of the leading term, not a proof of the asymptotic).

All checks except the last comparison are exact integer computations.

## Running

```sh
python3 experiments/quantum-geometry/ch30-s06-s10-notes/octant-center-frames.py
```

Standard library only; under a second. Last line `PASS 20055 checks`.

First posted as a discussion comment on the book repository.
