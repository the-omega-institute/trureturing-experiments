# The shortest record that certifies the gate table, and the tail of the certification time

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: "the shortest record that can be certified has exactly $63$ frames, while the certification time $\tau$ of any reliable reader has $\mathbb E[\tau^2]=\infty$ for every input state."

## Setting

The instrument reports the name of each actual gate. The $64$ names correspond to the arithmetic gates $0,\dots,63$ by a fixed unknown bijection. From frame $3$ on, it also reports a rational $\widehat R_t$ with $|\widehat R_t-R(q_t)|\le\delta=1/1024$. Here $q_0=1$, $q_t=64q_{t-1}+g_t$, $C=e^\gamma$, $D(n)=\sigma(n)/n$ and $R(n)=C\ln\ln n-D(n)$. A reader certifies the table at frame $\tau$ when, from the record up to $\tau$, exactly one bijection remains consistent.

## 1. Sixty-three frames are needed

If two names have not yet appeared, exchanging them changes no observed address and no observed scalar. So no reader can certify before $63$ distinct names have appeared, and every certifiable record has at least $63$ frames.

## 2. A record of exactly 63 frames

The arithmetic gates
$$\begin{gathered}17,13,32,0,60,48,18,36,6,30,28,8,24,12,40,44,42,10,26,16,35,56,46,20,34,54,45,4,14,50,52,62,\\55,22,2,63,38,25,27,57,15,39,9,51,21,3,58,5,33,23,1,31,59,19,43,29,11,7,47,37,41,49,53\end{gathered}$$
are $63$ distinct gates; gate $61$ never occurs. The reader sees only the anonymous names and the scalars.

- *Frame 3.* The address is $q_3=332640$ (digits $17,13,32$), with $R(q_3)<0.165218$. Every other integer of the layer $64^3\le n<2\cdot64^3$ has $R(n)>0.176390$. The gap exceeds $2\delta$, so one reading identifies the first three names at once.
- *Frames 4 to 63.* The parent $b=q_{t-1}$ is known, and the new name is one not seen before, so the candidates are $64b+h$ for the unused gates $h$. For each candidate, trial division by the primes up to $8192$ writes $n=dv$ with $d$ fully factored. Either $v$ is $1$ or a prime below $8192^2$, or every prime factor of $v$ exceeds $8192>2^{13}$, and then
$$D(d)\le D(n)\le D(d)\,(8192/8191)^{\lfloor\operatorname{bitlength}(v)/13\rfloor}.$$
At every frame the interval for the true child is more than $0.0153136>2\delta$ from the interval of every other unused gate. The least separation occurs at frame $42$.

So after frame $63$ exactly one table remains, whatever the admissible reading errors. With §1, the shortest certifiable record has exactly $63$ frames. $\square$

## 3. The certification time has an infinite second moment

Condition on the root octant and fix a Bloch vector $r$, $|r|\le1$, with $S=r_1+r_2+r_3$. A region $A$ of the octant has Born probability $\int_A(1+r\cdot x)\,d\Omega\big/\int_{\text{oct}}(1+r\cdot x)\,d\Omega$, and the denominator is $\pi/2+\pi S/4$.

A corner child keeps one vertex: in arithmetic labels the corner-$0$ child of the cell with columns $(a,b,c)$ has columns $(a,a+b,a+c)$. After $n$ such steps from the root, the columns are $e_1$, $ne_1+e_2$ and $ne_1+e_3$, and the cell on the plane $x+y+z=1$ has area $1/(n+1)^2$ relative to the root triangle. The same holds at $e_2$ and $e_3$. At a vertex $e_i$, the map from the plane to the sphere multiplies area by $\cos(\text{angle})/|x|^2=1/\sqrt3$, and the root triangle has area $\sqrt3/2$. So the solid angle of a cell shrinking to $e_i$ is asymptotically $\frac12$ times its normalized area.

Take $n=3T$ substeps, that is $T$ frames. In each of the three corner cylinders every substep keeps the same vertex, so every frame has the same blueprint gate. The arithmetic gate of a frame is fixed by its blueprint gate and the vertex offset at its start, which takes three values. So at most three names appear in the first $T$ frames, and $\tau>T$. The three cylinders are disjoint. Their Born weights are asymptotically $(1+r_i)/(2(3T+1)^2)$ over the denominator, so
$$\liminf_{T\to\infty}T^2\Pr(\tau>T\mid\text{root octant})\ge\frac{2(3+S)}{9\pi(2+S)}>0 .$$
This holds even if one vertex has weight $1+r_i=0$, since $3+S>0$. By the tail formula $\mathbb E[\tau^2]=\sum_{T\ge1}(2T-1)\Pr(\tau\ge T)=\infty$. The bound holds for every reader that never certifies a wrong table, and for every input state. $\square$

## What the program checks

`shortest-calibration-record.py` (python-flint 0.9.0, about a second) checks:

- the $63$ distinct gates and the missing gate $61$;
- frame $3$: the address $332640$, the sieve of $\sigma$ over the whole layer with $R(n)>0.176390$ for every other integer, the four lowest rivals with $200$-bit balls, and $R(332640)<0.165218$;
- frames $4$ to $63$: the interval separations, all above $2/1024$, with least value above $0.0153136$ at frame $42$;
- the corner cylinders: the normalized area $1/(n+1)^2$ in exact arithmetic for $n<40$, the solid-angle ratio $1/2$ at a vertex, the root solid angle $\pi/2$, and the positivity of the constant for $|S|\le\sqrt3$.

It prints `PASS 11 checks`.
