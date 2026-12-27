# Orientation tolerance of the gate-62 threshold reversal

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the sentence that the two integer preparations with cell coordinates $\pm(1,-2,0)/3$ keep opposite biases under every rotation of the detector by less than $14.44^\circ$.

## Setting

The replay `../replay/robin-gate62-margin-switch.py` takes the 180 words of 79 blueprint frames in gates $0$ and $21$ that, followed by gate $62$, give an address $N$ divisible by $3^{13}7^7$. For each it certifies the least Robin margin of the ray, attained at $64N$. A detector clicks on a word when the direction measurement lands in the cell of that word and the least margin is below a threshold $\theta$. For $\theta=6$ it accepts 33 cells, for $\theta=31/5$ it accepts 35.

For a direction measurement the density of the outcome $v$ on the sphere is $(1+r\cdot v)/(4\pi)$ for Bloch vector $r$. So the click probability of a set $E$ of cells is $(\Omega_E+r\cdot m_\theta)/(4\pi)$, where $\Omega_E$ is the area and $m_\theta=\sum_{\text{accepted cells}}\int v\,d\Omega$ is the summed vector moment. For two preparations $\pm r$ the click probabilities differ by $r\cdot m_\theta/(2\pi)$. Put $u_\theta=m_\theta/\|m_\theta\|$.

## Lemma

Let $s$ be a unit vector with $s\cdot u_6<0<s\cdot u_{31/5}$. Then every rotation $\mathcal R$ by an angle less than

$$
\tau(s)=\min\bigl(\arcsin(-s\cdot u_6),\ \arcsin(s\cdot u_{31/5})\bigr)
$$

keeps $\mathcal Rs\cdot u_6<0<\mathcal Rs\cdot u_{31/5}$.

*Proof.* For a unit vector $u$, the set where $x\cdot u=0$ on the unit sphere is a great circle, and the spherical distance from $s$ to it is $\arcsin|s\cdot u|$. A rotation by angle $\phi$ moves $s$ by spherical distance at most $\phi$. So if $\phi<\arcsin|s\cdot u|$, the point $\mathcal Rs$ does not reach the great circle, and the sign of $\mathcal Rs\cdot u$ does not change. Apply this to $u_6$ and $u_{31/5}$. $\square$

For a single $s$ the bound is sharp: rotating $s$ toward the nearer great circle along the connecting arc reaches it at angle $\tau(s)$.

## Computation

The program `gate62-orientation-tolerance.py` reruns the enumeration and margin bounds of the replay with 1200-bit Arb balls. It sums the moments of the accepted cells and checks:

- the rounded unit moments are $u_6\approx(0.587024388,0.572451905,0.572451905)$ and $u_{31/5}\approx(0.999937693,0.007893357,0.007893357)$, at an angle in $(0.93225483149,0.93225483150)$;
- for $s=(1,-2,0)/\sqrt5$, the direction of the cell Bloch vectors $\pm(1,-2,0)/3$, the signs are opposite;
- $\tau(s)=0.2521548690\ldots$ radians, which is $14.4474\ldots^\circ$, so every rotation by less than $14.44^\circ$ keeps both signs.

The program takes the cell Bloch vectors $\pm(1,-2,0)/3$ of the two integer preparations as given; the book derives them from the prototile preparations of §39.11. The tolerance concerns signs only. The absolute differences of click probabilities are extremely small.

First posted as a discussion comment on the book repository.
