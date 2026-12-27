# Choosing an address from the pooled sweep: replay of the bridge worked example

Supports Section 30.6.3 of *Geometric Intuition for Quantum Computing*, the worked example on the weakened bridge arc: the identical pools of $128$ readings, the address choice by the sign of $F=64\overline{I^2}-9$, the marked reading moving from $5625/11554$ to $5929/11554$, and the inversion $H=57\tan((d-2\arctan(19/180))/4)=3/4$.

Program: [`adaptive-bridge-address.py`](adaptive-bridge-address.py).

## Model (as stated in the book)

Initial spins $(745+144i)/\sqrt{575761}$ and $(756+65i)/\sqrt{575761}$; both receive the same clock factor; the defect multiplies the second spin by $K(H)=(1-iH/57)/(1+iH/57)$. With the common phase chosen so that the closed second spin points along $75+77i$, the defective one ($H=3/4$) points along $77+75i$, and the first spin along $(180+19i)(75+77i)$. Each arm is swept over the $64$ addresses $q\mapsto Lq\bar R$, $L,R\in\{(1\pm i\pm j\pm k)/2\}$, recording $I=(\operatorname{Re}Lq\bar R)^2$.

## Derivation

1. **Same pool.** $\operatorname{Re}(Lq\bar R)$ is linear in $q=x+iy$, and the multiset of the $64$ coefficient pairs $(\operatorname{Re}(L\bar R),\operatorname{Re}(Li\bar R))$ is invariant under $(a,b)\mapsto(b,a)$ up to an overall sign of each pair, which the squared reading ignores (direct enumeration: $16$ zero pairs, $16$ pairs $\pm(2,2)$, $16$ pairs $\pm(2,-2)$, $8$ pairs $\pm(4,0)$, $8$ pairs $\pm(0,4)$; all over $4$). Swapping real and imaginary parts of the second spin ($75+77i\leftrightarrow77+75i$) therefore permutes its readings, and the first arm is common, so the two unlabelled pools coincide. The program builds all $64$ gates from Hamilton products and checks the pools are equal.
2. **Gain and address.** At unit gain $\overline I=1/4$ (the mean of $\operatorname{Re}(Lq\bar R)^2$ over the addresses), so $\hat g=4\overline Y$ recovers the gain. With $u=(1+i+j+k)/2$ the program evaluates $F$ and finds $F<0$, selecting $(u,u)$.
   In general, let the two spins be $e^{i\omega_1},e^{i\omega_2}$ (up to sign). By the count in step 1 the readings of a spin $e^{i\omega}$ are $0$ ($16$ times), $\cos^2\omega$ and $\sin^2\omega$ ($8$ times each) and $(1\pm\sin2\omega)/4$ ($16$ times each). Their squares sum to $8(\cos^4\omega+\sin^4\omega)+2(1+\sin^22\omega)=10-2\sin^22\omega$, so over the pool of both arms
   $$F=64\overline{I^2}-9=1-\sin^22\omega_1-\sin^22\omega_2=\tfrac12(\cos4\omega_1+\cos4\omega_2).$$
   If $F<0$, then $\sin^22\omega_1+\sin^22\omega_2>1$, so $|\sin2\omega_j|>1/\sqrt2$ on some arm, while the selected address $(u,u)$ reads $\cos2\omega$ from $I=(1+\cos2\omega)/2$. If $F\ge0$, then $\cos^22\omega_1+\cos^22\omega_2\ge1$, so $|\cos2\omega_j|\ge1/\sqrt2$ on some arm, while $(u,\bar u)$ reads $\sin2\omega$ from $I=(1+\sin2\omega)/4$. In both cases the coordinate that is not read has absolute value at least $1/\sqrt2$ on at least one arm.
3. **Marked readings.** At $(u,u)$ the second-arm reading is $5625/11554$ for the closed bridge and $5929/11554$ for $H=3/4$ ($11554=75^2+77^2$, $5625=75^2$, $5929=77^2$; at $(u,u)$ the reading is the squared real coordinate of the normalized spin); the first-arm reading is the same in both preparations.
4. **Inversion.** In the example $w=2I-1=\cos2\omega$ is read and $\sin2\omega$ is not. The relative spin of the two arms is $(180+19i)/181$ times $K(H)^{-1}$, so $d=2\arctan(19/180)+4\arctan(H/57)$; the program checks that the second-arm marks differ by $4\arctan(1/76)$ (the Cayley angle at $H=3/4$) and that $57\tan((d-2\arctan(19/180))/4)=3/4$. For $0\le H\le3$, $d\le2\arctan(19/180)+4\arctan(3/57)<3/7<\pi/4$. The arm of step 2 whose unread coordinate is at least $1/\sqrt2$ in absolute value has a doubled angle at distance at least $\pi/4$ from every zero of that coordinate, and the other doubled angle is less than $\pi/4$ away, so the unread coordinate has the same nonzero sign on both arms. Both doubled angles thus lie in one open half circle, on which $\arcsin$ of the read coordinate is the angle up to a common reflection and shift. Hence $d=|\arcsin w_1-\arcsin w_2|$, in either order of the arms.

The program checks the formula for $F$, the coordinate read at the selected address, the bound $1/\sqrt2$ and the common sign exactly on $840$ pairs of rational spins ($168$ directions at five defects), with both branches occurring.

The program also checks the bridge cochain identities on the seven-vertex simplex for five values of $\lambda$ ($12005$ coboundary checks) and runs a finite floating-point grid of the decoder with bounded errors, reporting the largest error; that grid is a numerical illustration only and is not used in the book.

Exact rational arithmetic is used for steps 1 to 3, the sign statement and the cochains; the arcsine and tangent identities of step 4 and the grid use floating point with tolerance $10^{-12}$.

## Running

```sh
python3 experiments/quantum-geometry/ch30-s06-s10-notes/adaptive-bridge-address.py
```

Standard library only; about four seconds. Last line `PASS 15352 checks`.

First posted as a discussion comment on the book repository.
