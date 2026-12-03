# How far can extra zero ordinates improve fractional clock tolerance?

Choose any finite set of positive zeta ordinates and give the distinct indices fixed positive weights of total mass one. At node $i$ the six clocks read $(1+s_i)\gamma_i$, with an arbitrary independently chosen $|s_i|\le r$. Use zero offsets, both harmonics and positive cosine ties. Require the orthogonal-triple probability to agree with the Haar-phase value for every real starting ray and every allowed error vector. [Six-prime gate and class masses](zero-clock-orthogonal-support.md)

The feasible radii are exactly $0\le r<r_\infty$, where
$$
r_\infty=1-\frac{4461\pi}{4\gamma_{1036}\log11}
=0.00007201492746583029\ldots .
$$
Thus the all-index limit is about 72.015 parts per million. A single 33-node positive-weight rule, or a single 128-node equal-weight rule, suffices for every smaller radius. These rules may be selected from the first 1,325 positive ordinates. Every shorter prefix has strictly smaller supremum. [The 384-zero calibration](zero-clock-calibration.md)

For the uniform upper bound, the sign of the doubled $\log13$ cosine changes every $\pi/(2\log13)$ units of height. A node is at most $\pi/(4\log13)$ from such a cut. At positive heights no two cuts coincide. For unequal primes this follows from unique factorization, since coincidence would make the ratio of their logarithms rational. For a single prime, the fundamental and doubled harmonic have, in the common unit $\pi/(4\log p)$, respectively twice an odd numerator and an odd numerator. Flipping any one of the twelve bits of an active address sends it to an inactive address, as the integer enumeration verifies for all 12,288 flips. The nearest sign cut therefore determines the symmetric stability margin of each active node. Even if its tie retains the class, crossing that cut makes it inactive. Any ordinate exceeding $\pi/(4r_\infty\log13)<4251.955$ has fractional stability strictly below $r_\infty$.

It remains to inspect a finite interval. For frequency $k\log p$, set $P=\pi/(k\log p)$ and $n=\lfloor\gamma_i/P\rfloor$. The nearest positive cut is $(n+1/2)P$. The replay encloses the twelve signed distances and their order through index 3,800, whose ordinate exceeds 4,314. Only index 1,036 in the class $(-1,-1,-1,1,-1,-1)$ reaches the critical margin. Its nominal address 1518 changes to inactive address 494 at the lower boundary $4461\pi/(4\log11)$. Its doubled $\log11$ bit is nominally negative, so the positive tie already changes the class. The integer ray $[1,-3,2,-2]$ detects just this class and requires mass $1/128$. At radius $r_\infty$, move each selected representative of that class to a failing reading and hold every other node at its nominal height. All its mass can then be lost. This argument uses the independent errors explicitly.

For every other active class the replay supplies a representative with strictly larger margin. Their first eligible indices, together with 1,036, have maximum 1,325. For a shorter prefix at least one class contains only finitely many representatives of strictly smaller margin, or is absent. Its isolating ray forces a smaller supremum whenever an exact nominal rule exists. Among the audited indices 278 inactive nodes have *all twelve signs* stable with strict margin, and 96 of them occur by index 166. Give each of the 32 active representatives weight $1/128$, with either one inactive representative of weight $3/4$ or 96 distinct inactive representatives of weight $1/128$. These fixed choices attain every subcritical radius. [Interval and integer certificate](unrestricted-zero-rate.py)

The [strict OmegaMath proof](OmegaActiveGateFlip.lean) builds each sign gate from the integer Hamilton quaternion with scalar coordinate one and imaginary coordinates $\pm1$. If the sign triples of its two beats have Hamming distance $d$, the scalar numerator of their ordered product is $2d-2$. The second root proves that flipping any of the three axes on any of the four bilateral beats sends an active address to an inactive one. The three witness roots use the exact integer cube-pair incidence equation $\langle \bar x Sx,T\rangle+\langle x,x\rangle=0$, where $S,T$ are pure sign quaternions. For each of $[1,0,2,2]$, $[1,2,2,-3]$ and $[1,-3,2,-2]$, the equation holds precisely on its stated class up to simultaneous sign. These are the classes of index 96, indices 328 and 359, and index 1,036 in the respective calibration arguments. The [replay](ReplayActiveGateFlip.lean) checks all five roots and 146 declarations in a fresh kernel with zero axioms. For Lean 4.35.0 select the strict and hosted libraries of [trureturing](https://github.com/the-omega-institute/trureturing/tree/3c2b40898227cb21e1bb59aaa3060dec83c488d8), set `PROOF_DIR` to this directory, and run:

```sh
result_dir=$(mktemp -d)
strict_lib="$TRURETURING_DIR/.lake/build/omega-strict/lib/lean"
hosted_lib="$TRURETURING_DIR/.lake/build/lib/lean"
LEAN_PATH="$strict_lib" lean -R "$PROOF_DIR" -o "$result_dir/OmegaActiveGateFlip.olean" "$PROOF_DIR/OmegaActiveGateFlip.lean"
LEAN_PATH="$hosted_lib" lean --run "$PROOF_DIR/ReplayActiveGateFlip.lean" "$result_dir:$strict_lib"
```
