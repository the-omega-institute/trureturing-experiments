# Conditional signed interference on the S63 lift

This exact classical replay uses one addressed operator $a$ throughout a run. The hypotheses are a fixed old point $G_y$, for $y\in S^3$, and the specified witness $A$. The replay instantiates the old point $G_{e_0}=I_{64}$. Use one compatible registration for the candidate, references, phase and sign instrument. The calculation models the extra access supplied by the dimension-64 operator lift and its preparation. The underlying sphere comparison specifies the scalar readings. [Book #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453) · [Public S63 scope](https://github.com/the-omega-institute/trureturing-books/issues/9405#issuecomment-7702530311)

## Candidate and scores

Write $G_x=I_{32}\oplus L_x^{\oplus 8}$, with $L_x$ left multiplication by the unit quaternion $x$ in the basis $1,i,j,k$. The common rank-32 projector is $Q=(G_x+G_{-x})/2$. In a basis grouped by these two sectors, $A=\operatorname{diag}(+1^{\times24},-1^{\times8})\oplus\operatorname{diag}(-1,+1,+1,+1)^{\oplus8}$. Every $G_y$ acts as identity on $Q$.

For the registered unitary $U$, the sign $Z\in\{+1,-1\}$ uses the effect $E_z(U)=(I+zU)^*(I+zU)/4$. Its mean on $\rho$ is $\Re\operatorname{Tr}(\rho U)$. A direct trial uses $U=a$ with ideal input $Q/32$ and records $Z$ and $X=\mathbf 1_{Z=-1}$. A whole flagged trial starts at $I/64$, flags the sectors $Q,I-Q$ by $T=+1,-1$, and uses $U=G_x^*a$. It records $T,Z,TZ$ and $X=\mathbf 1_{(T,Z)=(+1,-1)}$. The JSON lists the classical score values for every outcome and their exact model weights.

On $Q$ the sign means of $G_y,A$ are $1,1/2$. On $I-Q$ the means of the relative operators are $x\cdot y,x_0/2$. The first follows from the diagonal of $L_x^*L_y=L_{\bar x y}$. The second follows by summing the four diagonal entries of $L_x^*\operatorname{diag}(-1,1,1,1)$. With the ideal conditional preparations the whole flagged laws in order $++,+-,-+,--$ are

| Candidate | Pair probabilities |
| --- | --- |
| $G_y$ | $1/2,\ 0,\ (1+x\cdot y)/4,\ (1-x\cdot y)/4$ |
| $A$ | $3/8,\ 1/8,\ (2+x_0)/8,\ (2-x_0)/8$ |

The real antipodal readings are $\mathbb E[Z]$ and $\mathbb E[TZ]$ under these laws. In the two-trial flagged replay, the first reference is $e_0=(1,0,0,0)$. The selector uses $(1,2,2,0)/3$ for the second trial after $Z_1=+1$ and $e_0$ after $Z_1=-1$. The lower-sector sign law can change while the whole flagged hit rate stays fixed.

## What must hold after selection

Let $H_i$ contain the prior record and all information available to select or score trial $i$ before its outcome, including any revealed preview, available choice randomization, chosen mode and reference, and inclusion decision. In a whole flagged trial the current flag is part of the outcome. When counting only signs after a positive flag, the flag belongs to $H_i$ and the ideal conditional hit rate for $A$ is $1/4$. On reached, included histories the ideal binary contract is $\Pr(X_i=1\mid H_i)=0$ for each old point and $1/4$ direct or $1/8$ whole flagged for $A$. For a trusted effect this probability is its Born mass on the input conditional on $H_i$. A predictable inclusion indicator $I_i$ gives conditional drift $I_i(\Pr(X_i=1\mid H_i)-p_i)$ for a centered score $I_i(X_i-p_i)$.

For $n$ guaranteed counted trials of either fixed mode, the first-hit rule has size zero and misses $A$ with probability $(3/4)^n$ direct or $(7/8)^n$ whole flagged. The product follows by conditioning at each surviving step. The first deadlines at or below $1/20$ are 11 and 23, respectively. These are unconditional errors for the guaranteed counted record. A quota with outcome-dependent shortfall needs separate treatment if the error is conditioned on completion. For example, stop on the first hit or after two whole trials. Completing a quota of two positive flags requires a first pair $(+,+)$ followed by a second positive flag. Under $A$ this has probability $3/16$, and the joint probability of a miss and completion is $9/64$. The miss conditional on completion is therefore $3/4$. Two guaranteed positive-flag sign trials have miss probability $9/16$.

## Marginal calibration countermodels

For $A$, let $\rho_+,\rho_-$ be the uniform states on its positive and negative eigenspaces inside $Q$. Draw one $B$ with $\Pr(B=1)=1/4$ per run and reuse the corresponding preparation, $\rho_-$ for $B=1$ and $\rho_+$ for $B=0$. Each direct trial has reduced input $(3/4)\rho_++(1/4)\rho_-=Q/32$ and marginal hit rate $1/4$. Within a run each $Z=1-2B$ and $X=B$, giving miss $3/4$ for every $n\ge1$. After one positive sign the next hit probability is zero. With fresh fair flags independent of $B$, use that shared sign on $T=+1$ and the nominal lower-sector law on $T=-1$. At a fixed reference every trial has the ideal pair marginal, and the miss is $3/4+(1/4)2^{-n}$. Conditional on a first-trial miss, the second whole-trial hit probability is $1/14$.

For a separate one-trial selection countermodel, draw independent fair bits $C,V$ and expose only $C$ before selecting one of two prospective direct preparations. Their hit bits are $X_0=CV$ and $X_1=(1-C)V$, realized by the corresponding witness eigenspace preparations with the same fixed $A$. Each slot has marginal hit rate $1/4$ and reduced input $Q/32$. Choose slot $C$ before observing the sign. The observed $Z=+1$ and $X=0$ on all four atoms, so the selected centered drift is $-1/4$ and the one-trial quota always completes. The prospective hits and hidden bit in the JSON are enumeration inputs. Only $C$, the selected slot and its result enter the observed record.

A hit excludes every old point within the model. Candidate identification is restricted to the stated hypotheses. In the complexified lift the scalar phase $(1+i\sqrt3)I/2$ gives the same signed laws as $A$ under the ideal uniform sector preparations. Matching adaptive records with that control requires matching full conditional observed laws, including any extra information the selector can use. Binary hit calibration constrains only the hit mass. The public #8493 procedure uses its own $C,D$ projectors on a three-cell carrier and scores coverage of the three $D$ labels $0,\pm\sqrt3$. Its coverage probabilities apply to that instrument. [Paired C/D coverage](https://github.com/the-omega-institute/trureturing-books/issues/8493#issuecomment-7700280752) · [Randomized C/D comparisons](https://github.com/the-omega-institute/trureturing-books/issues/8493#issuecomment-7701111292)

## Replay

Run in Bash with Python 3.8 or newer and cmp. From a standalone copy of the package, start inside its directory and omit the cd line. The script uses the Python standard library. Success gives byte-identical stdout, empty stderr and exit zero. The output is an exact finite enumeration with no random seed or hardware data.

~~~bash
cd experiments/quantum-geometry/s63-signed-interference
set -o pipefail
python3 -IBS check.py | cmp - exact.json
~~~
