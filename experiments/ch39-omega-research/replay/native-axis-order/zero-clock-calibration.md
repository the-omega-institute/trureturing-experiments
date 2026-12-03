# How accurately must a shared clock rate be calibrated?

In the six-prime experiment select a set of the first 384 positive zeta zeros and fix a positive mass on each selected index, with total mass one. Read the signs of both harmonics at each node, with a zero cosine counted positive. Require the resulting weighted probability of three consecutive mutually orthogonal rays to equal its Haar-phase value for every real starting ray throughout the allowed range of clock settings. The six primes are $2,3,5,7,11,13$, with zero initial phases. [Gate and incidence model](zero-clock-orthogonal-support.md)

For a common fractional rate error $s$, the clock at index $i$ reads $(1+s)\gamma_i$. The largest symmetric closed interval $|s|\le s_*$ attainable by any fixed sampling design has endpoint
$$
s_* = 1-\frac{407\pi}{2\gamma_{328}\log 3}
     = 0.000030586577482660808065\ldots .
$$
This gives about 30.59 parts per million in this spectral calibration model. Exactly the same radius works if each index has its own arbitrary $s_i$ in that interval. Both a 33-node positive-weight rule and a 128-node equal-weight rule attain it. For comparison, if the whole clock instead has a common additive offset $t$, so each reading is $\gamma_i+t$, its optimal closed radius is $749\pi/(4\log13)-\gamma_{96}$. The latter has units of spectral height. [Independent additive errors](zero-clock-height-tolerance.md)

To see why a shared error can already force the fractional bound, use the class $(-1,1,1,-1,1,-1)$ of vertex pairs up to simultaneous sign. Its isolating starting ray $[1,2,2,-3]$ requires this class to carry mass $1/128$ throughout. Only the indices 328 and 359 represent it at the unperturbed clock. As the rate increases, the fundamental $\log 11$ cosine of index 359 vanishes at the positive error $953\pi/(2\gamma_{359}\log 11)-1 = 0.0000234193593918018\ldots$. As the rate decreases, the fundamental $\log 3$ cosine of index 328 vanishes at $-s_*$. Each cut changes that one node from the target class to the inactive class on the outer side. At each cut every other cosine, including every other node's twelve readings, is bounded away from zero by the finite interval calculation. Thus each cut can be compared from its two sides while the full remaining configuration stays fixed. For any proposed radius larger than $s_*$, constancy across the first cut forces the weight of 359 to vanish, and constancy across the second forces the same for 328. Their weights could then supply none of the required nominal mass.

For attainability choose index 328. Its target cosine receives the positive sign at the tie and is positive immediately to its right since the cut index 203 is odd. The next class change on its other side is strictly farther away in fractional coordinates. Every other active class has a representative with larger two-sided fractional margin. The 276 strictly safe inactive nodes furnish the remaining $3/4$ of total mass. Give one representative of each of the 32 active classes mass $1/128$, then give this remaining mass either to one inactive node or equally to 96 distinct inactive nodes. This construction permits independent errors at every node. The nominal incidence lower bounds require at least 33 and 128 nodes respectively. [Support lower bounds](zero-clock-orthogonal-support.md)

For the additive bound, index 96 alone carries its nominal class. At $t=749\pi/(4\log13)-\gamma_{96}$ just its doubled $\log13$ cosine changes sign. The program encloses every other one of the 4,608 cosines away from zero at this common offset. The tie retains the class and the outer side is inactive. A two-sided comparison within any larger symmetric interval would force this indispensable node's mass to zero. The independent-error designs attain the closed endpoint also for shared offsets. [Arb replay](zero-clock-calibration.py)

## Joint limits for offset and rate

Let an instrument read $(1+s)\gamma_i+t$, where $|t|\le A$ and $|s|\le B$. Write $d_{96}=749\pi/(4\log13)-\gamma_{96}$ and $d_{328}=\gamma_{328}-407\pi/(2\log3)$. The complete set of admissible nonnegative budgets $(A,B)$ is the closed polygon
$$
A+\gamma_{96}B\le d_{96},\qquad A+\gamma_{328}B\le d_{328}.
$$
It has the same boundary for a shared calibration and for independent choices $(t_i,s_i)$ at each node. A single choice of 33 weighted nodes, or of 128 equal-weight nodes, works on this entire polygon. Its two upper edges meet at
$$
B_0=\frac{d_{328}-d_{96}}{\gamma_{328}-\gamma_{96}}
    =0.00002353096303459409\ldots,\qquad
A_0=d_{96}-\gamma_{96}B_0=0.00410599067150465\ldots.
$$

For sufficiency the largest height displacement at node $i$ is $A+\gamma_iB$. This linear expression reaches its maximum at a vertex. The replay checks the two axial endpoints and the intersection of the upper edges. For each active class it checks that at least one fixed representative is strictly safe throughout the polygon, except for the classes represented by 96 and 328. It also finds 273 strictly safe inactive nodes. The two inequalities protect the limiting nodes up to and including their positive-sign ties. Choose the weights as above.

For necessity take a shared rectangular box with positive side lengths. When an inequality is strictly violated, the corresponding node's transition line $t+\gamma_i s=c$, with $c$ the signed distance from its nominal ordinate to the limiting cut, crosses the interior of the box. Pick a point of that segment at which no other bit changes. Other nodes have distinct slopes, and only finitely many of their cuts meet this bounded box. Other bits of the same node have distinct cuts at the chosen height by the interval ordering. Comparing the two sides forces that node to have weight zero on its isolating ray. For the first inequality this eliminates 96, the sole representative. For the second, the positive exit distance of node 359 is smaller than $d_{328}$ and $\gamma_{359}>\gamma_{328}$, so its transition line also crosses the interior. The same argument eliminates both 328 and 359. The first violation contradicts the nominal mass $w_{96}=1/128$. The second contradicts $w_{328}+w_{359}=1/128$. The pure-offset and pure-rate results above cover rectangles with a zero side length.
