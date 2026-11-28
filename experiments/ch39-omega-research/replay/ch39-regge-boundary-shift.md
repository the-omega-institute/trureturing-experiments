# The physical Regge integral near the fatness boundary

Consider the squared-edge Lebesgue law on $D=C\cap\{V\le1\}$ of the $4^4$ periodic Freudenthal lattice, $n=3840$ edges, simplex fatness $\det G_\sigma/Q_\sigma^4\ge1/16$. Normalize the maximum squared edge to one. Except for measure-zero ties, fix its index $j$ and that of the minimum $i$. Write the shape as $\mathbf1-ru$ with $u_i=1,u_j=0$ and every other $u_e\in(0,1)$. The admissible interval is $0\le r\le r_*(u)$. Indeed the unit shape is strictly admissible and $(\det G_\sigma)^{1/4}-Q_\sigma/2$ is concave on the positive semidefinite cone. Nonnegative squared lengths give $r_*\le1$. A simplex with a degenerate admissible endpoint must have all its edges zero; across shared tetrahedra this propagates to the entire connected triangulation, contrary to the normalized maximum. Thus the endpoint $b=\mathbf1-r_*u$ is a fatness-boundary shape with positive volume.

Set $s=r_*/r-1$. The normalized shape is $(b+s\mathbf1)/(1+s)$. Integrating the original maximum edge scale to the volume cutoff gives $V(\mathbf1-ru)^{-n/2}/n$; the shape-coordinate Jacobian is $r^{n-2}dr\,du$. By homogeneity $V(cq)=c^2V(q)$. The unnormalized measure on the chart, with $s$ increasing inwards from the boundary, is therefore
$$
 \frac{r_*^{n-1}}{n}\,V(b+s\mathbf1)^{-n/2}\,ds\,du.
$$
This includes the weight of the boundary directions; equal weights in $u$ would give a different shape law.

Write $w_b(s)=V(b+s\mathbf1)^{-n/2}$. In any simplex choose one vertex as origin. A unit increment of every squared edge adds $H=(I+\mathbf1\mathbf1^{\mathsf T})/2$ to its Gram matrix. The four eigenvalues of $H^{-1/2}G_\sigma H^{-1/2}$ are positive with sum $\operatorname{tr}(H^{-1}G_\sigma)=\tfrac25\sum_{e\subset\sigma}q_e\le4(1+s)$. The sum of their reciprocals is at least $4/(1+s)$, so $d\log V_\sigma/ds=\tfrac12\operatorname{tr}(G_\sigma^{-1}H)\ge2/(1+s)$. Volume weighting gives the same lower bound for $d\log V/ds$. Integrating it from $t$ to $a+(1+a)t$ and changing variables yields, for every $a\ge0$ and each boundary direction,
$$
 \frac{\int_a^\infty w_b(s)\,ds}{\int_0^\infty w_b(s)\,ds}\le(1+a)^{1-n}.
$$

At $a=1/64$ the omitted physical fraction is below $1.5\times10^{-26}$. For $T=S_R/\sqrt V$ the pinned global upper bound is $T<97.98$. For the lower bound, each simplex has five hinges of each valence four and six. Their local deficits $2\pi/n_h-\theta$ are bounded below by $-\pi/2$ and $-2\pi/3$, respectively. Each triangle area is at most $\sqrt3 Q_\sigma/4$ and $Q_\sigma\le\sqrt{96V_\sigma}$. Summation with $\sum_\sigma\sqrt{V_\sigma}\le\sqrt{6144V}$ gives $T>-6100$. For any bounded reading, renormalizing the retained region changes its mean by at most its range times the omitted probability. The absolute errors for the first and third moments are below $9\times10^{-23}$ and $3.3\times10^{-15}$. [Global upper bound](ch39-regge-global-upper.md) · [Exact constants and Gram identities](ch39-regge-boundary-shift.py)

The retained radial numerator can also be evaluated from boundary data. Put $K_b(s)=\int_s^a w_b(t)\,dt$ and evaluate all geometric quantities at $b+s\mathbf1$. Integration by parts gives
$$
 \int_0^a w_b T^k\,ds
 =K_b(0)T(b)^k+k\int_0^aK_b T^{k-1}
 \left[\frac{1}{\sqrt V}\sum_h\delta_h\frac{\sum_{e\subset h}q_e}{16A_h}
       -T\,\frac{d\log\sqrt V}{ds}\right]ds .
$$
Here $\delta_h$ is the full hinge deficit. The Schläfli identity removes the dihedral derivatives and differentiating Heron's formula gives $A'_h=\sum_{e\subset h}q_e/(16A_h)$. The signed integral over boundary directions, and hence the signs of the first and third moments, remain open.
