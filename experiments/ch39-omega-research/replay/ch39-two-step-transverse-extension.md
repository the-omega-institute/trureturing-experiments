# Completing the ten circle readings to a full fourth-order jet

Consider the [ten center circles](ch39-two-step-directional-curves.md) on the product-one torus. Suppose the raw scalar $b=-B$ and each of the four components of the kinetic vector $Y$ are known along all ten circles. Their frequencies there are integers of absolute value at most six, so thirteen equally spaced samples per circle recover these data by Fourier inversion. Fix the common scale of the raw fields. A local completion consists of real two-step symbols having exactly the given readings, the prescribed light and heavy center values, an invertible common oriented light velocity for $Y_s/b_s$, and equal full Taylor jets of this ratio through degree four. The torus gap and absence of additional overlap zeros can be checked on any resulting global symbol.

## Which terms are invisible?

There are 61 word frequencies $f=u+v$ with $u,v\in\{0,\pm e_1,\ldots,\pm e_5\}$. No two different frequencies in this list differ by a nonzero multiple of the all-ones vector, since their difference has word length at most four. On the circle with direction $w$, all terms with $f\cdot w=n$ contribute to a common frequency. The 130 by 61 zero-one matrix of these sums has rank 55. In center charges $-2,-1,0,1,2$ the ranks are respectively $15,5,15,5,15$. Directions belonging to the same permutation orbit have labeled sites throughout. [Exact restriction matrix and cubic rank](ch39-two-step-transverse-extension.py)

The six missing real coefficients are precisely the divergence-free sine currents on the complete graph of the five coordinates. Each is a linear combination of the six oriented triangles through vertex 1,
$$
 \sin(\theta_1-\theta_i)+\sin(\theta_i-\theta_j)+\sin(\theta_j-\theta_1),
 \qquad 2\le i<j\le5 .
$$
On a two-level direction each triangle either has three zero differences or two opposite differences and one zero. The six functions are independent because each triangle owns its edge $(i,j)$ away from vertex 1. They span the restriction kernel by rank. Their constant and linear terms vanish, and they are odd and invariant under the center shift. Write $\mathcal H$ for their space of homogeneous cubic Taylor terms. The map from currents to these cubics is injective. Each cubic is translation invariant, so its values on the zero-sum space determine its polynomial on all five coordinates. The coefficient of $k_i^2k_j$ with $i,j\ne1$ reads the corresponding edge weight. There is no quartic term.

## Linear extension test at unequal masses

First solve the Fourier restriction system over the reals. If consistent, choose one representative $(b,Y)$ of the data. Through degree four every other extension adds a common $h\in\mathcal H$ to all the scalar expansions and a common $T\in\mathcal H^4$ to the kinetic expansions. Center values, gradients and quadratic terms are already determined. Check the light and heavy signs, all kinetic center zeros, and the common nonsingular oriented velocity $V$ defined by $dY_s=m_s V$, $m_s=b_s(0)>0$, for the three lights. Set $R_s=b_0Y_s-b_sY_0$ for $s=\pm1$ and require the terms through degree two to vanish.

Suppose some outer mass differs from $m_0$. The cubic equation is
$$
 [R_s]_3+(m_0-m_s)T=0.
$$
The differing pair determines $T$. Check its membership in $\mathcal H^4$ and both outer equations. The quartic equation is
$$
 [R_s]_4+(db_0-db_s)T+(m_s-m_0)h\,Vk=0 ,
$$
where the differentials are evaluated at $k$. On a differing pair the map $h\mapsto h\,Vk$ is injective, so this linear system determines at most one $h\in\mathcal H$. Check both outer equations again. These checks are necessary and sufficient for local completion: they are exactly the coefficients of $(b_0+h)(Y_s+T)-(b_s+h)(Y_0+T)$ through order four. Inverting the current-to-cubic isomorphism gives the unique raw symbols. Thus at unequal masses even in the exceptional gradient locus there is at most one completion of the measured circle data, with no remaining transverse parameter search for those data. Existence for some choice of circle data and the full-torus requirements remain open.

If the three masses agree and the normalized velocities match, the quartic coefficient multiplying $h$ vanishes. Adding any invisible scalar current to an equal-mass local solution preserves all ten readings and the full jet match through degree four. This conditional ambiguity shows exactly where the unequal-mass uniqueness argument uses the masses.
