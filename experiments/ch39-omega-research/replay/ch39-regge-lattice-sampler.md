# Full-lattice sampling of the Regge shape moments

Use all 3840 squared edge lengths of the periodic four-dimensional lattice of side four. Sampling the density proportional to $e^{-V(q)}$ on its fat Euclidean cone gives the physical angular law of the cutoff $V\le1$. The volume is independent of shape and is gamma distributed with shape $3840/2=1920$ and rate one. The measured observable is $T=S_R/\sqrt V$ including all ten weighted hinge contributions in each of the 6144 four-simplices. [Physical measure and local action](ch39-regge-local-moment-integral.md)

Partition the edges into the 15 nonempty subsets of coordinate directions traversed by a forward edge. An ordered four-simplex contains at most one edge from any fixed subset, because a given set of axes can occur as a consecutive segment of its step permutation at most once. Conditional on the other edges, the volume terms and fatness indicators therefore factor over all 256 updates in one subset. At a current squared length $q_e$ propose $q'_e=q_e e^\delta$ with $\delta$ uniform on $[-0.2,0.2]$. Reject if any incident simplex violates fatness. Otherwise accept with probability $\min(1,\exp(\delta-\Delta V_e))$, where $\Delta V_e$ is the summed volume change of its incident simplices. The proposal density is proportional to $1/q'_e$ on its multiplicative interval, which gives the factor $e^\delta$ in detailed balance with respect to squared-length Lebesgue measure. To check positive definiteness while varying one edge, take the origin outside that edge. The Schur complement of the fixed opposite triangle block has fixed positive diagonal elements. A positive new determinant then suffices for positive definiteness. The replay also recomputes Cholesky factors at every recorded sweep.

One sweep visits all groups in random order and draws a fresh independent radial volume $G$ from the gamma law. Rescaling all squared lengths by $\sqrt{G/V}$ sets the volume to $G$ and preserves the shape. These operations preserve the desired probability measure in exact arithmetic. The implementation evaluates the determinants, angles and Metropolis ratios in floating point. The three starting profiles reproduce the published interval bounds on $T$, and the full volume is checked against the drawn $G$ at every recording. [Starting profiles and interval baselines](ch39-regge-shape-support.py)

Each of four chains ran for 2048 sweeps. The first 1024 were discarded and every eighth subsequent sweep was retained. The table gives the arithmetic means of the 128 retained values in each chain.

| Start | PCG64 seed | Initial $T$ | Mean of $T$ | Mean of $T^3$ |
| --- | ---: | ---: | ---: | ---: |
| Positive | 9371 | 2.231 (rounded) | −29.4282 | −25529.4 |
| Positive | 17239 | 2.231 (rounded) | −29.4544 | −25590.8 |
| Negative | 30469 | −153.825 (rounded) | −29.4935 | −25700.9 |
| Equilateral | 56101 | −20.280 (rounded) | −29.3735 | −25386.2 |

All 512 retained scores lie between $-31.56$ and $-27.30$. The pooled means are $-29.4374$ and $-25551.8$. Dividing the four chains into halves gives conventional variance-based split diagnostics of $1.0040$ and $1.0041$, respectively. Within a chain the largest absolute change of the half means is $0.239$ for $T$ (rounded up). The retained mean acceptance fractions lie between $0.7605$ and $0.7615$. The observations share Markov histories. These diagnostics leave the systematic error from finite mixing unbounded.

A rigorous sign test can use just one event. Write $p=\Pr(T\le-27)$ in the true physical law. The global bound $T<98$ gives $\mathbb E[T^k]\le-27^k p+98^k(1-p)$ for $k=1,3$. Thus $p>98/125$ suffices for a negative first moment and $p>98^3/(98^3+27^3)$, approximately $0.979516$, suffices for a negative third moment. The measurements do not establish either probability bound. [Global upper bound](ch39-regge-global-upper.md)

Run the sampler with NumPy 2.5.5, a profile and a seed from the table. The default run uses width 0.2, 2048 sweeps and records every eight. The combined data include the initial states and the discarded sweeps. [Sampler](ch39-regge-lattice-sampler.py) · [Measurements](ch39-regge-lattice-samples.csv) · [Summary calculation](ch39-regge-lattice-summary.py)
