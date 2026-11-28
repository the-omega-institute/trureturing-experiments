# Multiplicity of fourteen common-input gauge calibrations

In the joint electroweak box $127.90\le e\le127.96$, $0.23125\le s\le0.23133$, write $a_n(e,s)$ for the low-energy strong coupling at the unique three-way crossing of spectrum $n$ in the [original scale rectangle](ch39-gauge-ew-box.md). At every common input at least seven predictions are distinct. The following inequalities hold in the indicated order for every $(e,s)$ in the box.

$$
a_{58214}<a_{12886}<a_{28325}<a_{19872}<a_{22027}<a_{95478}<a_{11934}.
$$

Across all fourteen spectra, any one strong input agrees with at most four predictions at the same electroweak input. The [moving-scale comparison](ch39-gauge-floating-scales.md) sharpens the multiplicity to one.

The fourteen calibrations have a common dependence on the electroweak inputs that is much larger than several of their separations. Subtract the same affine function on every spectrum,

$$
p(e,s)=-0.00661(e-127.930)+1.05(s-0.23129).
$$

On all fourteen spectra the interval replay bounds $|\partial_e(a_n-p)|<0.00011$ and $|\partial_s(a_n-p)|<0.02$. It propagates three variational columns along the same state. For the initial inverse strong coupling $v$, the normalized mixing variation $u=e\,ds$ at fixed $e$, and the variation in $e$ at fixed $s$, the initial gauge columns are $(0,0,1)$, $(-3/5,1,0)$ and $(3(1-s)/5,s,0)$, respectively. The Yukawa columns start at zero. On every possible crossing step, the [implicit equations](ch39-gauge-weak-mixing.md) give both derivatives of the fitted strong input. Adaptive subdivision accepts 80 spectrum/cell combinations, on each of which the terminal time of every possible crossing avoids the sharp thresholds, its implicit Jacobian is nonsingular and the derivative bounds hold. Consequently each prediction is differentiable in the interior, with one-sided derivatives at the outer edges, and the bounds cover the whole box.

At $(e_0,s_0)=(127.930,0.23129)$ enclose each fitted $a_n$ separately. Integrating the two derivative bounds along an axis-aligned path from the center places $a_n(e,s)-p(e,s)$ in that center interval enlarged by $0.03(0.00011)+0.00004(0.02)=0.0000041$ on both sides. The seven listed intervals are strictly ordered. The maximum number of the fourteen enlarged intervals containing a single real value is four, as can be checked at their lower endpoints. A common strong input at a common $(e,s)$ gives the same shifted value in all participating intervals. This yields the multiplicity bound.

Run `python3 ch39-gauge-spectrum-multiplicity.py` with Python 3.12 and python-flint 0.9.0. [Variational and overlap certificate](ch39-gauge-spectrum-multiplicity.py)
