# Entropy change in a symmetric planar radiation collision

For a symmetric pair of converging radiation states in Minkowski space, the two-shock solution increases \(C=\rho/n^{4/3}\) across each shock when the material current is conserved. The increase is by a factor greater than \(5/2\) when the incoming speed exceeds \(99/100\). These formulas apply to converging Eulerian velocities. The exact downward reflection corner of the planar ADM slice has separating Eulerian velocities. Its frozen-metric Riemann solution consists of rarefactions. [Eulerian velocity and reflection rarefactions](../radiation-planar-reflection-rarefaction/README.md)

## The two shock conditions

Work in the orthonormal frame of the original slice normal and longitudinal spatial vector. The left and right incoming states have the same rest energy density \(\rho_1>0\), the same material density \(n_1>0\), and velocities \(+v\) and \(-v\), respectively, with \(0<v<1\). The two states move toward the interface. The rest law in the fixed marked model is \(\rho=C_{\rm mat}n^{4/3}\). For the Riemann comparison let the coefficient vary between states and retain the radiation stress equation of state \(p=\rho/3\). [Relativistic working surfaces](https://academic.oup.com/mnras/article/507/2/1827/6332292)

A symmetric pair of shocks of velocities \(\pm s\), \(s>0\), has a central state at rest with densities \(\rho_2,n_2\). At the right shock, the conormal is proportional to \((-s,1)\). Put \(\gamma=(1-v^2)^{-1/2}\) and \(a_1=4\rho_1/3\). Matching the time and spatial stress flux gives
\[
 \rho_2-\rho_1=a_1\gamma^2(v^2+v/s),\qquad
 \rho_2-\rho_1=3a_1\gamma^2(v^2+sv).
\]
For the first equation use \(T^{00}_1=\rho_1+a_1\gamma^2v^2\) and \(T^{01}_1=-a_1\gamma^2v\). For the second use \(T^{11}_1=p_1+a_1\gamma^2v^2\). The solution is
\[
 3s^2+2vs=1,\qquad s=\frac{\sqrt{v^2+3}-v}{3},
 \qquad 1/3<s<1/\sqrt3.
\]
Equality of the material current flux gives \(n_2/n_1=\gamma(1+v/s)\). The same equations hold at the left shock by reflection. These constant states on \(x<-st\), \(|x|<st\), and \(x>st\) give a weak solution of stress and current conservation for \(t>0\), with the indicated Riemann initial trace. Each interface contribution vanishes by the flux equations. [Relativistic Rankine–Hugoniot equations](https://doi.org/10.1103/PhysRev.74.328)

The right shock is compressive. The speed of the ahead state relative to the shock has magnitude \((v+s)/(1+vs)=1/(3s)>1/\sqrt3\). The central state behind it has relative speed \(s<1/\sqrt3\). The radiation sound speed is \(1/\sqrt3\) on both sides. Equivalently the forward sound characteristic of the central state overtakes the shock and the forward sound characteristic of the incoming state is slower than it. The reflected statements hold on the left.

## Exact change in the marked rest coefficient

Substitute \(v=(1-3s^2)/(2s)\) into the stress and current relations. They give
\[
 \frac{\rho_2}{\rho_1}=\frac{3(1-s^2)}{9s^2-1},\qquad
 \left(\frac{n_2}{n_1}\right)^2=\frac{1-s^2}{s^2(9s^2-1)}.
\]
Consequently
\[
 \left(\frac{C_2}{C_1}\right)^3
      =\frac{27s^4(1-s^2)}{9s^2-1}
      =1+\frac{(1-3s^2)^3}{9s^2-1}>1 .
\]
This equality is an exact pressure and current balance. In the fixed marked law \(C_2=C_1\), so the three-state compressive pattern cannot satisfy both flux equations with that same law. A radiation model with a thermodynamic variable that changes the rest coefficient can accommodate these three states. The formula specifies the requisite coefficient and makes no choice of an entropy normalization.

Choose \(v>99/100\). The squared speed bounds \(63/64\) and \(10523/10648\) are sufficient magnitude conditions in this converging comparison. The defining quadratic is increasing in \(s>0\), and at \(s_*=42/125\) the value of \(3s_*^2+2(99/100)s_*-1\) is positive. Hence \(s<s_*\). On \(1/3<s<1/\sqrt3\) the fraction \((1-3s^2)^3/(9s^2-1)\) decreases strictly with \(s\), and its rational value at \(s_*\) is greater than \(125/8-1\). This proves \(C_2/C_1>5/2\) in this converging speed range. As \(v\to1\), \(s\to1/3\) and the required coefficient ratio tends to infinity.

## Replay

The standard-library script checks the stress and material current equations with rational samples in shock speed, including the exact formula for the cube of the coefficient ratio and the strict ray bound.

`python3 ch39-radiation-planar-entropy-release.py`
