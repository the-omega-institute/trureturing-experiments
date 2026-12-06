# Sixteen timelike interval pairs for Ricci recovery

Sixteen fixed rational timelike interval pairs determine all ten Ricci components of a four-dimensional algebraic curvature tensor with unrestricted Weyl curvature. The lower-bound experiment excludes every design with fifteen or fewer pairs, so this attains the minimum in the fixed leading-coefficient model. Run `python3 ch39-timelike-ricci-optimal.py` for the exact rank and reconstruction certificate. [Experiment #1225](https://github.com/the-omega-institute/trureturing-experiments/issues/1225) · [Sixteen-pair lower bound #1219](https://github.com/the-omega-institute/trureturing-experiments/tree/c3389fcc8846c2c79ac4438c51166f5576ec835d/experiments/quantum-geometry/timelike-ricci-sixteen)

## Explicit bivectors and rational endpoint lift

Use the marked orthonormal frame and curvature convention of #1189. Write a bivector in oriented coordinates \(01,02,03,23,31,12\) as \((x,y)\), with \(x,y\in\mathbb R^3\). It is simple when \(x\cdot y=0\), and its plane is timelike when \(|x|^2>|y|^2\). Represent the two real coordinates by \(z=x+iy\) and set \(c=(2-8i,9-6i,14+5i)\).

Form ten bivectors by taking \(z_j=r_j\overline c_j\) for the four amplitude vectors below. Multiply the entire vector by \(i\) for the last two amplitude vectors, which changes the sign of \(z^{\mathsf T}z\) and makes the resulting bivector timelike. For the first and third rows use the four sign changes \((1,\pm1,\pm1)\), applied independently to \(z\). For the other rows use the displayed vector alone.

| Amplitudes \(r\) | Bivectors |
| --- | ---: |
| \((1,1,1)\) | 4 |
| \((16,9,11)\) | 1 |
| \((6,1,3)\) | 4 |
| \((39,11,21)\) | 1 |

The other six bivectors come from the following three sources and the indicated simultaneous sign change in \(x\) and \(y\).

| \(x\) | \(y\) | Coordinate to flip |
| --- | --- | ---: |
| \((24,-4,0)\) | \((3,18,0)\) | 2 |
| \((24,0,6)\) | \((-3,0,12)\) | 3 |
| \((0,9,6)\) | \((0,-2,3)\) | 3 |

For each bivector define
\[
u=\frac{x\times y}{|x|^2},\quad M=1+\frac{|x|^2}{1-|u|^2},
\quad v=(1,u),\quad d=(M,Mu+x),\quad w=v+d .
\]
Then \(|u|^2=|y|^2/|x|^2<1\), \(u\cdot x=0\), and \(u\times x=y\). It follows that \(v\wedge w=(x,y)\) and \(v,d\) are future timelike, since their time components are positive and \(M^2(1-|u|^2)>|x|^2\). The sum \(w\) is also future timelike. Every coordinate of the lift is rational. Measuring the interval from \(\exp_p(hv)\) to \(\exp_p(hw)\) at small scale gives \(R(v,w,v,w)\) as its normalized leading curvature coefficient. [Interval convention and calibration #1176](https://github.com/the-omega-institute/trureturing-experiments/pull/1176)

## Four Weyl constraints and exact reconstruction

In the bivector basis write the curvature blocks as \(U,B,V\), with \(U,V\) symmetric and \(B\) tracefree. The measurement row evaluates \(x^{\mathsf T}Ux+2x^{\mathsf T}By+y^{\mathsf T}Vy\). The Weyl restriction is represented by the real and imaginary parts of the complex symmetric tracefree matrix
\[
S=zz^{\mathsf T}-(z^{\mathsf T}z)I/3.
\]
All sixteen rows satisfy the following four real equations on \(S\).
\[
\operatorname{Im}(c_i c_j S_{ij})=0\quad (i<j),
\qquad
\operatorname{Im}\!\left(\sum_i c_i^2 S_{ii}\right)=0.
\]
Indeed for \(a_i=c_i z_i\) each cross product \(a_i a_j\) is real and \(\sum_i a_i^2\) is real. This holds immediately on the triple-supported points, where the \(a_i\) are all real or all imaginary. The sparse points satisfy the same two identities by integer arithmetic. Subtracting the trace to get \(S\) preserves the equations since \(z^{\mathsf T}z\) and \(\sum_i c_i^2=156\) are real. Each off-diagonal equation acts on a distinct complex entry. The diagonal equation is nonzero on tracefree matrices and therefore independent of the other three. Thus the Weyl rank is at most six.

The replay uses the twenty coordinates formed by the upper triangles of \(U,V\), the first two diagonals of \(B\), the three skew differences, and the three symmetric off-diagonal entries of \(B\). Exact elimination gives full row rank sixteen and Weyl rank six. Hence the four-dimensional kernel lies in Weyl, by the criterion \(\operatorname{rank}A-\operatorname{rank}(A|_W)=10\). In the replay \(A_J\) comprises sixteen independent columns of the measurement matrix \(A\), and \(T\) is the matrix of the Ricci contraction. The rational reconstruction \(T_J A_J^{-1}\) is checked on all twenty columns, establishing \(T_J A_J^{-1}A=T\). A test tensor and a distinct tensor obtained by adding a nonzero element of \(\ker A\) give identical interval coefficients and identical Ricci components under direct four-index contraction. [Ricci formulas and recovery criterion #1189](https://github.com/the-omega-institute/trureturing-experiments/pull/1189)
