# A top-three deficit at the coupled raw slice

Use the fixed least-spread complex $`5\times5`$ contraction pencil of the $`3583/250`$ trial with $`0\le a\le167/1250`$, $`3/10\le y\le4a`$, $`\Delta\ge0`$, and marked square $`s=5427/20000`$. Take the marked slice $`A=P(w_0)`$ and a Chern-selected orthogonal slice $`B=P(w_1)`$. Use the middle gap $`\lambda_3>1/2`$, $`\lambda_4<1/5`$ for the ordered squared singular values of $`B`$. The selected direction supplies a unit vector $`v`$ in the bottom right space of $`B`$ and the top-four right singular space of $`A`$, with $`Av`$ in the bottom left space of $`B`$. Write $`T_0=\lVert A\rVert_F^2`$, let $`\rho_4`$ be the fourth squared singular value of $`A`$, and put $`d=3-\lambda_1-\lambda_2-\lambda_3`$. Then every direction satisfying this coupled condition obeys

$$
d \ge \frac{\rho_4}{6-T_0+\rho_4}.
$$

The Chern argument supplies at least one such direction under the inherited hypotheses. [Coupled spectral obstruction, PR #3570](coupled-projective-slice.md)

## Proof

In the paired singular bases of $`B`$, write $`A=\begin{pmatrix}M&X\\Y&N\end{pmatrix}`$ and put $`m_2=\lVert M\rVert_F^2`$ and $`n_2=\lVert N\rVert_F^2`$. Since $`Xv=0`$, the matrix $`A'`$ formed by replacing $`M`$ with zero has rank at most three. Its kernel meets the top-four right singular space of $`A`$ in a unit vector $`z`$. Thus $`m_2\ge\lVert M\rVert_{\mathrm{op}}^2\ge\lVert(A-A')z\rVert^2=\lVert Az\rVert^2\ge\rho_4`$.

For each unit $`z`$, the two-column matrix $`[Bz,Az]`$ is a contraction by orthogonality of the coefficient directions. Its Gram determinant inequality gives

$$
|\langle Bz,Az\rangle|^2 \le (1-\lVert Bz\rVert^2)(1-\lVert Az\rVert^2).
$$

On the top right space put $`D=\operatorname{diag}(\sqrt{\lambda_1},\sqrt{\lambda_2},\sqrt{\lambda_3})`$ and $`\delta_i=1-\lambda_i`$. For a complex Haar unit vector in dimension three, $`12 \mathbb E[(z^*Uz)(z^*Vz)]=\operatorname{tr}U\operatorname{tr}V+\operatorname{tr}(UV)`$. With $`r_i`$ the top diagonal entries of $`A^*A`$, the determinant inequality averages to

$$
\lVert DM\rVert_F^2+|\operatorname{tr}(DM)|^2
 \le d\Bigl(4-\sum_{i=1}^3r_i\Bigr)-\sum_{i=1}^3\delta_i r_i.
$$

The adjoint inequality on the top left space has $`\lVert MD\rVert_F^2`$ and the top diagonal entries $`\ell_i`$ of $`AA^*`$ in the respective places. Adding, using $`\sum_{i=1}^3(r_i+\ell_i)=T_0+m_2-n_2`$, gives

$$
(2\lambda_3+d)m_2+\sum_{i=1}^3\delta_i(r_i+\ell_i)
       +2|\operatorname{tr}(DM)|^2
 \le d(8-T_0+n_2).
$$

Since $`\lambda_3\ge1-d`$, this implies $`2m_2\le d(8-T_0+n_2+m_2)`$. The estimate $`n_2\le2`$ gives the earlier bound $`d\ge 2\rho_4/(10-T_0+\rho_4)`$.

The two bottom compressions of $`A^*A`$ and $`AA^*`$ have trace at most two each. Hence $`\lVert X\rVert_F^2+n_2\le2`$ and $`\lVert Y\rVert_F^2+n_2\le2`$, so $`T_0\le m_2+4-n_2`$. Substitution gives $`2m_2\le d(12-2T_0+2m_2)`$. The ratio $`m_2/(6-T_0+m_2)`$ is increasing in $`m_2`$ since $`T_0\le5`$. The bound follows from $`m_2\ge\rho_4`$.

## Marked data and excluded interval

At $`a=167/1250`$, $`y=7/20`$ and $`\Delta=0`$, the specified squared spectrum of $`A`$ is $`(1,1,5427/20000,27/100,0)`$. It gives $`T_0=50827/20000`$, $`\rho_4=27/100`$ and $`d\ge5400/74573`$. Equality forces $`m_2=\rho_4`$ and $`n_2=m_2+4-T_0=2-5427/20000`$. It also forces both bottom compression traces to equal two. Each compression of a positive contraction with this trace in dimension two equals the identity. The two bottom spaces must therefore be the full unit singular spaces of $`A`$, since $`A`$ has exactly two unit singular values. The restriction of $`A`$ maps the bottom right space isometrically onto the bottom left space, giving $`n_2=2`$. This rules out equality.

Write $`b=\lambda_4`$ and $`c=\lambda_5`$. For a coupled direction with the additional trace bound $`T(B)\ge3-\eta`$, where $`0\le\eta<5400/74573`$, the identity $`d=3-T(B)+b+c`$ gives

$$
b+c>\frac{5400}{74573}-\eta.
$$

In particular, if $`T(B)\ge3`$, the closed range $`0\le c\le b\le2700/74573`$ is excluded. Equivalently, it excludes $`\sigma_4(B)\le\sqrt{2700/74573}`$ under that trace assumption. In the full middle-gap regime the inherited bound $`T_0\ge3-a-y`$ gives $`T_0-2-s\ge1213/20000`$. A rank of at most three would give $`T_0\le2+s`$, so $`\rho_4>0`$ and three unit top singular values are excluded at the coupled direction for any bottom pair.

The marked spectrum is input data for the numerical bound. The inherited hyperplane trace lower bound in this fixture is $`13527/5000`$, and the bottom interval uses the stated extra trace hypothesis at the coupled direction. The optimal deficit and the full $`3583/250`$ trial remain open.

## Replay

~~~sh
python3 -IBS verify_coupled_slice.py
~~~
