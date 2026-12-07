# A contact-independent dispersion moment of the direct tensor vertex

At fixed external spatial momentum the two equal-species spectral weights grow as the fourth power of energy. The mixed weight tends to a positive constant. The full even-in-frequency matter response therefore needs three subtractions in squared frequency. With the dispersion sign convention below, its third squared-frequency derivative is strictly positive below the first threshold for nonzero coupling. [Matter vertex and normalization](https://github.com/the-omega-institute/trureturing-experiments/pull/1597) · [Moving cuts](https://github.com/the-omega-institute/trureturing-experiments/pull/1602) · [Research issue #1603](https://github.com/the-omega-institute/trureturing-experiments/issues/1603)

## Ultraviolet coefficients at fixed spatial momentum

Let $c_{\rm L}=1/4$, $c_{\rm H}=3/4$ be the gradient eigenvalues, and $\nu_\alpha=\sqrt{c_\alpha}$. Write the heavy-light mass-square entry in the gradient basis as $b=3/2$. For any two species $\alpha,\beta$ use $\mathbf p=r\hat n$ and $s=|\mathbf K-r\hat n|$. At fixed $\mathbf K$, uniformly in $\hat n$,
$$
 s=r-\mathbf K\cdot\hat n+O_{\mathbf K}(r^{-1}),\quad
 E_\alpha(r)=\nu_\alpha r+O(r^{-1}),\quad
 \frac{\partial}{\partial r}(E_\alpha(r)+E_\beta(s))
   =\nu_\alpha+\nu_\beta+O_{\mathbf K}(r^{-2}).
$$
All radial roots for large total energy $\Omega$ lie in this eventually strictly increasing region, giving one root per direction with $r=\Omega/(\nu_\alpha+\nu_\beta)+O_{\mathbf K}(1)$. For a real unit-Frobenius TT polarization $e$ the momentum contraction is exactly $-r^2e^{ij}\hat n_i\hat n_j$. The squared angular contraction integrates to $8\pi/15$.

In the gradient basis the heavy and light eigenvectors approach the fast and slow directions, with mixing component $b/((c_{\rm H}-c_{\rm L})r^2)+O(r^{-4})$. The equal-species gradient overlap tends to $c_\alpha$. The unequal-species overlap, with consistent real eigenvector signs, is
$$
 v_{\rm H}(r)^{\mathsf T}C v_{\rm L}(s)
   =\frac{b}{c_{\rm H}-c_{\rm L}}
       \left(\frac{c_{\rm H}}{s^2}-\frac{c_{\rm L}}{r^2}\right)
     +O_{\mathbf K}(r^{-4})
   =\frac{b}{r^2}+O_{\mathbf K}(r^{-3}).
$$
Combine the radial phase-space Jacobian with the Fourier factors $\kappa^2/(32\pi^2)$ for each equal-species weight and $\kappa^2/(16\pi^2)$ for the mixed weight. The limits are
$$
 \lim_{\Omega\to\infty}\frac{\rho_{\alpha\alpha}(\Omega,\mathbf K)}{\Omega^4}
    =\frac{\kappa^2}{1920\pi c_\alpha^{3/2}},\qquad
 \lim_{\Omega\to\infty}\rho_{\rm HL}(\Omega,\mathbf K)
    =\frac{\kappa^2 b^2}{30\pi\sqrt{c_{\rm H}c_{\rm L}}(\nu_{\rm H}+\nu_{\rm L})}
    =\frac{\kappa^2(3-\sqrt{3})}{10\pi}.
$$

## The third squared-frequency derivative

Use $z$ for squared frequency, $\rho=\rho_{\rm HH}+\rho_{\rm HL}+\rho_{\rm LL}$ for the positive-energy Wightman density, and $s_0=F_{\rm LL}(K)>0$. Choose the retarded sign with positive dispersion kernel. Below the first threshold an even response with the allowed contact terms has the form
$$
 C(z,K)=a_0(K)+a_1(K)z+a_2(K)z^2+
 \frac1\pi\int_{s_0}^{\infty}
   s\,\rho(s,\mathbf K)
   \left(\frac1{s^2-z}-\frac1{s^2}-\frac{z}{s^4}-\frac{z^2}{s^6}\right)\,ds.
$$
The inverse Fourier factor is $1/(2\pi)$, and joining the two frequency signs for the commutator produces the factor $2s$. The bracket is exactly $z^3/(s^6(s^2-z))$. The integrand at large $s$ is $O(s^{-3})$. With two subtractions it is of order $s^{-1}$ with a strictly nonzero coefficient for $z\ne0$ and $\kappa\ne0$. Three subtractions are therefore necessary and sufficient for this density. The even part of a contact polynomial of total derivative order at most four has degree at most two in $z$ at fixed $\mathbf K$. [Extension bound at coincidence](https://github.com/the-omega-institute/trureturing-experiments/pull/1593)

For real $z<s_0^2$, differentiating three times gives an absolutely convergent integral. The sign follows from the strictly positive spectral weight on an energy interval.
$$
 \frac{1}{6}\partial_z^3 C(z,K)
    =\frac1\pi\int_{s_0}^{\infty}\frac{s\,\rho(s,\mathbf K)}{(s^2-z)^4}\,ds>0 .
$$
This coefficient fixes a response of the two-matter diagram in the stated contact class. The lower-order local coefficients, the other diagrams and the interacting pole require separate normalization and dynamics.

## Certified rest-frame replay

At $K=0$, let $a_3=\partial_z^3C(0,0)/6$. The radial energy delta function cancels against the energy integration. With $B_{\alpha\beta}=v_\alpha(r)^{\mathsf T}C v_\beta(r)$ the result is
$$
 \frac{\pi^2 a_3}{\kappa^2}=
 \frac1{60}\int_0^\infty r^6
 \sum_{\alpha,\beta\in\{\mathrm H,\mathrm L\}}
 \frac{B_{\alpha\beta}^2}
      {E_\alpha E_\beta(E_\alpha+E_\beta)^7}\,dr.
$$
The sum includes both mixed orderings. Write $t=r^2-13/16$ and $D=\sqrt{t^2+36}$. The diagonal overlaps are $1/2\pm t/(4D)$, and the mixed overlap squared is $9/(4D^2)$. The replay encloses each positive term by rational endpoints from monotonic energies, monotonic diagonal overlaps and an interval bound on $D^2$. It uses 256 cells on $[0,1]$ and each successive doubling interval through $r=256$. For the tail, $E_\alpha\ge r/2$ and $|B_{\alpha\beta}|\le3/4$ give an upper bound of $9r^{-3}$ for the sum with the radial factor. The resulting enclosure is
$$
 0.000131983288 < \pi^2a_3/\kappa^2 < 0.000138211090 .
$$

~~~sh
python3 ch39-aether-dispersive-moment.py
~~~
