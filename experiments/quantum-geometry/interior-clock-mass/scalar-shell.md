# One local material action for a finite family of clock histories

The moving-shell clock requires a pressure history. An ordinary barotrope at the prescribed resting equilibrium cannot launch the excursion. Add a homogeneous real scalar field on the shell. On any prescribed finite observation horizon, one positive, time-independent potential and different initial scalar values can realize a finite family of histories. All labels can start at the same shell radius, radial velocity, density, pressure, scalar velocity and exterior mass. [Moving-shell clock and null-signal endpoints](timed-shell.md) · [Spherical scalar shells in general relativity](https://doi.org/10.1103/PhysRevD.58.083506)

## Reconstructing the material

On the shell with induced metric $h$ take the action
$$
 S_{\rm m}=-\int\sqrt{-h}\,\left(\tfrac12 h^{ab}\partial_a\varphi\partial_b\varphi + V(\varphi)\right)d^3y .
$$
In shell proper time $\sigma$ the homogeneous field has $\varepsilon=\dot\varphi^2/2+V$ and $p=\dot\varphi^2/2-V$. For a timelike orbit with junction stresses satisfying $\varepsilon>|p|$, define
$$
 \varphi(\sigma)=\varphi_0+\int_0^\sigma\sqrt{\varepsilon+p}\,ds,\qquad
 V(\varphi(\sigma))=(\varepsilon-p)/2 .
$$
The scalar is strictly increasing, so this specifies a positive potential on its field interval. The junction work equation $\dot\varepsilon+2\dot R(\varepsilon+p)/R=0$ becomes precisely $\ddot\varphi+2\dot R\dot\varphi/R+V'=0$ after division by $\dot\varphi$. The angular junction equation and this field equation then drive the shell autonomously.

Use $b(u)=256u^4(1-u)^4$ for each excursion. Its first three derivatives vanish at each endpoint, so the radius is $C^3$ across changes of pulse amplitude. The energy density and pressure have matching values and zero first derivatives at the joins. The induced $V$ is $C^{1,1}$ on a finite sequence because each piece has bounded second derivative in the field coordinate and the first derivatives match. Place the field intervals for different histories disjointly by translating their initial field values, then fill the gaps with the common constant endpoint value of $V$. This single positive potential has locally Lipschitz first derivative. It is held fixed during every forward run.

For a finite sequence of $m$ bins one may assign distinct intervals to each of the $8^m$ possible histories and prepare them with the product weights. This realizes the averaged observations at those grid times. The profile construction encodes the intended history in the initial scalar position. It supplies no independent stochastic law for future unprepared bins. The replay below realizes all eight one-bin profiles numerically.

## Running the sourced geometry forward

Use the same dimensionless units $G=c=M=1$ and resting central lapse $17/28$. Take a clock angular gap $\omega=4000$, bin length $H=8$, and two equal radius excursions in each bin. The shorter interval permits a forward integration on two mesh sizes to resolve deviations from the designed orbit. With $|A|\le0.003$, $R=R_0+A b(u)$, $u$ running from zero to one each half, $|b'|\le4$, $|b''|\le32$ and $\int_0^1 b\,du=128/315$. One can see the derivative bounds by setting $y=1-2u$ and writing $b=(1-y^2)^4$. The uniform estimates of the [junction calculation](timed-shell.md) give $d\sigma/dt>0.6066$, $D=4\pi\varepsilon>0.1237$, and $0.1368<K=8\pi p+D<0.1915$. The endpoint excess phases cover $[-5.97,5.97]$ radians. Thus the entire calibrated family has positive scalar kinetic and potential energies and reaches every required phase.

For each initial field value, the forward code sees only the same tabulated $V,V'$. For $v=dR/d\sigma$, $\pi_\varphi=d\varphi/d\sigma$, $f=1-2/R$, $\beta_-=\sqrt{1+v^2}$ and $\beta_+=\sqrt{f+v^2}$, it integrates
$$
 \dot R=v,\quad
 \dot v=\frac{8\pi p+(\beta_--\beta_+)/R-1/(R^2\beta_+)}{1/\beta_+-1/\beta_-},
 \qquad \dot\varphi=\pi_\varphi,\quad
 \dot\pi_\varphi=-2v\pi_\varphi/R-V' .
$$
Conversion to exterior time uses $d\sigma/dt=f/\beta_+$. The core rate is $dT/dt=\beta_- f/\beta_+$, giving the accumulated excess clock phase $\omega(T-k_0t)$. The angular junction constraint is checked independently along the computed orbit. The initial label enters the forward system only through $\varphi(0)$.

| Material intervals per history | Largest full phase error (rad) | Largest of seven coherence errors | Largest angular junction residual |
|---:|---:|---:|---:|
| 128 | $7.9\times10^{-5}$ | $1.1\times10^{-4}$ | $9.5\times10^{-11}$ |
| 512 | $3.1\times10^{-7}$ | $4.3\times10^{-7}$ | $2.8\times10^{-13}$ |

The eight target phases are $j\pi/4$ for $j=-3,\ldots,4$, with weight $5/64$ on each and another $3/8$ at zero. The finer forward integration gives a signed second-gap coherence of **0.375000006 at the midpoint**. The homogeneous exponential model with the same full-bin coherence predicts **0.612372436**. These are alternative clock predictions under the stated preparations. No shell data are used.

The canonical field's principal part is the intrinsic wave operator on the shell. This gives light-cone propagation for its intrinsic perturbations. The calculation imposes spherical symmetry throughout. Positive transverse pressure makes nonspherical bending and stability separate questions for a zero-thickness material. In particular a locally planar membrane with positive pressure has the leading transverse equation $\varepsilon\,\partial_t^2\xi+p\,\Delta\xi=0$ in its rest frame, so an inference of stable short-wavelength bending from the scalar sound speed would fail. [Carter, *Basic Brane Mechanics*, §4](https://www.numdam.org/article/RCP25_1992__43__181_0.pdf#page=10) The potential, ensemble weights, and passive test-clock approximation are model inputs. Deriving them from a quantum measurement process and computing its backreaction remain open.

Run *python3 experiments/quantum-geometry/interior-clock-mass/scalar_shell.py*. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1171)

Adding a comoving charged carrier allows a strictly tensile eight-history family at the same resting central lapse. [Charged shell threshold and replay](charged-tension-clock.md)

The [stored-clock discrimination test](scalar-program-size.md) quantifies the number of prepared histories and bounds the sensitivity required of a finite-range initial scalar coordinate.
