# A current quadrupole with identical mass density and trace on both paths

Two paths can have the same local energy density and stress-energy trace at every spacetime point while producing a different gravitational field. A compact conserved current quadrupole gives an explicit example in linearized general relativity. It drives both transverse-traceless (TT) radiation and a mutual phase between separated sources. A linear scalar field sourced only by the trace predicts zero branch-dependent signal for any propagator. This distinguishes observables built from these sources in the two specified theories. Mass and current multipoles in general relativity have long been established. [Thorne, *Multipole expansions of gravitational radiation*](https://doi.org/10.1103/RevModPhys.52.299)

## Conserved histories

Take a real unit symmetric trace-free tensor $e$, a normalized spatial profile $f$ supported in a ball of radius $R$, a pulse $q(t)$ with units of mass times length squared, and a coupling length $\ell$. Put
$$H_{ij}=\ell\,\epsilon_{kl(i} e_{j)k}\partial_l f,\qquad
\delta T^{00}=0,\qquad
\delta T^{0i}=-\tfrac c2\dot q\,\partial_jH_{ij},\qquad
\delta T^{ij}=\tfrac12\ddot q\,H_{ij}.$$
Parentheses average the two index orders. The index placement here uses $x^0=ct$ and signature $(-,+,+,+)$, so $T_{0i}=-T^{0i}$. Symmetry of $e$ gives $H_{ii}=0$, and commuting derivatives gives $\partial_i\partial_jH_{ij}=0$. These identities prove $\partial_\mu\delta T^{\mu\nu}=0$ and $\delta T^\mu{}_\mu=0$ pointwise. Switching this perturbation on one branch therefore leaves all prescribed density and trace readings unchanged. Divergence-free momentum circulates inside its spatial support. With a common scalar-field initial state and common background trace, the scalar field receives identical drives.

The perturbation is a **difference** of histories. On flat background one may add a stationary, compactly supported common energy density $\rho_0$ large enough that $\rho_0\ge2|\delta\boldsymbol T^{0i}|+\|\delta T^{ij}\|_{\rm op}$ throughout the source and in both branches. This gives the dominant energy condition: for each physical observer velocity $|\boldsymbol v|<1$, the energy component $\rho_0-\boldsymbol j\cdot\boldsymbol v$ dominates $|\boldsymbol j-P\boldsymbol v|$. A smooth majorant exists for bounded histories. At fixed profile shape the required integrated background energy has scales $c\ell|\dot q|/R^2$ and $\ell|\ddot q|/R$. One must also keep the background weakly gravitating. This construction supplies a conserved stress with an energy bound. A device needs a constitutive law, actuators and supports whose **total** branch-dependent stress satisfies the stated nulls. A real material can change its density at second order in velocity. Scalar radiation sourced by that correction and other apparatus records must be bounded experimentally.

## Radiation and the contact term

Use plane waves $e^{i\boldsymbol p\cdot\boldsymbol x-i\omega t}$ and $k=\omega/c$. Write $C_p v=v\times\boldsymbol p$ and $h_e=(C_p e+(C_p e)^T)/2$. Compared with the [conserved electric quadrupole](tt-conserved-emitter.md), the magnetic source inserts $i\ell h_e$ in place of $e$ in its Fourier stress. In an oriented transverse frame, its two TT components are $i\ell |\boldsymbol p|(e_\times,-e_+)$. The common form factor and temporal amplitude are the same. On shell the emitted differential number is $dN_B=(k\ell)^2 dN_E$, where $dN_E$ refers to the electric reference with the same $q$, shape and orientation. The rotation concerns polarization components; the angular dependence of their summed power is preserved.

The dispersive mutual phase needs an off-shell check. Divide out the common source amplitudes and spatial profiles and contract the two conserved stresses with $T_1^{*\mu\nu}T_{2\mu\nu}-T_1^*T_2/2$. For real input tensors $e,f_2$ write $S=e:f_2$, $L=(e\boldsymbol p)\cdot(f_2\boldsymbol p)$, and $Q=(\boldsymbol p^Te\boldsymbol p)(\boldsymbol p^Tf_2\boldsymbol p)$. The electric numerator is $M_E=k^4S-2k^2L+Q/2$. The magnetic scalar trace vanishes, and direct contractions give
$$h_e:h_{f_2}=p^2 S-\tfrac32 L,\qquad
(h_e\boldsymbol p)\cdot(h_{f_2}\boldsymbol p)=(p^2L-Q)/4.$$
As a result
$$M_B-(k\ell)^2M_E=\ell^2(p^2-k^2)\,[k^4 S-k^2 L/2].$$
Multiplication by the retarded Green distribution cancels $p^2-k^2$. The remainder is a polynomial in frequency and spatial momentum, supported at equal time and position in its unfiltered kernel. With two source profiles it acts on their spatial overlap and derivatives. For disjoint closed supports the term is zero. Hence at each frequency the magnetic–magnetic **mutual** retarded response is exactly $(k\ell)^2$ times its electric counterpart. Local self phases need their own calibration. The result uses identical coupling lengths at the two sources and the same spatial profiles in each comparison.

## A two-station phase reading

Place two aligned planar quadrupoles along their common normal at $D=5092.15$ m with $\omega_0/(2\pi)=18.74$ kHz, so $\omega_0D/c=2$. Take $\ell=R=0.1$ m. Use the same real pulse at both stations and a flat **electric** number spectrum within a 1% half-band around the carrier, including the source form factor. The flat-band example is an ideal spectral choice with extended time support. The [existing retarded kernel](tt-five-quadrupoles.md) then gives

| Observable | GR prediction |
|---|---:|
| $N_B/N_E$ | $1.542666257\times10^{-9}$ |
| Mutual phase $\Phi/N_E$ (rad) | $-1.446871258\times10^{-9}$ |
| Real record overlap $\operatorname{Re}C/N_E$ | $2.654555393\times10^{-10}$ |
| Mutual phase $\Phi/N_B$ (rad) | $-0.9379029663$ |

With the second source latched in turn to each path, measure both quadratures of the first source's Ramsey fringe. The phase of the ratio cancels single-station phases and measures $\Phi$ modulo $2\pi$ for the simultaneous identical real pulses (the mutual on-shell overlap is real). The sign follows the branch convention of the electric reference. In the specified trace theory the mutual phase is zero. Independent local baths may reduce both contrasts. Shared elastic or electromagnetic channels can contribute a mutual phase. At a calibrated $N_E$ their cross-phase uncertainty, source mismatches and statistical uncertainties must be small compared with the predicted difference. Reproducing the electric reference's emitted number with this magnetic drive requires approximately $1/(k_0\ell)=2.55\times10^4$ times its $q$ amplitude in this narrow band. The larger amplitude increases support and weak-field demands. The example specifies a measurable phase and its modeled scale; it does not supply a material apparatus or establish gravitational quantization.

Run the [source replay](tt_current_quadrupole.py) with NumPy and SciPy. It tests a compact profile directly in spacetime, contracts both TT polarizations, checks the retarded numerator identity on and off the propagation shell, and integrates the two-station spectrum at two resolutions.
