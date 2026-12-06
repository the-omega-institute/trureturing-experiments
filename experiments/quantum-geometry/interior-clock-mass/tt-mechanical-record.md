# The material record of a mechanically recombined quadrupole

For an 18.74 kHz differential mechanical coordinate of total moving mass 1000 kg and arm radius 0.1 m, the linearized gravitational energy damping rate is $2.12\times10^{-32}$ per second. A pulse producing one quantum on average over the full sky stores about 64.9 kJ at its peak. Driving the oscillator back to the same final state on all three source branches removes its final displacement record. Dissipative output emitted during the pulse still carries branch information. [Conserved stress and full-sky pulse calibration](tt-conserved-emitter.md) · [Experimental question](https://github.com/the-omega-institute/trureturing-experiments/issues/1384)

## Mechanical coordinate and radiated occupation

Put four masses $m/4$ at $\pm(R+u)\hat x$ and $\pm(R-u)\hat y$. Prescribe a harmonic restoring force for their common coordinate. Its kinetic energy is $m\dot u^2/2$. Projecting their trace-free mass quadrupole on $e=\operatorname{diag}(1,-1,0)/\sqrt2$ gives $q=Ju$ with $J=\sqrt2mR$. In the slow-motion compact-source limit the binding stresses enforce conservation and the leading quadrupole formula applies. A drive platform, suspension or other moving mass can also radiate and must be included in a measured $J$. The equilibrium positions and harmonic restoring force here are a specified single-mode model.

Write $u=u_{\rm zpf}(b+b^\dagger)$, $u_{\rm zpf}=\sqrt{\hbar/(2m\omega)}$, and $q_{\rm zpf}=J u_{\rm zpf}$. A coherent amplitude $\beta$ has peak quadrupole $2q_{\rm zpf}|\beta|$ and mechanical energy above vacuum $\hbar\omega|\beta|^2$. Dividing the cycle-averaged radiated power $G\langle(\dddot q)^2\rangle/(5c^5)$ by this energy gives the resonant *energy* damping rate

$$\Gamma_g=\frac{2G q_{\rm zpf}^2 \omega^5}{5\hbar c^5}
          =\frac{2GmR^2\omega^4}{5c^5}.$$

The coherent-amplitude decay rate is half the energy decay rate. The calculation is for a single narrow mechanical band, weak linear radiation coupling and nonrelativistic motion. Resonant matter–radiation conversion and mechanical loss occur in treatments of resonant mass transducers. [Resonant mass and interferometer quantum transducers](https://doi.org/10.1103/6dzy-4c45)

Using the conserved-source Gaussian pulse with $\omega T=600$ and peak $q=0.01368113$ kg m² gives $u_{\rm peak}=96.7402$ micrometers and peak speed about 11.4 m/s. The narrowband count $\Gamma_g\int|\beta(t)|^2dt$ is 0.9999861, compared with one from the full frequency-weighted spectrum of the reference source. At this frequency $\omega R/c$ is about $3.93\times10^{-5}$. The point masses differ in spatial profile from the reference Gaussian. The leading compact-source quadrupole agrees.

The other time-dependent trace-free component, along $\operatorname{diag}(1,1,-2)/\sqrt6$, is $mu^2/\sqrt6$ up to a constant. For a Gaussian-modulated sinusoid the twice-carrier peak quadrupole is $m u_{\rm peak}^2/(2\sqrt6)$ and its Gaussian width is $T/\sqrt2$. Integration with the occupation weight $\omega^5$ gives $4.412\times10^{-7}$ twice-carrier quanta per fundamental quantum. The slow rectified component of $u^2$ is common to the three carrier phases. These features delimit the single-frequency approximation.

## A closed pulse still writes a material record

Assume a linear rotating-wave, passive Markov model with independent vacuum radiation and material inputs. Let $\Gamma_m$ be the nonradiative energy ring-down rate into the specified material bath. On source branch $j=0,1,2$ take the rotating amplitude $\beta_j(t)=e^{2\pi i j/3}\beta(t)$. A prescribed coherent drive $\dot\beta_j+(\Gamma_g+\Gamma_m)\beta_j/2$ realizes any smooth trajectory in this model with zero endpoints. The displaced outgoing fields have amplitudes $\sqrt{\Gamma_a}\beta_j(t)$ in channel $a$. Consequently

$$N_g=\Gamma_g\int |\beta(t)|^2dt,\qquad
N_m=\Gamma_m\int |\beta(t)|^2dt.$$

If the retained radiation fraction is $f$, tracing out the lost radiation and all material output multiplies the magnitude of each off-diagonal branch term by

$$L=\exp\!\left[-\frac32\{(1-f)N_g+N_m\}\right].$$

This is the product of coherent-state overlaps for the omitted modes. A residual displacement difference $\Delta\beta$ at the end would supply another factor $\exp(-|\Delta\beta|^2/2)$. It equals one for this closed pulse. The drive, supports and control must also return without an unobserved branch record for the quoted $L$ to be the attained visibility. Temperature, non-Markov loss, frequency noise and branch-dependent nonlinear radiation require their own coupling calculation. [Experimental decoherence of oscillator superpositions](https://doi.org/10.1038/nature07288)

## How much of the record would have to be erased?

Suppose a fraction $\epsilon$ of the material coherent output is accessible with the same passive collection on each branch. In this fundamental band every occupied output mode on branch $j$ carries the same phase $e^{2\pi i j/3}$. Projecting the accessible material output onto *total* excitation number $k$ modulo three multiplies the common postmeasurement material vector by $e^{2\pi i jk/3}$. An opposite phase applied to each control branch restores its coherence for every $k$. This assumes that the measured amplitudes have no other branch-dependent change and that the control remains coherent. Lost modes contribute the factor

$$L_{\rm erased}=\exp\!\left[-\frac32 N_g\left(1-f+
           (1-\epsilon)\frac{\Gamma_m}{\Gamma_g}\right)\right].$$

A twice-carrier mode acquires twice the branch phase and would need weight two in the measured number residue. Any unobserved contribution attenuates coherence. For $N_g=1$, full radiation collection, an unobserved material channel and the stated target $L\ge e^{-1}$, the required material quality factor is $Q_m=\omega/\Gamma_m\ge 8.335\times10^{36}$. At an illustrative $Q_m=10^9$, erasing the accessible material fraction meets the same target only if $1-\epsilon\le1.200\times10^{-28}$. These numbers assume full gravitational collection to isolate the material contribution. They describe the three-branch drive at the specified mass, frequency and size. The requirement concerns energy carried by distinguishable lost modes; a different collective coordinate or a monitored reservoir changes that quantity.

Run `python3 experiments/quantum-geometry/interior-clock-mass/tt_mechanical_record.py` from the repository root. It compares the source spectrum and rotating-wave estimate, computes the second harmonic, propagates an explicitly closed pulse through two vacuum loss channels and sums the number-residue corrections.
