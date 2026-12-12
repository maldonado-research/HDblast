# Could short magnetic waves grow before the energy returns?

At the first electric zero after each main peak, the particles form two opposed beams. Small sideways variations in current can bend the beams into denser filaments. [Weibel (1959)](https://doi.org/10.1103/PhysRevLett.2.83) identified the transverse instability associated with velocity anisotropy. Here we ask how fast one family of transverse variations could grow in a locally uniform plasma.

**The choice of which wavelengths the rolling scalar can drive matters enormously.** For the frozen distributions and a wave perpendicular to the beams, the largest purely growing filamentation rate with the short-wave scalar drive switched off is about $7.4\times10^{-5}$ per unit of particle time $s$. Extending the scalar coupling unchanged to the same neighborhood of wavelengths gives a growing mode faster than $0.094$ per unit of $s$. That second instability draws on the rolling scalar itself. Neither rate measures scattering or conversion to heat.

## Frozen local comparison

Take the two [Cloud 8](https://doi.org/10.5281/zenodo.25137494) magnetic starts at their first electric zero after the peak. Freeze the geometry, particle distribution and scalar speed. Both charges contribute to a **nonzero mean current**. Impose an external uniform current to balance it and give this external current no response at nonzero wave number. In the evolving calculation the electric field actually changes sign here. Neglect the small background magnetic field, creation, collisions, vacuum polarization, scalar perturbations and spatial curvature. Perturbations below are classical.

Use a local orthonormal frame. Frequency and wave number are in units of $\Omega_0=\sqrt{qE_0}$, so a physical time interval $\Delta\tau$ corresponds to $\Delta s=\Omega_0\Delta\tau$. The beam is along $z$. Let $v_z^2=b^2/\omega^2$ and $v_\perp^2=\ell^2/\omega^2$ for each stored cohort. Here $\omega^2=b^2+\ell^2+\mu^2\alpha^2$ and $\alpha=a/a_*$. Average over the transverse angle and use the inverse-energy moment

$$
dW=\frac{q^2\,dn_{\rm both}}{\Omega_0^2\,\mathcal E}
=\frac{2\,dN}{\alpha^2\omega},\qquad
W=\int dW=\frac{\mathrm{mass\_trace}}{\mu^2\alpha^4}.
$$

Here $\mathcal E=\Omega_0\omega/\alpha$ is the physical energy of one particle, $dn_{\rm both}$ the physical number density of both signs and $dN$ the scaled pair count. The symbol $W$ is local to this note.

## Linear response

Take a transverse vector potential $\delta A_j e^{\Gamma s+ikx}$, $j=y,z$, with $\Gamma>0$. For this derivation set $\Omega_0=1$. Resolve the Vlasov distribution into streams with signed charge $Q$, momentum $p$, density $n$ and velocity $v$. Put $d=\Gamma+ikv_x$. Linearized Lorentz force, velocity and continuity give

$$
\delta p_x=ikQv_j\delta A_j/d,\qquad
\delta p_j=-Q\delta A_j,\qquad
\delta v=(1-vv^\mathsf T)\delta p/\mathcal E,\qquad
\delta n=-ikn\delta v_x/d .
$$

Adding $Q(n\delta v_j+v_j\delta n)$ over the distribution gives the current per unit potential

$$
\Pi_j=-W+(\Gamma^2+k^2)\int\frac{v_j^2}{(\Gamma+ikv_x)^2}\,dW .
$$

Terms mixing polarizations or sourcing charge density vanish by reflection in $y$ and the equal opposite beams in $z$ after weighting by $Q^2$. Set $r=k^2/\Gamma^2$ and $h=\sqrt{1+rv_\perp^2}$. Azimuthal averaging gives $\Pi_j=-W+(1+r)I_j$ with

$$
I_z(r)=\int\frac{v_z^2}{h^3}\,dW,\qquad
I_y(r)=\int\frac{v_\perp^2}{h(h+1)}\,dW .
$$

For example the angle average of $1/d$ is $1/(\Gamma h)$. Differentiating in $\Gamma$ at fixed $k$ gives the $z$ result. Integrating the derivative of $\sin\theta/d$ around the circle gives the $y$ result for $v_x=v_\perp\cos\theta$.

## Growth driven by the beams alone

Maxwell's equation $\Gamma^2+k^2=\Pi_z$ gives all purely growing roots parametrically,

$$
\Gamma^2=G(r)=I_z(r)-W/(1+r),\qquad k=\sqrt{rG(r)},\qquad G(r)>0 .
$$

The other polarization has no such root because $(1+r)v_\perp^2\le h^2<h(h+1)$. Every rate in this family is below $\sqrt W$. In the limit of strictly longitudinal streams with a single speed $v$, this reduces to $\Gamma^4+[k^2+W(1-v^2)]\Gamma^2-k^2Wv^2=0$.

For the six-node transverse representation, the [checker](filament.py) maximizes $G$ without choosing a wave-number grid. For $u_\perp=v_\perp^2$,

$$
(1+r)^2G'(r)=W-\tfrac32\int
v_z^2 u_\perp \frac{(1+r)^2}{(1+r u_\perp)^{5/2}}\,dW .
$$

The fraction increases while $(5+r)u_\perp<4$. This holds at every retained node through $r=12000$ and the derivative changes sign once. Beyond this interval $G(r)\le I_z(12000)$, which is below the maximum. The test also repeats the transverse reconstruction with twelve nodes.

| At zero | $W$ | Maximizing $r$ | $\Gamma$ | $k$ | $1/\Gamma$ in $s$ |
|---|---:|---:|---:|---:|---:|
| Pulse 0 | $5.5301\times10^{-9}$ | 5288.44 | .000074351 | .005407 | 13450 |
| Pulse 1 | $5.4359\times10^{-9}$ | 5377.40 | .000073715 | .005406 | 13566 |

A local region must accommodate the wavelength $2\pi L/(k\lambda)$, about $1.28\times10^{-10}$ m here, where $\lambda=L\Omega_0$. An amplitude factor of 100 at these fixed rates requires more than $61000$ units of $s$. That is comparable to the roughly $64000$ and $69000$ units to the first current zero in the two responding runs. Whether a factor of 100 matters depends on the seed, and the beam changes appreciably during a reversal. Multiplying the initial rate by a return time cannot establish the actual amplification.

## If the rolling scalar also drives short waves

Now extend the [earlier helical mode equation](https://github.com/maldonado-research/HDblast/blob/163cc7ef69eec5270ee45000a1972a6e62e83827/research/HDBLAST_WAVE_CURRENT_20261212/study/model.md) to the local perturbation. The two helicities have vacuum growth squares $\pm gk-k^2$ with $g=|Bu|/\lambda$ and $u=d\phi/dt$. In the linear polarization basis the wave matrix has diagonal entries $\Gamma^2+k^2-\Pi_y,\Gamma^2+k^2-\Pi_z$ and conjugate off-diagonal entries $\pm i g k$.

Both $I_j$ lie in $[0,W]$. Write $C=gk-k^2$. Bounding the diagonal current terms before taking the smallest eigenvalue places it between $\Gamma^2-C-k^2 W/\Gamma^2$ and $\Gamma^2-C+W$. By continuity, if $C>W$, there is a purely growing root satisfying

$$
C-W\le\Gamma^2\le\frac{C+\sqrt{C^2+4k^2W}}2 .
$$

At $k=.005$ both beam-only rates are within 0.001% of their maxima. Extending the full pump to this mode gives $g=1.78272,1.78074$ and rates $0.0942793,0.0942268$ respectively. **Even the lower estimates exceed 1,250 times the beam-only upper rates.** The sufficient condition for this bound is $g>k+W/k$. At $k=\sqrt W$ the threshold for the bound falls to $2\sqrt W$, about $0.00015$.

The test mode $k=.005$ corresponds locally to a curl harmonic near $ka\lambda=1.06\times10^7$. The evolving shell calculation retains $n=3$. It supplies no short-wave seed, cutoff, or guarantee that this coupling persists. If short modes are populated and the pump persists, then the single-harmonic history needs a stability test with a resolved spectrum, a changing distribution and a common energy budget. Exponential growth in a frozen problem cannot predict saturation, isotropic pressure or thermal equilibrium.

Run the check beside the two zero and birth files with NumPy and SciPy.

    python -I -B filament.py
