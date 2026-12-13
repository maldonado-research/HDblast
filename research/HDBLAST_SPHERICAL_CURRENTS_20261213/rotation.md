# Can the direction of the field affect particle creation?

**Yes, even for pulses with exactly the same electric magnitude at all times.** For one selected momentum the mean of two spin-sector probabilities increases by a factor of 4.16 in the fastest, most strongly turning example below. For a slow turn the spin mean changes only quadratically in the turning angle. We give an absolute bound for this cancellation and a numerical test. Neither the large enhancement nor the small-angle error can be applied as a multiplier to the shell's total pair count.

## Matched pulses

Use the dimensionless particle clock $\eta$, set the radius ratio to one, and prescribe a spatially uniform electric field in a fixed plane. A complex number represents its two real components. Take the trial mass $\mu=.28611890789888017$, field scale $Y_*=.045$, width $T$, $u=\tanh(\eta/T)$ and turn parameter $0\le b\le1$. Choose the canonical label whose kinetic momentum vanishes at the pulse center, with zero momentum normal to the plane. Its kinetic momentum $P$ and acceleration satisfy

$$
 P=p e^{i\beta},\qquad \beta=bu,\qquad
 p=Y_*T\frac{\sin(bu)}b,\qquad
 P'=Y_*(1-u^2)e^{2ibu}.
$$

Take the continuous limit at $b=0$. For all turns the same field magnitude, peak electric energy and integrated squared field give the same prediction in a locally constant source that uses magnitude alone. Even the centered label has only one local longitudinal crossing since $\operatorname{Re}(\bar P P')=p p'$ and $p'>0$ for finite $\eta$. At that crossing both transverse momenta vanish. A constant-field passage gives $\exp(-\pi\mu^2/Y_*)=.00329553$ for each sector. The following are final, spin-averaged, single-mode probabilities from a Dirac evolution with no current feedback.

| Width $T$ | Straight $b=0$ | $b=.1$ | $b=.5$ | $b=1$ | Ratio at 1 to straight |
|---:|---:|---:|---:|---:|---:|
| 8 | .00661035 | .00678971 | .01128314 | .02752625 | 4.164 |
| 20 | .00378144 | .00380087 | .00427356 | .00582737 | 1.541 |
| 40 | .00341514 | .00341962 | .00352739 | .00386905 | 1.133 |

The $b=0$ column already differs from the locally constant estimate because of the finite pulse width. At $b=.001$ the relative changes from the straight column are all below $3\times10^{-6}$ numerically. The analytic estimate below allows up to $3.2\times10^{-4}$ relative. At the reference scale $\sqrt{qE_0}\simeq1.786$ MeV, one $\eta$ unit here is about $3.69\times10^{-22}$ seconds. The test widths are chosen to expose sensitivity, without inferring that the shell executes these rotations.

## An angular estimate for a general planar history

Consider a kinetic momentum $P=p e^{i\beta}$ with signed real $p$. Continue the angle smoothly across a simple zero by changing the sign of $p$. This avoids an artificial jump by $\pi$. In a fixed orthonormal frame with no magnetic field, the Dirac Hamiltonian is $H=\alpha_x \operatorname{Re}P+\alpha_y\operatorname{Im}P+\gamma^0 m(\eta)$. The matrix $-i\gamma^0\alpha_x\alpha_y$ commutes with it and has two sectors $\sigma=\pm1$. In each, choose $\gamma^0=\sigma_z$, $\alpha_x=\sigma_x$ and $\alpha_y=\sigma\sigma_y$, with subscripts denoting Pauli matrices. Normal momentum is zero. A time-dependent conformal mass $m=\mu\alpha$ is allowed in this estimate.

Transform the spinor by $\psi=\exp(-i\sigma\beta\sigma_z/2)\chi$. The transformed evolution is

$$
 i\chi' = [p\sigma_x+(m-\sigma\beta'/2)\sigma_z]\chi .
$$

The state starts in the negative energy eigenspace of the physical Hamiltonian. The final projection is onto its positive energy eigenspace. Both projectors in the rotating frame therefore use $p\sigma_x+m\sigma_z$, excluding the derivative of the frame. This applies at finite endpoints as well as for the free in and out limits. A finite-window projection depends on the preparation and endpoint and need not count asymptotic particles.

Let $f_\pm$ be these probabilities and $f_{\rm rad}$ the corresponding straight result using the **same signed radial momentum history** $p$. Then with $A=\tfrac12\int |\beta'|d\eta$,

$$
 \left|\frac{f_++f_-}{2}-f_{\rm rad}\right|\le A^2 .
$$

To see this, replace the sector sign in the transformed Hamiltonian by a real parameter $z$ between $-1$ and 1. For the final normalized state $v(z)$, differentiating the unitary propagator inserts $-\beta'\sigma_z/2$ once or twice. The ordered double integral has a factor two, so $\|\partial_z v\|\le A$ and $\|\partial_z^2 v\|\le A^2$. If $Q$ is the final positive energy projector, $f(z)-1/2=\langle v,(Q-I/2)v\rangle$. The middle operator has norm $1/2$, giving $|f''(z)|\le2A^2$. Taking the symmetric average of the endpoint Taylor formulas cancels the first derivative. This argument gives no quadratic bound for just one sector.

For a centered crossing $P(\eta)=\int_{\eta_*}^{\eta}Y(v)dv$, the variation of $\beta$ is at most the variation of the electric angle $\theta=\arg Y$ if the field is nonzero and its directions on **each** side fit in an open angular sector narrower than $\pi$. Work outward from the crossing on each side. The signed momentum direction is that of the running integral of $Y$ in this outward parameter. It stays in the sector, and its angular derivative has the sign of $\theta-\beta$ because it is proportional to $\sin(\theta-\beta)$. Therefore $d|\theta-\beta|\le |d\theta|-|d\beta|$ almost everywhere. The initial angle difference is zero. This gives a way to bound $A$ without solving the Dirac equation. Additional zeros or rapid reversals require a fresh analysis.

## Comparing equal field magnitudes

For the matched pulses $A=b$, but their radial function also changes with $b$. The following additional estimate controls that difference. Write $\rho=Y_*T/\mu$, $\operatorname{sinc}x=\sin(x)/x$, and $f_0$ for the straight pulse at $b=0$. Define

$$
 D=\arctan\rho-\arctan(\rho\operatorname{sinc}b)
     +\frac{b^2\mu T}{3}(\log 2-1/2).
$$

Then

$$
 \left|\frac{f_++f_-}{2}-f_0\right|
 \le b^2+(2\sqrt{f_0}+D)D .
$$

For the two straight radial Hamiltonians put $p_b=Y_*T u\operatorname{sinc}(bu)$, $\vartheta_b=\arctan(p_b/\mu)$, and $\Phi_b=2\int_0^\eta \sqrt{\mu^2+p_b^2}\,d\eta$. Rotating to their instantaneous energy bases and removing the diagonal dynamical phases leaves off-diagonal couplings of magnitude $\vartheta_b'/2$ with phases $\pm\Phi_b$ up to constant factors. The initial and final eigenvectors are now coordinate axes. The phase convention can start at zero time because only the transition magnitude is needed. Unitarity and the integrated generator difference bound the change in transition amplitude modulus by

$$
 \frac12\int|\vartheta_b'-\vartheta_0'|d\eta
 +\frac12\int \vartheta_0'|\Phi_b-\Phi_0|d\eta .
$$

The angular derivative ratio is $\cos(bu)(1+\rho^2u^2)/(1+\rho^2u^2\operatorname{sinc}^2(bu))\le1$. Indeed $\cos x\le\operatorname{sinc}^2x$ for $|x|\le1$. On $[0,1]$ the function $x(1+\cos^2x)-2\sin x\cos x$ starts at zero and has derivative $3\sin^2x-2x\sin x\cos x\ge0$. Thus $\operatorname{sinc}^2x/\cos x$ is nondecreasing by logarithmic differentiation. The first integral with its factor $1/2$ now equals the arctangent difference in $D$.

The gap is Lipschitz in momentum, so $|\Phi_b-\Phi_0|\le (Y_*T^2 b^2/3) F(|u|)$ with $F(v)=[-\log(1-v^2)-v^2]/2$, using $1-\operatorname{sinc}x\le x^2/6$. On the positive half, $d\vartheta_0=\rho\,du/(1+\rho^2u^2)\le du/(\rho u^2)$. Expanding the logarithm and integrating the nonnegative series gives $\int_0^1F(v)dv/v^2=\log 2-1/2$. This yields the remaining term in $D$. Squaring the amplitude estimate and adding the angular bound gives the stated probability comparison.

## Checks and limits

Run `python -I -B rotation.py` to reproduce [the data](rotation.json). The [script](rotation.py) also tests a second family with $p=Y_*T u$ at every turn. This keeps the radial reference fixed and changes the electric envelope away from the center. For the straight control the [temporal Sauter spectrum](https://arxiv.org/abs/1405.6182) reduces to

$$
 f_0=\left[\frac{\sinh(\pi Y_*T^2)}{\sinh(\pi T\sqrt{\mu^2+Y_*^2 T^2})}\right]^2 .
$$

Both fixed and rotating frames are integrated with DOP853 from $-17T$ to $17T$ with the asymptotic in and out projectors. For either family and $b\le1$, the fixed-frame derivative of $P$ with respect to $u$ has magnitude at most $1.5Y_*T$. In the transformed frame the radial derivative is bounded by $Y_*T$ and the angular term adds at most $2e^{-34}$ to the integrated omitted tails. Thus $2(1.5Y_*T^2\log(1+e^{-34})+e^{-34})<4\times10^{-13}$ bounds the change in occupation from replacing both tails by constant Hamiltonians. This norm bound concerns truncation alone. At relative tolerance $5\times10^{-13}$ the frames agree within $5\times10^{-14}$ and the straight controls agree with the formula within $10^{-12}$ in absolute probability. Changing the tolerance to $4\times10^{-10}$ changes probabilities by less than $10^{-9}$.

The spatial profiles motivate a local planar test. There is no spatial propagation or self-consistent quantum current here. These results concern a selected momentum and do not bound a momentum integral, transverse birth distribution, renormalized current, work on either harmonic or total production. For the broader quantum kinetics of arbitrary polarization see [the revised kinetic equations](https://arxiv.org/abs/2403.17204) and [current and stress renormalization](https://arxiv.org/abs/2602.00873).

## What the smooth shell histories allow

For a fixed spatial point in the two-mode calculation let $Y=y_3 V_3+y_{12}V_{12}$ in a fixed local frame and let $\theta$ denote its direction. Use the linear interpolation of the electric amplitudes between successive solver steps in $s$. Write
$$
 M=\max_i \frac{|y_{3,i}y_{12,i+1}-y_{12,i}y_{3,i+1}|}{s_{i+1}-s_i}.
$$
The determinant of the interpolated pair and its derivative is constant on each step. Taking the area spanned by $Y$ and $dY/ds$ gives
$$
 |d\theta/ds|\le \frac{M\, w}{|Y|^2},\qquad
 w=\max_{S^3}|V_3|\,|V_{12}|.
$$
The two normalized profiles have $|V_3|=\sqrt{2t}$, $|V_{12}|=\sqrt{11}\,h^5$, where $h=t$ for coincident maxima and $h=1-t$ for separated maxima, $0\le t\le1$. Hence $w=\sqrt{22}$ and $\sqrt2(10/11)^5$, respectively. The latter maximum occurs at $t=1/11$.

Consider any interval of length $96$ in $s$ on which the comoving magnitude at that point stays at least $.03$. This interval spans two numerical steps and about ten times the scale $\mu/.03$ at unit radius ratio. Center the kinetic crossing at the midpoint, choose an instantaneous negative state at the start, and compare positive projections at the end. Angular variation is independent of the increasing time coordinate. The bound on field rotation over this interval is well below $\pi$, so the cone condition holds and $A\le48 M w/.03^2$.

| Primary history | $M$ | Upper limit on angular speed per $s$ | Upper limit on absolute angular change in mean probability |
|---|---:|---:|---:|
| Coincident, pulse 0 | 2.442 × 10⁻⁹ | 1.273 × 10⁻⁵ | 3.731 × 10⁻⁷ |
| Coincident, pulse 1 | 2.221 × 10⁻⁹ | 1.158 × 10⁻⁵ | 3.087 × 10⁻⁷ |
| Separated, pulse 0 | 3.215 × 10⁻⁸ | 3.137 × 10⁻⁵ | 2.268 × 10⁻⁶ |
| Separated, pulse 1 | 1.809 × 10⁻⁸ | 1.765 × 10⁻⁵ | 7.178 × 10⁻⁷ |

The [rate calculation](turn_rate.py) uses the crossRate entries from [the survey](results.json). Run `python -I -B turn_rate.py`. These are conditional bounds on rotation relative to straight evolution with the **same signed radial momentum**, evaluated on numerical interpolants. They allow no conclusion at field nodes, in a rapidly changing unresolved substep, along a moving spatial trajectory or for a state with prior occupation and unknown phase. The matched pulse examples show why the direction can matter in general. The sampled histories place strong-field windows in a much slower turning regime.
