# Can a delayed force identify an extra dimension?

**A four-dimensional medium can reproduce the entire homogeneous echo history, including the sign of every return, the stored energy and its pressure.** The construction below works for every real partial reflection amplitude $-1<R<1$. It gives a way to separate two questions. What can a single receiver learn from its own history? What can two separated receivers learn from the first arrival of a signal?

## The response to match

Use the [internal channel conventions](https://github.com/maldonado-research/HDblast/blob/54e820f469b50718b8c928b6d4d41de5416874ff/research/HDBLAST_FINITE_CHANNEL_20261213/channel.md). Write $\alpha=a/a_0$, $ds=dt/\alpha$ in proper time $t$, and $v=\phi_s$. The channel starts at rest, $\phi(0)=v(0)=0$, with zero past drive. Impedance $z>0$ and conformal round trip $D>0$ are constant. Joining a second line of impedance $z_2>0$ with no incoming wave gives $R=(z-z_2)/(z+z_2)$. The reflected fraction of incident power at the join is $R^2$.

The outgoing velocity satisfies $A(s)=v(s)-R A(s-D)$. Hence the conformal force on the channel and its Laplace response are

$$
 P=z[v(s)-2R A(s-D)],\qquad
 \widehat P=Z_R(\sigma)\widehat v,\qquad
 Z_R(\sigma)=z\,\frac{1-R e^{-\sigma D}}{1+R e^{-\sigma D}},
 \qquad \operatorname{Re}\sigma>0 .
$$

The scalar feels $-P/\alpha^4$. Histories on any finite interval can be extended with compact support for the transform.

## A medium with the same response

At each spatial point introduce ordinary oscillator variables $Q_\omega$ labeled by a frequency $\omega>0$. Each variable lives on the four-dimensional shell. No propagation between frequency labels is needed. Choose the positive weight

$$
 \rho_R(\omega)=\frac{2z}{\pi}
 \frac{1-R^2}{1+2R\cos(\omega D)+R^2}.
$$

Per unit contact volume take the homogeneous action

$$
 S=\frac12\int ds\int_0^\infty \rho_R(\omega)
 \left[(Q_{\omega,s})^2-(\omega Q_\omega-\phi)^2\right]d\omega .
$$

Keep the shifted square intact. Expanding and integrating its $\phi^2$ term separately would give an infinite coefficient. For quiet initial data,

$$
 Q_{\omega,ss}+\omega^2 Q_\omega=\omega\phi,\qquad
 Y_\omega=\phi-\omega Q_\omega
 =\int_0^s\cos[\omega(s-q)]v(q)\,dq,\qquad
 P=\int_0^\infty \rho_R Y_\omega\,d\omega .
$$

For smooth drives two integrations by parts give $Y_\omega=O(\omega^{-2})$ at high frequency. Equivalently, take the transform of a truncated integral and then let the cutoff grow. The identity

$$
 \int_0^\infty \rho_R(\omega)
 \frac{\sigma}{\sigma^2+\omega^2}\,d\omega
 =z\left[1+2\sum_{k\ge1}(-R)^k e^{-kD\sigma}\right]=Z_R(\sigma)
$$

follows by expanding the fraction in $\rho_R$ as $1+2\sum_{k\ge1}(-R)^k\cos(kD\omega)$. Each cosine integrates against the displayed kernel to $(\pi/2)e^{-kD\sigma}$. Absolute summability justifies the exchange. Changing the sign of $R$ shifts the peaks of this positive spectrum by $\pi/D$. Either sign is compatible with passive matter.

### Work and pressure

The conformal energy at time $s$ is

$$
 E(s)=\frac12\int_0^\infty \rho_R(\omega)
 \left[(Q_{\omega,s})^2+Y_\omega^2\right]d\omega .
$$

Since $Q_{\omega,s}$ is the sine convolution of $v$, at any terminal time $S_*>0$,

$$
 E(S_*)=\int_0^{S_*}P v\,ds
 =\frac12\int_0^\infty \rho_R(\omega)
 \left|\int_0^{S_*}e^{i\omega q}v(q)\,dq\right|^2d\omega .
$$

The first equality follows from the oscillator equations and $E(0)=0$. Bounding the weight above and below and applying Parseval gives

$$
 z\frac{1-|R|}{1+|R|}\int_0^{S_*} v^2 ds
 \ \le E(S_*)\le\
 z\frac{1+|R|}{1-|R|}\int_0^{S_*} v^2 ds .
$$

These bounds extend to real square-integrable drives by continuity. They are sharp over unrestricted durations. Long nearly monochromatic pulses concentrate the spectral weight near a minimum or maximum of $\rho_R$. Instantaneous power can still be negative. At $|R|=.3$ either sign leaves at least $7/13$ of the work that a matched load would take on the **same imposed velocity history**.

Use the same metric dependence as for the channel. With $dt=N\,dy$, the kinetic and potential factors in the action become $\alpha/N$ and $N/\alpha$ at fixed fields, contact volume, frequencies and weights. The lapse and scale variations give density $r=E/\alpha^4$ and isotropic pressure $r/3$. Thus even the homogeneous gravity equations receive the same source when all other terms and data are held fixed. This pressure depends on the chosen action. Passivity alone does not determine it.

Exact agreement uses an unbounded spectrum. A finite set of ordinary linear oscillators with constant coefficients has a rational transfer function and cannot give this exact delay for $R\ne0$. At $R=\pm1$ the [perfect-end calculation](https://doi.org/10.5281/zenodo.25163479) gives discrete infinite towers, with an additional static spring for the fixed end.

## Which observations probe spatial propagation?

On the prescribed round shell

$$
 d\ell_4^2=\alpha^2(-ds^2+a_0^2d\Omega_3^2)
$$

the oscillators above can simply respond along each comoving worldline. Coupling them locally to a scalar with the shell wave operator preserves its domain of dependence. On each successive interval of length $D$, all delayed terms are known from earlier times at the same point. The remaining local drag changes no characteristic speed. This argument assumes regular solutions with local scalar forces and no other path for the signal.

There are also propagating versions. Integrate the action over contact volume and add $-c^2|\nabla_0 Q_\omega|^2$ inside the brackets, using the contact spatial metric and $0\le c\le1$. Homogeneous solutions are unchanged. For a prescribed smooth local drive, each mode obeys a Klein–Gordon equation of speed $c$. The integrated retarded force stays inside that cone. Indeed, with $F=(\partial_s^2-c^2\Delta_0)\phi$,

$$
 (\partial_s^2-c^2\Delta_0+\omega^2)Y_\omega=F .
$$

For initially quiet data the sine propagator integrated once by parts in time bounds $\|Y_\omega(s)\|_2$ by
$(\|F(s)\|_2+\|F(0)\|_2+\int_0^s\|F_q\|_2\,dq)/\omega^2$.
The low-frequency integral is regular on finite times by the bound $|\sin(b t)/b|\le t$. Thus the force converges in spatial $L^2$ and retains the support bound. This is a material model in a chosen rest frame on a fixed geometry. A dynamical theory of inhomogeneous gravity would need further equations.

For shortest angular separation $\chi\in[0,\pi]$, a signal confined to the shell light cone needs

$$
 \Delta s\ge a_0\chi,\qquad\text{equivalently}\qquad
 \int_{t_{\rm emit}}^{t_{\rm receive}}\frac{dt}{a(t)}\ge\chi .
$$

A reproducible response to a localized change of source **before** this bound would exclude the assumed cone for that signal, given independent calibration of the geometry and emission time. A shifted pulse peak, a correlation from a common cause or a delay at one receiver cannot establish such a front. A path through a bulk is one explanation. A four-dimensional field with a wider characteristic cone in a preferred frame would also evade the bound. Establishing the route requires additional predictions. The echo calculation by itself determines neither the number of spatial dimensions nor the origin of the incoming disturbance.

## Numerical checks of the spectrum

Run `python -I -B spectrum.py` with NumPy and SciPy. The [script](spectrum.py) uses $z=1$, $D=2$ and $R=0,\pm.3,\pm.316,\pm.8$. It compares the spectral integral to $Z_R$ at $\sigma=.1,1.3,4,.4+1.7i$. It also compares the spectral energy to exact rational integration of $Pv$ in time. The four imposed velocities use triangles of width $2d=1.25$. They cover one pulse, a pair one round trip apart with equal or opposite signs, and four pulses whose offsets differ from exact multiples of the delay. The same-sign pair gives $E_2/E_1=2.6$ for $R=-.3$ and $1.4$ for $R=+.3$.

The quadrature uses 48 and 96 Gauss–Legendre nodes per half period. The table rounds the largest absolute differences upward for one run.

| Quantity | Cases | Fine result vs. reference | Change on refinement | Bound on omitted tail |
|---|---:|---:|---:|---:|
| Impedance | 28 | $1.7\times10^{-13}$ | $1.1\times10^{-13}$ | $2.0\times10^{-12}$ |
| Energy | 28 | $4.0\times10^{-13}$ | $2.5\times10^{-14}$ | $1.5\times10^{-11}$ |

Only the tail estimates below are analytic error bounds. The differences include floating-point and quadrature effects and can vary across systems.

* Set $T=2\pi/D$, $N=8192$, $\Omega=NT$, $\bar\rho=2z/\pi$. Above $\Omega$ include the mean-density contribution $\bar\rho\arctan(\sigma/\Omega)$ to the impedance. Over each period the residual density has zero mean, zero first moment about the center and absolute integral at most $2T\bar\rho$. The second derivative of $\sigma/(\sigma^2+\omega^2)$ in $\omega$ has magnitude at most $16|\sigma|/\omega^4$ for $\omega\ge2|\sigma|$. Taylor expansion about each center and $\sum_{n\ge N} n^{-4}\le 1/[3(N-1)^3]$ bound the remaining tail by $4\bar\rho|\sigma|/[3T(N-1)^3]$.
* A unit-height triangle has Fourier magnitude $d[\sin(\omega d/2)/(\omega d/2)]^2\le4/(d\omega^2)$. For signed heights $a_j$, the energy omitted above $\Omega$ is at most $8(\max\rho_R)(\sum_j|a_j|)^2/(3d^2\Omega^3)$.
