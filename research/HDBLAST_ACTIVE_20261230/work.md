# Where does the first-order work come from?

[Study](README.md) · [Work table](work.csv) · [Free moments](work_modes.csv) · [Radial calculation](work_source.py) · [Timing and checks](work.py)

A populated fourth level can **reverse the direction of energy transfer**. For example, on the pilot grid with the centered drive, immediate onset and period 0.20, the linear work coefficient is about $-42.42$. Applying the interaction to the first three levels of that very same preparation alone gives $+18.20$. The fourth level contributes $-34.21$ directly. Its coupling to the other levels supplies another $-1.96$ from marginal means and $-24.45$ from correlations. A covariance term would disappear if one replaced the fourth multiplet and the lower three by a product of their reduced states. This comparison keeps the lower marginals fixed. Changing the number of levels active during the launch can also change those marginals.

These figures are derivatives in the weak limit, in conformal units. The signs describe the direction of first-order work for a positive nominal area. A negative value means energy leaves the field. Numerical values depend on the launch grid, and the oscillator model gives no general bound on higher-order corrections at a specified finite area.

## The free vertex

The pump is disconnected after release. Let $R_n(t)=\sum_{i=1}^{n^2} q_{ni}(t)^2$ be the squared radius in oscillator coordinates of level $n$ after free evolution for time $t$. Every prepared multiplet is radial. This symmetry leaves the directions uniform and independent at fixed radii, even with correlations among the radii. At a point on the unit three-sphere the squared norm of the real harmonic vector is $n^2$. In dimension $D=n^2$, the directional second and fourth moments of one component of a unit vector are $1/D$ and $3/[D(D+2)]$. Thus the conditional second and fourth moments of this level's field at a point are $R_n$ and $3D R_n^2/(D+2)$. With free vacuum variance $z=\sum_{n=1}^4 n/2=5$, the mean of the angularly averaged free-vacuum normal-ordered quartic is

$$
 V_0(t)=\sum_{n=1}^4\frac{3n^2}{n^2+2}\langle R_n^2\rangle
 +6\sum_{n<m}\langle R_nR_m\rangle-6z\sum_n\langle R_n\rangle+3z^2 .
$$

The table splits this into four contributions before applying the linear work functional. Write $A=R_1+R_2+R_3$ and $B=R_4$.

* **low** uses only levels one through three with their own vacuum variance three.
* **four** is $(8/3)\langle B^2\rangle-12\langle B\rangle+12$.
* **product** is $6(\langle A\rangle-3)(\langle B\rangle-2)$.
* **covariance** is $6(\langle AB\rangle-\langle A\rangle\langle B\rangle)$.

The last three contributions vanish for the earlier input with level four in its free vacuum. Nonzero covariance alone does not establish entanglement.

## Extracting frequencies without truncating a product

For reference oscillator frequency $f_n$, write $u=(\cos nt-i(f_n/n)\sin nt)/\sqrt{2 f_n}$. Let $D=n^2$ and use the radial pair index $k$. The squared radius has diagonal $(4k+D)|u|^2$ and lowering element from $k$ to $k-1$ equal to $2\sqrt{k(k-1+D/2)}\,u^2$. The raising element is the Hermitian conjugate. This follows by squaring each $u a_i+\bar u a_i^\dagger$ and summing. The radial pair lowering operator $\sum_i a_i^2$ follows from its commutator with its adjoint, $4N+2D$, where $N$ counts particles in the multiplet.

For the released joint state $\psi$, form vectors $x_{n,h}$ with $R_n(t)\psi=\sum_h e^{iht}x_{n,h}$ at $h=0,\pm2n$. The Gram matrix of $\psi$ and the twelve vectors gives every moment above. Each term $\langle x_{n,h},x_{m,k}\rangle$ contributes at frequency $k-h$. Raising the highest retained pair produces an extra vector outside the input grid. Its exact Gram contribution is included separately, since overflows of different levels are orthogonal. Dropping these terms would treat the square of a compressed matrix as the compression of its square. The recorded **w** values are nonnegative physical angular frequencies, even integers up to 16. The negative-frequency coefficients are their complex conjugates. Each complex series is evaluated with the convention $e^{i w t}$.

## Period and delay

Use the same [reciprocal spring and clock](../HDBLAST_FOURTH_LEVEL_20261229/filter.md) with stiffness $U=40$, conformal angular frequency $\Omega=2\pi/T$, free delay $d$ and nominal area $\theta=3gT/2$, where $g$ here denotes the actuator coupling. At zero coupling the displacement during the command is $q_0=1-\cos(2\pi s)$ for $0\le s\le1$. The first-order field work is $\theta L_T(d)$ with

$$
 L_T(d)=-\int_0^1 \frac83\sin^4(\pi s)V'_0(d+Ts)\,ds .
$$

The derivative acts on the absolute time of free evolution. The sign follows by integrating the explicit time derivative of the interaction coefficient by parts. Both endpoint values of the free displacement vanish. For $x=wT/2$, multiply each free harmonic by

$$
 -iw\,e^{ix}\frac{\sin x}{x}
 \frac{4\pi^4}{(\pi^2-x^2)(4\pi^2-x^2)} .
$$

This transform follows by expanding the fourth power of the sine. Use the continuous limit at zero. Independently, the forced oscillator gives the coefficient $Z$ of $q'_f/\Omega+iq_f$ per unit nominal area immediately after the command,

$$
 Z=-\frac{4\Omega}{3U}\int_0^1 e^{-2\pi i s}(1-\cos 2\pi s)V_0(d+Ts)\,ds .
$$

The exact jump identity for the oscillator implies $L_T=U\,\mathrm{Im}\,Z$ at first order. The table gives all four work contributions, **L**, **q1** and **speed1** at zero delay. The last two are $\mathrm{Im}\,Z$ and $\mathrm{Re}\,Z$. The coefficient **residual2** is $U|Z|^2/2$ for the free mechanical energy left in motion and displacement. Recoil can leave the interaction engaged after the command.

The last four columns enclose $L_T$ and $|Z|$ over $0\le d\le0.16$, a comparison interval for both periods. Actual available time can be shorter. On each of 512 equal subintervals of length $h$, linear interpolation of a series with coefficients $a_w$ has error at most $h^2\sum w^2 |a_w|/8$. The distance from the origin to the interpolating complex segment gives the lower limit for $|Z|$ before subtracting that error. In particular, a positive lower estimate rules out a first-order reset even if the linear work crosses zero.

## Checks

Run **python3 -IB work.py** to replay the table. Append **--write** on a working copy to regenerate it. The standard-library check uses the derivative of the envelope and a direct retarded integral with 2,048 midpoint samples per frequency. It checks the work identity frequency by frequency and recovers all 24 immediate results for the two periods from the [earlier three-level moments](../HDBLAST_UNMEASURED_20261229/kick_moments.csv).

**python3 -IB work_source.py** uses NumPy to check synthetic controls. For each actual launch the function **rows(run, a, freqs)** takes joint amplitudes in the reference pair bases with the pump as first index. It compares all four components against independent coordinate quadrature at three free times. One additional Jacobi node per multiplet includes the boundary contribution to the second radial moment. The checks address algebra and numerical consistency. They do not bound roundoff, preparation errors or model dependence.
