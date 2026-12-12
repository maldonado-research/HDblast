# How the energy returns

The electric field of a growing wave creates oppositely charged particles. Their velocities point in opposite directions, so their currents add. When the field reaches zero these particles are still moving. They push it through zero. The reversed field now **slows** them, which transfers energy out of the particles. Since the rolling scalar still couples to the wave, it can receive that energy. Later the current itself changes sign, and some energy flows back into the particle population.

## What counts as energy returned?

Start at the first electric zero after the main positive peak in each [Cloud 8 primary run](https://doi.org/10.5281/zenodo.25137494). Use $D_0$ for the particle energy there. All wave and particle energies are densities scaled by $\alpha^4/E_0^2$. In the original shell units they contribute $\epsilon/\alpha^4$ times the values below. The radius ratio $\alpha=a/a_0$ still refers to contact. The local clock now starts at the zero, $s=\lambda(t-t_{\rm zero})$. Here $t$ is proper time divided by $L$, with

$$
\epsilon=2\times10^{-25},\quad L=50\,\mu{\rm m},\quad
E_0=\sqrt{6\epsilon}\,M_4/L,\quad M_4=2.435\times10^{18}\ {\rm GeV},\quad
q=.303,\quad \Omega_0=\sqrt{qE_0},\quad \lambda=L\Omega_0,\quad
\mu=(.511\,{\rm MeV})/\Omega_0 .
$$

A unit of $s$ is about $3.69\times10^{-22}$ seconds. The incoming oscillation, scale and assumed charged species are inputs to a model. The two pulses are related simulation cases.

For the $n=3$ projection the wave energy is $W=(x^2+y^2)/2$ and the physical electric field is $E/E_0=y/\alpha^2$. Primes denote $s$ derivatives. Use

$$
x'=\frac{3y}{a\lambda},\qquad
y'=\frac{Bu-3/a}{\lambda}x-\frac{J+J_b}{\alpha},\qquad
A'=\frac{y}{\alpha}.
$$

Here $A$ is the signed momentum impulse, continued from the positive pulse. For a cohort created at $A_b$, put $b=A-A_b$, transverse momentum squared $\ell^2$, and $\omega=\sqrt{b^2+\ell^2+\mu^2\alpha^2}$. Let $dC$ count both charges, twice the Cloud 8 pair measure. Then

$$
D=\int\omega\,dC,\quad J=\int\frac{b}{\omega}dC,\quad
M=\int\frac{\mu^2\alpha}{\omega}dC,\quad
P_L=\int\frac{b^2}{\omega}dC,\quad P_T=\int\frac{\ell^2}{2\omega}dC .
$$

The current $J_b$ pays the birth cost $C_b=\int \omega_b\,dC_{\rm new}$ through $A'J_b=C_b'$. It is negative on the negative pulse and vanishes at zero. Define three signed work integrals starting at zero,

$$
\mathcal R=-\int (J+J_b)dA,\qquad
\mathcal S=-\int\frac{Bu}{\lambda}xy\,ds,\qquad
\mathcal M=\int M\,d\alpha .
$$

The two identities which control interpretation are

$$
\boxed{\mathcal R = D_0-D+\mathcal M=\mathcal S+W-W_0 .}
$$

Thus positive $\mathcal R$ measures net electric work given back by the particles. $\mathcal S$ measures work received by the rolling scalar from the wave. It need not equal the change in scalar energy because incident and reflected fluxes and contraction also affect that energy. The signed mass work $\mathcal M$ accounts for the changing comoving particle mass. The separate stress check is $D=P_L+2P_T+\alpha M$.

## What happens on the second passage?

Retain every incoming birth label. When $A$ decreases past an earlier $A_b$, the sign of that cohort's longitudinal momentum changes. The spinor on that label can also traverse its avoided crossing a second time. With single-passage probabilities $P_1,P_2$, a uniform relative-phase average gives $P_1(1-P_2)+(1-P_1)P_2$. Relative to the first population, this is an increment $(1-2P_1)P_2$. The [spinor comparison](recross.md) shows how much the answer at a single momentum can depend on phase.

Use the local spinor mean pair number on the negative branch with $w=-y>0$ and $\ell^2=wz/\pi$. The incremental measure, including both members, is

$$
dC_{\rm new}=f\frac{q^2 w^2}{2\pi^3\alpha}
   \exp(-\pi\mu^2\alpha^2/w)e^{-z}\,dz\,ds .
$$

* **Primary.** Set $f=1-2P_1$ using $P_1=\exp[-\pi(\mu^2+\ell^2)/y_{\rm in}(A)]$. Interpolate the old positive birth field linearly between its stored potentials. Use zero prior occupation beyond those labels. For this small correction only, approximate the old birth radius ratio by one. The main evolution uses the actual radius. Throughout the old positive lobe the radius differs from one by less than .000015. Even allowing .99997, $f>.999$ here.
* **Dilute.** Set $f=1$, retaining new particles while dropping the correction for prior occupation.
* **Old population only.** Set $f=0$. Particles can reverse their motion but there are no more births. [An independent solver](legacy.md) integrates the original transverse distribution analytically for this case.

Since $P_1$ is small, the increment is positive. We can represent it by adding a cohort with positive weight. This accounting does not simulate coherent annihilation, polarization beyond the birth current, scattering or the creation of independent distinguishable particles at the same momentum. The [continuous bounds](return_bound.md) cover the specified ranges of $f$. A coherent current need not obey those bounds.

## How the initial data and dynamics are computed

The [extractor](extract.py) adds an output stream to the preceding solver and checks the regenerated peak, zero, threshold times and comparison samples. The birth arrays have one row per creation time, containing $A_b,y_b$ and the weight counting both charges, summed over six Gauss–Laguerre nodes. Reconstruct $\ell^2=y_b z/\pi$ with the corresponding positive weights. Start at the recorded interpolated potential, set $y=0$ exactly, and recalculate the particle moments. The original electric interpolation and linear interpolation of $y$ differ at the zero by less than $7\times10^{-12}$. The stored magnetic field and contact radius are retained. The initial gap mass is projected onto the junction constraint at fixed $H$.

The [classical shell equations](https://github.com/maldonado-research/HDblast/blob/050d588fefa7e63759f7666a0aed116429caa82d/research/HDBLAST_FIRST_SCREENING_20261212/model.md#coupling-to-the-contracting-shell) remain unchanged. Use the signed, linearly interpolated incident knots from the previous archive, recompute the reflected flux and include the work of the scalar only once. The emitter receives no updated signal. The shell geometry uses a mean pressure. Direct changes in the large background variables from these energies are below floating-point resolution. The wave response and the signed work terms remain measurable in the scaled variables.

[return.cpp](return.cpp) uses two classical fourth-order Runge–Kutta half steps around a full kinetic step. For the gravitational correction only, the incoming charged energy and mass derivative are held through both halves. At the intermediate radius, put $d=\Delta s/\alpha$, $v=(y_i+y_f)/2$ and $\Delta A=dv$. The electric loss from all previously stored cohorts is

$$
d\int\frac{b_i+b_f}{\omega_i+\omega_f}dC .
$$

For fresh weight at that step add $\int\sqrt{\mu^2\alpha^2+\ell^2+(\Delta A/2)^2}\,dC_{\rm new}/v$ to the signed loss. Evaluate the source at $w=-v$ and the midpoint potential. Multiplication by $v$ recovers the energy change at fixed radius. Separate the birth cost before accumulating the conduction work. The midpoint is solved to a residual below $10^{-17}+2\times10^{-15}|v|$. Omit a step's births when its dilute weight is below $10^{-38}$. Six transverse nodes and $\Delta s=12$ are the defaults. Trapezoids in $\alpha$ accumulate mass work.

The [driver](evolve.py) stops at the next electric zero. Cubic Hermite interpolation using signed field slopes locates the trough and zero. Ordinary cubic splines of the other quantities locate the total and incoming-population current zeros and interpolate the other readings. The first sign bracket of each observable is unique on the tested meshes. The continuous proof permits additional current extrema. Refining time and transverse integration, checking the cohort cutoff and repeating the earlier launch separately test numerical sensitivity. See [the results](results.md) for the comparisons.
