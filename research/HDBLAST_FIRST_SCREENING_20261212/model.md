# What the charges do to the wave

In the proposed scenario a higher-dimensional event supplies an incident signal. We take that signal as given and follow a small region of the receiving shell. A rolling scalar amplifies a helical wave, the wave creates charged pairs and their motion changes the field. Opposite charges accelerate in opposite directions so their currents add. They retain their momenta when the electric field weakens.

## One projection and one passage

Use natural units and the [input definitions](input.md). Set $\epsilon=2\times10^{-25}$, $L=50$ micrometres, $M_4=2.435\times10^{18}$ GeV and $q=.303$. Then

$$
E_0=\sqrt{6\epsilon}M_4/L,\quad \Omega_0=\sqrt{qE_0},\quad
\lambda=L\Omega_0,\quad \mu=m/\Omega_0,\quad s=\lambda(t-t_*).
$$

Here $t$ is proper shell time divided by $L$, measured from contact, and primes denote $s$ derivatives. The trial mass is $m=.511$ MeV, giving $\Omega_0\simeq1.786$ MeV, $\mu\simeq.28612$ and $\lambda\simeq4.52541\times10^8$. Identifying this particle with a shell degree of freedom is an assumption. The field $0.1E_0$ is a comparison scale from [Cloud 7](https://doi.org/10.5281/zenodo.25136221).

Take $\alpha=a/a_*$ and $x,y$ the comoving magnetic and electric amplitudes divided by $a_*^2\sqrt\epsilon$. The physical projection is $E/E_0=y/\alpha^2$. The responding component of the $n=3$ mode obeys

$$
x'=\frac{3y}{a\lambda},\qquad
y'=\frac{Bu-3/a}{\lambda}x-\frac{J+J_b}{\alpha},\qquad
A'=\frac{y}{\alpha}.
$$

$A$ is momentum gained in units of $a_*\Omega_0$, starting at zero. An orthogonal component $x_2,y_2$ obeys the first two equations with zero current. Only the first projection sources particles. The model omits spatial variation, magnetic deflection, escape, collisions and other charged species. We stop when the first large positive pulse crosses zero or reaches a positive minimum. A subsequent passage through the same momenta would require occupied states and phases.

* **Primary calculation.** Start at contact with $x=\sqrt{10^{-35}}$, all other wave components zero, no charges and no reserve. This puts the whole seed density $10^{-60}$ into one magnetic component. The alternative split seed uses the original contact energies and aligns the response along the magnetic seed.
* **Delayed switch.** Retain the passive history to one of four wave densities, align the response with the electric field and keep the inherited reserve $Z_0$ as inert radiation. Start the charged sector empty and turn off the passive drain. This imposes a new state at the switch.
* **Small initial dip.** At contact $u=0$ so the magnetic curl initially drives $y$ negative. A separate [short integration](startup.py) resolving the first incident segment with no current gives minima near $-6.36\times10^{-27}$ and $-5.17\times10^{-27}$ and returns to zero at $s\simeq3.705,3.009$. The main step spans this transient. The source below acts only for $y>0$. Extending its magnitude to that negative prefix would give an exponent below $-10^{24}$. This local estimate cannot certify the initial state of a coherent quantum field.

## Particles and work

Let $dN$ count pairs so that its integral equals $q^2\alpha^3 n_{\rm pairs}/\Omega_0^3$ for physical pair number density $n_{\rm pairs}$. Use the mean spinor pair count in a locally constant electric field, with two spins. For a cohort born at $s_b$ with $y_b>0$,

$$
dN=\frac{q^2 y_b^2}{4\pi^3\alpha_b}
  \exp(-\pi\mu^2\alpha_b^2/y_b)\,e^{-z}\,dz\,ds_b,\qquad
\ell^2=y_b z/\pi,\quad z\ge0 .
$$

This follows by sweeping longitudinal canonical momentum at rate $A'$ with two spins per $(2\pi)^3$ of momentum space and integrating the transverse angle. At birth the longitudinal kinetic momentum is zero. Write $b=A-A_b$ and $\omega=\sqrt{b^2+\ell^2+\mu^2\alpha^2}$. Both members contribute to

$$
D=2\int\omega\,dN,\quad J=2\int\frac{b}{\omega}\,dN,\quad
M=2\int\frac{\mu^2\alpha}{\omega}\,dN .
$$

Let $C_b=2\int\omega_b\,dN$ be the cumulative birth cost, including transverse motion. Set $J_b=C_b'/A'$ for $y>0$ and zero otherwise. This current pays for creation. The conduction current $J$ pays for acceleration. With $W=(x^2+y^2+x_2^2+y_2^2)/2$, differentiation gives

$$
D'=A'(J+J_b)+\alpha'M,\qquad
(W+D)'=\frac{Bu}{\lambda}(xy+x_2y_2)+\alpha'M .
$$

The acceleration fraction is $\int J\,dA$ divided by the total field work $C_b+\int J\,dA$. The signed mass work $\int M\,d\alpha$ is separate. Multiply $W,D$ or either pressure by $\epsilon/\alpha^4$ for shell density units, or by $E_0^2/\alpha^4$ for physical units.

## A lower bound on the pressure difference

Let $P_L$ be pressure along the field and $P_T$ the pressure along either transverse axis. Average uniformly over the transverse angle. Then

$$
P_L=2\int\frac{b^2}{\omega}\,dN,\qquad
P_T=\int\frac{\ell^2}{\omega}\,dN,\qquad
D=P_L+2P_T+\alpha M .
$$

For an initially empty collisionless population and a nonincreasing radius, each cohort satisfies

$$
\frac{\ell^2+\mu^2\alpha^2}{\omega}
\le \sqrt{\ell^2+\mu^2\alpha^2}\le \omega_b .
$$

Thus $0\le D-P_L\le C_b$ and $2P_T\le D-P_L$. Together these imply

$$
\boxed{P_L-P_T\ \ge\ D-\tfrac32 C_b .}
$$

In both primary runs at the first zero after the peak the right side exceeds $0.99932D$. Even without resolving tiny transverse pressures, the energy account excludes an isotropic equilibrium stress in the patch. Many differently oriented patches could still have isotropic mean stress. Scattering, changing transverse momenta or initial particles would require revisiting the bound.

## Coupling to the contracting shell

Use the linearly interpolated incident signal $j(t)$ from the [passive calculation](input.md). The reflected flux responds locally. The source receives no updated trajectory. Use dots for $t$ derivatives, $v=\phi/.0012$, $V=.01272v^2(3-2v)$ and

$$
b_s=\frac{95[(10^6\phi)^2+.01]^{-.1}}{1+(10^6\phi/69)^2},
\quad F=j^2,\quad P=(j-b_su)^2 .
$$

Set $r=\epsilon(W+D+Z_0)/\alpha^4$, $\mathcal T=\epsilon\alpha M/\alpha^4$, $e=V+u^2/2+r$ and $G=\epsilon B(xy+x_2y_2)/\alpha^4$. Supply the mean pressure $(r-\mathcal T)/3$ to the background. With gap mass $m_g$,

$$
\begin{aligned}
\dot a&=aH,\qquad \dot\phi=u,\qquad
\dot u=2b_sj-(b_s^2+3H)u-V_\phi-G,\\
\dot H&=a^{-2}-2m_g/a^4-(1+e)(3u^2+4r-\mathcal T)-F-P,\\
\dot m_g&=-2a^4[(1+e+H)F-(1+e-H)P].
\end{aligned}
$$

These equations give $\dot r+H(4r-\mathcal T)=uG$. Project the initial mass at fixed $H$ as in [the inputs](input.md). The direct corrections of order $\epsilon$ to the large background terms are below binary64 resolution. The recorded integral of $-G/\epsilon$ measures a term along the computed path. The solver resolves feedback on the wave, without resolving a displacement of the gravitational trajectory or anisotropic geometry.

## Numerical method

The [solver](model.cpp) takes two classical Runge–Kutta half steps around a full kinetic step. It holds the small charged energy and mass derivative in the gravitational terms at their incoming values through both halves. For the kinetic step freeze the intermediate $\alpha$, set $d=\Delta s/\alpha$, solve for $v=(y_i+y_f)/2$ and set $\Delta A=dv$. For older cohorts use

$$
\bar J=2\int\frac{b_i+b_f}{\omega_i+\omega_f}\,dN .
$$

Use Gauss–Laguerre quadrature in $z$ for a new cohort of size $\Delta N$ evaluated at $v$. Place it halfway along the potential increment and use

$$
y_i-y_f=d\bar J+
\frac{2\Delta N}{v}\left\langle\sqrt{\mu^2\alpha^2+vz/\pi+(\Delta A/2)^2}\right\rangle .
$$

Omit the second term when there are no births. Multiplying by $v$ gives the energy gained by old and new particles at fixed radius, up to iteration and rounding. The birth part omits the last square under the root. Iterate at most eight times to a midpoint residual below $10^{-17}+2\times10^{-15}|v|$. Integrate mass work by trapezoids in $\alpha$. Track full-step energy, stress and junction residuals separately.

The main time step is 12 in $s$, with six transverse nodes. Before the first retained cohort while $y<.001$, use the smaller of 24 and twice the selected step. Omit cohorts with $2\Delta N<10^{-38}$. Check a smaller cutoff, more nodes and shorter steps separately. [run.py](run.py) locates the peak and first zero or positive minimum by cubic Hermite interpolation of $y/\alpha^2$ using endpoint slopes. Other columns, comparison times and sampled rows use linear interpolation. Tiny differences between an interpolated electric zero and the interpolated $y$ are expected. No-current controls stop once $y>.16$.
