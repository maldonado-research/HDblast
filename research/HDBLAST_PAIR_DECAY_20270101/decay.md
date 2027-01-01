# How a pair decay distributes energy over directions

[Study](README.md) · [Calculation](decay.py) · [Numerical results](decay.csv)

**A parent at rest can emit daughters with different normal speeds.** Their tangential momenta cancel in every decay. The wall takes the recoil from both normal momenta. With Neumann boundary conditions the energy-weighted mean normal speed is about $0.5764$. The density of crossing energy stays positive down to grazing incidence, giving an infinite inverse-speed moment. A positive Robin coefficient makes this moment finite.

## The decay rate into one side

Use a flat, stationary wall at $z=0$ with the gap at $z>0$. Take a canonical scalar $S$ of mass $m$ on the wall, initially at rest, coupled through $g S\phi^2/2$ to one massless bulk scalar in the vacuum. Here $m$ denotes the parent mass and $g$ is dimensionless in natural units. Use the tree approximation, a continuous normal spectrum and no incident $\phi$ wave. Energy and all three tangential momentum components are conserved.

For the inward derivative condition $\partial_z\phi=\kappa\phi$, $\kappa\ge0$, modes normalized to $\delta(p-p')$ are

$$
 u_p(z)=\sqrt{2/\pi}\,\frac{p\cos(pz)+\kappa\sin(pz)}
                              {\sqrt{p^2+\kappa^2}},\qquad p>0 .
$$

There is no decaying bound mode for this sign. Each mode represents a single scattering channel on the half-line. Its wall value enters the amplitude for reaching the outgoing asymptotic channel, up to a phase. There is no further probability of choosing a side. With $h=\kappa/m$ define $F_h(x)=x^2/(x^2+h^2)$ and $F_0=1$. Then $|u_p(0)|^2=(2/\pi) F_h(p/m)$.

The continuum rate, including the identical-particle divisor, is

$$
 \Gamma_h=\frac{g^2}{2m\,2!}\int
 (2\pi)^4\delta^3(\mathbf k_1+\mathbf k_2)\delta(m-E_1-E_2)
 \prod_{i=1}^2
 \frac{d^3\mathbf k_i\,dp_i\,|u_{p_i}(0)|^2}{(2\pi)^3\,2E_i},
 \qquad E_i^2=|\mathbf k_i|^2+p_i^2 .
$$

Write $x=p_1/m$, $y=p_2/m$, $e=E_1/m$ and $k=|\mathbf k_1|/m$. Allowed pairs lie in $D=\{x,y\ge0,\ x+y\le1\}$ with

$$
 e=\frac{1+x^2-y^2}{2},\qquad
 k=\frac12\sqrt{[1-(x+y)^2][1-(x-y)^2]} .
$$

The derivative of the dimensionless energy sum with respect to $k$ on shell is $k/[e(1-e)]$. Thus the radial phase space $k^2dk$ leaves a single power of $k$ after including the daughter energy denominators. The result is

$$
 Z_h=\int_D k F_h(x) F_h(y)\,dx\,dy,\qquad
 \Gamma_h=\frac{g^2m}{4\pi^3}\,Z_h .
$$

Setting $u=x+y$, $v=x-y$ puts the Neumann integral on $|v|\le u\le1$. By symmetry $Z_0=\tfrac14(\int_0^1\sqrt{1-u^2}\,du)^2=\pi^2/64$, so $\Gamma_0=g^2m/(256\pi)$. At large $h$ the same integral with an extra $x^2y^2=(u^2-v^2)^2/16$ gives $Z_\infty=\lim h^4 Z_h=Z_0/128$. In formulas for **conditional** distributions use $F_\infty(x)=x^2$ with this scaled normalization. The width itself vanishes as $\Gamma_0/(128h^4)$ at fixed coupling. An exactly Dirichlet wall has zero decay rate through this vertex.

## From pairs to a crossing law

To sample a unit of emitted energy, draw a pair with weight $kF_h(x)F_h(y)/Z_h$ and choose daughter one with probability $e$, daughter two with probability $1-e$. This gives every bounded test function $b$ the average

$$
 \mathbb E b(\mu)=\frac{2}{Z_h}\int_D k F_h(x)F_h(y)
       \,e\, b(x/e)\,dx\,dy .
$$

The factor two uses exchange symmetry. In particular $\mathbb E 1=1$ and $\mathbb E\mu$ equals the **pair** average of $x+y$. Each daughter eventually crosses a nearby parallel plane once in free flight. The energy measure already counts the crossing, so multiplying by another $\mu$ would change the law.

Put $s=\sqrt{1-\mu^2}$, $x=\mu e$ and $y=\sqrt{(1-e)^2-s^2e^2}$. Since $k=es$ and $dx\,dy=(e/y)\,de\,d\mu$, the density per unit normal speed is

$$
 \boxed{\displaystyle
 \rho_h(\mu)=\frac{2s}{Z_h} I_h(s),\qquad
 I_h(s)=\int_0^{1/(1+s)}
       e^3 F_h(\mu e)\frac{F_h(y)}{y}\,de .}
$$

Tangential orientation is uniform on the two-sphere. The two particles' orientations are opposite. An unweighted particle count would omit the factor $2e$ and generally give a different mean normal speed.

## Which rays determine the local stress?

The grazing limit is

$$
 \rho_0(\mu)=A_0+O(\mu^2),\qquad
 A_0=\frac{4}{35 Z_0}=\frac{256}{35\pi^2},
 \qquad
 \rho_h(\mu)=A_h\mu^2+O_h(\mu^4)\quad(h>0),
$$

$$
 A_h=\frac{2d_h}{Z_h}\int_0^1
 \left(\frac{1-y^2}{2}\right)^5 F_h(y)\,dy,\qquad
 d_h=h^{-2},\quad d_\infty=1 .
$$

Indeed $de/y=-dy/(1-\mu^2e)$ is regular at grazing. At $\mu=0$, $e=(1-y^2)/2$. The Neumann integral uses $e^3$ and the Robin case gains $d_h\mu^2 e^2$ from the first daughter. The expansion at positive $h$ is nonuniform as $h$ decreases.

For a steady outward crossing power $J$ per unit area, let $M=\mathbb E\mu$, $G=\mathbb E(1/\mu)$ and $S=\mathbb E[(1-\mu)^2/(1+\mu)]$. In a free-streaming particle description the outgoing energy density is $JG$, the normal flux $J$, the normal pressure $JM$ and each tangential pressure $J(G-M)/3$. The inverse speed comes from the time particles spend in a thin layer. Thus a finite width and a finite recoil can coexist with a divergent energy density. The divergence for $h=0$ concerns the continuum kinetic trace at the emitting plane. For a source of age $T$, only $\mu\ge z/T$ can have reached a fixed $z>0$. The kinetic argument does not compute the microscopic field stress at the interaction vertex.

The approach to Neumann obeys

$$
 \frac{\Gamma_h}{\Gamma_0}=1-\frac{64}{3\pi}h+o(h),
 \qquad G_h=A_0\log(1/h)+O(1).
$$

To see the first relation, $1-F_h(x)=h^2/(x^2+h^2)$ has integral $\sim\pi h/2$ on the positive unit interval. Each axis contributes this factor times $\int_0^1 k(0,y)\,dy=1/3$, with overlap $O(h^2)$. For the second, use
$Z_h G_h=2\int_0^1 x\,dx/(x^2+h^2)\int_0^{1-x} k e^2 F_h(y)\,dy$.
The inner integral is $2/35+O(x+h)$ since $0\le e-k\le x$ and the boundary suppression removes $O(h)$ weight. Only the constant contributes a growing logarithm.

## Almost normal emission and the soft partner

For a small opening angle, $s$ is the sine of that angle. The endpoint expansion at fixed boundary condition is

$$
 \begin{aligned}
 I_0(s)&=\log(2/s)-11/6+5s^2\log(1/s)+O(s^2),\\
 I_h(s)&=C_h-\frac{d_h F_h(1)}2 s^2\log(1/s)+O_h(s^2),
 \qquad h>0,\\
 C_h&=\int_0^1 e^3 F_h(e)\frac{F_h(1-e)}{1-e}\,de .
 \end{aligned}
$$

In particular $C_\infty=1/42$. At positive $h$ the energy fraction in a narrow cone of half-angle $\theta$ is asymptotic to $2 C_h\theta^3/(3Z_h)$. For Neumann it is asymptotic to $2\theta^3\log(1/\theta)/(3Z_0)$. Neither law has a point mass at the normal. The [finite sphere](symmetry.md) can have one.

The logarithm comes from a hard daughter paired with a soft one. Set $r=(1-e)/e$, so $e=1/(1+r)$ and $y=e\sqrt{r^2-s^2}$. Then

$$
 I_h=\int_s^\infty
 \frac{e^4 F_h(\mu e)F_h(y)}{\sqrt{r^2-s^2}}\,dr .
$$

At $h=0$, subtract the indicator of $r<1$ from $(1+r)^{-4}$. The indicator integrates to $\operatorname{arcosh}(1/s)$. The remainder tends to $\int_0^\infty[(1+r)^{-4}-\mathbf{1}_{r<1}]\,dr/r=-11/6$ by partial fractions. On $s\le r\le1$, the linear term $-4r$ integrates against the kernel with an $O(s^2)$ change, and $10r^2$ produces $5s^2\log(1/s)$. Higher powers and the far tail change the integral by $O(s^2)$. For $h>0$, the integrand near zero is $\sqrt{r^2-s^2}$ times a smooth function of $r,s^2$ with constant term $d_hF_h(1)$. Integrating that square root gives the remaining subleading logarithm. Replacing the smooth factor by its constant there affects the **change** from $s=0$ by $O_h(s^2)$.

## Moments and independent checks

| $h$ | $\Gamma_h/\Gamma_0$ | $M$ | $G$ | $S$ |
|---:|---:|---:|---:|---:|
| 0 | 1 | 0.576404956 | $\infty$ | 0.214586899 |
| 0.01 | 0.934417748 | 0.588833578 | 3.253637467 | 0.197730517 |
| 0.1 | 0.509873844 | 0.662068016 | 1.929417340 | 0.123894403 |
| 1 | 0.005639465 | 0.790246184 | 1.381935398 | 0.049414019 |
| $\infty$ | 0 in the limit | 0.803045816 | 1.350577054 | 0.044663383 |

At $h=1$, each unit of emitted energy carries more normal momentum than at $h=0$, while the rate at fixed coupling drops by a factor of about 177. Conditioning on successful conversion hides that cost.

Run **python3 -IB decay.py** beside [decay.csv](decay.csv) to verify the table. An optional new filename writes a fresh CSV. The last row uses scaled $Z_\infty$ and $C_\infty$ and the limiting conditional moments. At $h=0$ the inverse moment is assigned its analytic divergence.

One integration uses $x+y=\sin a$ and $x-y=\sin b$ on the ordered half of the momentum triangle. Another uses the two angles directly. For the second daughter's normal speed $\nu$ put $t=\sqrt{1-\nu^2}$. Equal tangential magnitudes imply $e=t/(s+t)$ and $1-e=s/(s+t)$. The Jacobian $|\partial(x,y)/\partial(\mu,\nu)|=(s+t)^{-2}$ gives the pair measure before spectral factors as $st\,d\mu\,d\nu/(s+t)^3$. For both methods one angle is integrated from zero to the other to handle the common endpoint. The checks include $Z_0 M_0=4/45$ and $Z_\infty M_\infty=32/33075$, obtained by inserting $u=x+y$ into the width integrals and integrating $u$ first.

Using 192 Gauss–Legendre nodes per variable, both calculations agree within $10^{-11}$ relative error for the finite quantities. Halving the angular quadrature order passes the same tolerance. A third check integrates $\rho_h$ itself with $r=s\cosh w$ and tests normalization to $10^{-11}$. The script checks the grazing coefficient at $\mu=10^{-7}$ and extracts the coefficient of $s^2\log(1/s)$ by differencing at $s$ and $s/4$ after removing the leading term and dividing by $s^2$. The logarithmic coefficients agree within $2\times10^{-5}$ relative error. These are numerical consistency checks.
