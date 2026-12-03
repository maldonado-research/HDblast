# What happens to the neutral oscillator on the return?

Near $\phi=0.03$ the potential minimum of a massive neutral field $\chi$ moves out and back again as the shell field $\phi$ crosses a narrow interval. At the first, upward crossing the neutral field starts at rest. The full calculation resolves that excitation, then retains the comoving action $J=a^3\rho_\chi/m$ and discards the phase. By the time the shell field comes back down, the oscillator has undergone trillions of cycles. Each possible phase at that return has the same incoming energy. This calculation asks which outcomes depend on it. [Live states and return brackets](../live/)

## The local equations

Use shell proper time $t$, $p=\dot\phi$, $v=\dot\chi$, and set $w=m\chi$. Within the drive, the neutral mass $m=7.6\times10^{12}$, the shell potential and the electromagnetic coefficient are constant. The center of the neutral potential is $\chi_{\min}=A b(x)$, where $x=(\phi-\phi_s)/d$, $d=6\times10^{-14}$, and $A=2\times10^{-15}$. The inherited smooth bump $b$ rises from 0 to 1 and returns to 0. Write $\alpha=mA=0.0152$, $L=md=0.456$, $s=mt$ and $u=w-\alpha b$. The local equations with the shell scale held constant during the brief crossing are

$$
 x_s=p/L,\qquad p_s=(\alpha/L)b'(x)u,\qquad w_s=v,\qquad v_s=-u.
$$

The shell field slows down or speeds up as energy is exchanged. The total $E=(p^2+u^2+v^2)/2$ is conserved. At return $x=1$, the measured shell velocity is negative and the incoming neutral radius is $R_0=\sqrt{2mJ/a^3}$. We take $(w,v)=R_0(\cos\theta,\sin\theta)$ at entry. The phase convention fixes both oscillator displacement and velocity. A phase grid is a sensitivity test. Assigning a probability distribution to the universe's phase would require additional information.

## A bound covering every phase

With $z=u+iv$, the equation $z_s=-iz-\alpha b'(x)x_s$ separates free rotation from motion of the potential minimum. The total variation of $b$ on any monotone part of the traversal is at most two. Consequently $\max(0,R_0-2\alpha)\le |z|\le R_0+2\alpha$. Conservation of $E$ then gives

$$
 |p|\ge p_*=\sqrt{p_0^2-4\alpha(R_0+\alpha)} .
$$

If this expression is positive, a first turn inside the layer is impossible. The trajectory therefore crosses in time at most $d/p_*$ and the use of monotone variation in the bound is justified. At fixed radius, when $R_0>2\alpha$ it also implies

$$
 (1-2\alpha/R_0)^2\le J_{\mathrm{out}}/J_{\mathrm{in}}\le (1+2\alpha/R_0)^2.
$$

One can retain changing geometry in this bound. In shell time the two velocity equations each acquire the term $-3H$ times the respective velocity. Assume $|H|\le h$ throughout this microscopic interval. For $T=2d/p_*$ define $\eta=3hT$, $N_0=\sqrt{p_0^2+R_0^2}$ and $R_+=(R_0+2\alpha)e^{\eta}$. On the monotone part of the interval up to time $T$, the energy equation gives $\sqrt{2E}\ge N_0e^{-\eta}$, and integrating the rotating neutral field gives

$$
 |z|\le R_+,\qquad |z|\ge R_- = \max(0,R_0-2\alpha-\eta R_+).
$$

Then $p_{\min}=\sqrt{N_0^2e^{-2\eta}-R_+^2}$. Whenever $p_{\min}>d/T$, there can be no turn, and exit must precede $T$. Including the change in $a^3$ bounds the outgoing action ratio between $e^{-\eta}(R_-/R_0)^2$ and $e^{\eta}(R_+/R_0)^2$. We evaluate this conditional bound at $h=1$ in shell time units and record the actual expansion rate at entry. The argument needs no assumption about which phase is present. Its hypotheses are the smooth single bump, kinetic and potential terms of this model, and the rate bound over this interval.

## A sharper bound from the timing of the second push

A fixed-speed approximation to the return gives a known displacement $K_0$ in the rotating oscillator plane. Put $\beta=L/|p_0|$. Starting at $x=1$, that displacement is
$$
 K_0=-\alpha\int_1^0 e^{i\beta(1-x)}\,db(x).
$$
The actual exit point in the rotating plane is $R_0 e^{i\theta}+K_0$ plus an error. To bound it, take $p_{\min}$ from the preceding section and $p_{\max}=\sqrt{N_0^2e^{2\eta}-R_-^2}$. Let $\delta$ be the larger of the absolute differences of $1/p_{\min}$ and $1/p_{\max}$ from $1/|p_0|$. At each field position the true rotation angle differs from $\beta(1-x)$ by at most $L\delta(1-x)$. Because the variation of the bump is symmetric, $\int_0^1(1-x)|db|=1$. The resulting error in the displacement is bounded by $\alpha L\delta+\eta R_+$. The second term accounts for the geometric damping.

For computation, multiply each exact bump increment by the phase factor at the midpoint of its position bin and sum. With $N=4096$ equal bins, this quadrature contributes at most $\alpha\beta/N$, since the bump has total variation two. If $\widehat K$ is the computed midpoint sum and $\epsilon$ is the sum of the three error terms, then for each entry phase the exit amplitude belongs to
$$
 \left[\max\big(0,|R_0e^{i\theta}+\widehat K|-\epsilon\big),
             |R_0e^{i\theta}+\widehat K|+\epsilon\right].
$$
Squaring and including the bounded change of $a^3$ converts this into bounds on $J_{\rm out}/J_{\rm in}$. The analytic estimates concern the specified entry state and discretization of the integral. They do not enclose uncertainty in the cosmological model or the numerical shell initial data.

On the finest grid $\widehat K\simeq-0.00992386+0.00816081i$ and $\epsilon<0.000784$. **Every phase gives an action ratio between 0.4926 and 1.6852** at the reported entry state under the rate condition above (limits rounded outward). At the phase aligned with this impulse, about 2.4534 radians, the bound guarantees an increase of at least 59.7%. At the opposite phase the outgoing action is at most 54.2% of the incoming value. Evaluating the same upper and lower bounds as functions of phase certifies an increase across 52.5% of the phase circle and a decrease across 43.5% (both rounded down). Their sum exceeds 96% of the angular domain. These fractions describe interval lengths, and attributing actual probabilities to them would require a model for the incoming phase. These inequalities establish both the survival of some neutral excitation and the dependence of its amount on the incoming phase.

## Numerical checks

We integrate across the layer in $x$, using the conserved energy to reconstruct the sign-known $p$ at every stage. The calculation advances both neutral coordinates and the elapsed time, with 256 and 512 position steps. A second solver integrates four time-dependent equations, evolves $p$ explicitly and locates the exit as an event. It checks eight phases across the return cycle and also checks the unique unexcited forward crossing. The forward-passage result is compared against the fully coupled parent run's nonzero neutral action and outgoing scalar speed. The return calculation reports the range on a uniformly spaced angular grid and the conservative analytic limits separately. [Calculation](check.py) · [Numerical results](results.json)
