# Does pressure in the source change the echo?

**The switch gave the same two answers in this test. The strength of the returning signal changed.** With one end of the channel held fixed, allowing its length to follow the source radius increased outgoing power at the last sampled instant by 3.24%. The total energy radiated by that time changed by about 0.00051%. A change in power at a single time can give a misleading impression of the change in total energy.

This is an exploratory calculation following the [short-channel experiment](../HDBLAST_AUTONOMOUS_SWITCH_20261212/short.md). The [archived edition](https://doi.org/10.5281/zenodo.25113503) covers the earlier model with a fixed material length. This follow-up is separate. The [first-echo study in the Unified Theory of Everything project](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/4b3634bcc69d9ce9dd762ee16cc5ea5ebf527c6a/checkpoint_2026_12_12/first_echo/00_READ_FIRST.md) drew attention to how material pressure affects the clock of a wave. The [archived first-echo report](https://doi.org/10.5281/zenodo.25113578) places a reservoir on the receiving shell. This test puts the reservoir inside each emitting source, with a different action and a much shorter interval.

## One launch and two choices of material

In the five-dimensional shell model, a wave travels from a vibrating source to a contracting shell. The shell returns some energy. A switch inside the source changes how much of the wave enters an internal channel. The wave can travel to the far end and return while the switch is in motion. The mirror at the far end either holds the displacement fixed or leaves it free. Both ends reflect all incident power in the local frame.

Retain the lower launch $f=-1.134765625$, dual interaction $\eta=+1$, initial kinetic energy $K_0=0.002$ per source per unit solid angle and internal length $L=0.0015$ at launch. Compare a channel of fixed length with one whose length is proportional to the source radius. The same donor proper time $s=2Z_f$ ends each run. The table uses [8,192 steps](results.json) in dimensionless units.

| Far end | Channel | Switch exit | Reversals | Final outgoing power | Total emitted energy |
| --- | --- | --- | ---: | ---: | ---: |
| Fixed | Constant length | Closed at 0.01101277 | 2 | 0.42403 | 0.50896225 |
| Fixed | Follows radius | Closed at 0.01101188 | 2 | 0.43778 | 0.50896483 |
| Free | Constant length | Open at 0.01580660 | 5 | 1.04709 | 0.51257557 |
| Free | Follows radius | Open at 0.01580613 | 5 | 1.04796 | 0.51257664 |

All four sources still send out power at the cut. Closure disconnects the original oscillators. An echo can reach the shell even after that disconnection. We do not evolve a shell with zero incident power from any of these cuts. Under the second material law the first echo is possible at donor time 0.00854142, slightly earlier than 0.00854181 for fixed length.

## Derive the clock and pressure together

Let $R$ be the donor radius, $R_0$ its initial value and $A=(R/R_0)^p$, with $p=0$ or $1$. Fix the material coordinate $0\le\xi\le L$, set $ds=N\,d\lambda$ and write the internal wave action per unit solid angle as

$$
S_Y=\frac12\int d\lambda\,d\xi\left[\frac A N Y_\lambda^2-\frac N A Y_\xi^2\right].
$$

Keep the [same endpoint interaction](../HDBLAST_AUTONOMOUS_SWITCH_20261212/line.md) $(hD+\kappa Y)X_\lambda$, with no additional dependence on volume or lapse. Other source stores retain zero tangential pressure. With $\Pi=A Y_s$, variation with respect to $N$ and to volume $R^3$ gives

$$
H_Y=\frac1{2A}\int_0^L(\Pi^2+Y_\xi^2)\,d\xi,\qquad
p_Y=-\left.\frac{\partial H_Y}{\partial R^3}\right|_{\Pi,Y}=\frac{p H_Y}{3R^3}.
$$

Here $H_Y$ is energy in the internal line and $p_Y$ is surface pressure. The free wave sees the clock $d\theta=ds/A$. These two consequences of stretching must be applied together. For $p=1$ the ratio of pressure to density is one third. This does not establish thermalization.

With $\sigma=-1$ for fixed displacement and $+1$ for a free end, write $I,T$ for incoming and outgoing time derivatives in the internal channel. Before the first possible echo set $I=0$. Subsequently use

$$
\theta(s)-\theta(s_e)=2L,\qquad
I(s)=\sigma\frac{A(s_e)}{A(s)}T(s_e),\qquad T=I+\kappa w .
$$

The last equality follows from $Y_\xi=-A\kappa w$ at the endpoint. For $v=dR/ds$,

$$
\frac{dH_Y}{ds}=T^2-I^2-\frac{p v}{R}H_Y,\qquad
A(s)H_Y(s)=\int_{\max(0,\theta-2L)}^\theta (A T)^2\,d\theta' .
$$

The first equation integrates power and compression work. The second measures the energy carried in the last round trip. After closure, $T=U$ and $S=-I$ in the [original notation](../HDBLAST_AUTONOMOUS_SWITCH_20261212/line.md). Thus, once $s_e$ is after closure, the incoming power $Q=U^2$ and departing power $P=S^2$ at the donor obey

$$
A(s)^2 P(s)=A(s_e)^2 Q(s_e).
$$

The two times are separated by an internal round trip. Comparing power at a common endpoint includes both a change of clock and a change in the incoming signal from the coupled evolution. The 3.24% difference cannot be attributed to the stretch factor alone. At the last point of the fine fixed-end run, the factor $[A(s_e)/A(s)]^2$ is about 1.001196. The time $s_e$ changes from 0.01362543 to 0.01363033. The earlier input power also changes as the signals and geometry evolve together.

## Include the pressure in gravity

Use the [source junction equations](../HDBLAST_RETURN_FEEDBACK_20261212/donor.md) with $\beta_i^2=1+R^2+v^2$, $\beta_g=\beta_i-2E/R^2$, $B_\pm=\beta_g\pm v$ and $\mu_d=4E(\beta_i-E/R^2)$. Here $E$ includes every source store. The pressure contributes $6p_Y$ to the temporal Israel jump. The energy and acceleration equations become

$$
E'=Q-P-pvH_Y/R,\quad
v'=-R-\frac{2E\beta_i}{R^3}-\frac{\beta_i(P+Q)}E+
\frac{pH_Y\beta_i\beta_g}{RE}.
$$

A consistency check follows by differentiating the mass,

$$
\mu_d'/4=\beta_g E'+\frac{Ev}{\beta_i}(v'+R)+\frac{2E^2v}{R^3}
=Q B_- - P B_+ .
$$

The pressure terms cancel in this identity. Leaving out either new term gives a spurious change in the mass. For the rapidity variable $\alpha=\operatorname{asinh}(v/\sqrt{1+R^2})-\log(E/E_0)$ the corresponding addition to $\alpha'$ is $pH_Y B_+/(RE)$. The [earlier bound on echo timing](../HDBLAST_AUTONOMOUS_SWITCH_20261212/finite.md) used a pressureless donor and a different travel clock. Extending that bound to this case would require a new argument.

## Reproduce

Use Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and GNU patch. From this directory run

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B check.py --output /tmp/donor-pressure.json
~~~

[check.py](check.py) verifies the [original solver](../HDBLAST_AUTONOMOUS_SWITCH_20261212/switch.py), input hashes and original mirror data. It applies [the equation changes](stretch.patch) to a temporary copy and checks the resulting source hash before running. The archived solver remains unchanged. The program repeats the four cases at 2,048, 4,096 and 8,192 steps, recovers the fixed-length controls, and checks the pre-echo histories, energy, work, delayed transmission and exit events.

In the fixed-end runs the increase in endpoint power was 3.244%, 3.243% and 3.243% in order of increasing resolution. The corresponding relative changes in emitted energy were 0.000506%, 0.000506% and 0.000507%. The free-end power differences were less stable, about 0.060%, 0.107% and 0.083%. These are numerical comparisons for one launch, with no inferred population statistics or empirical significance. On the fine grid the internal energy integral agreed with the power equation within $7.2\times10^{-9}$ in absolute model units. The integral and power comparisons share the same wave solver. Neither material law has been established for a cosmological source.

For related work on returning radiation, [Langlois and Sorbo](https://arxiv.org/abs/hep-th/0306281) follow gravitons in a five-dimensional bulk. [Tufarelli, Kim and Ciccarello](https://arxiv.org/abs/1312.3920) study the dependence on delay and phase for an emitter near a mirror. [Aranda-Lozano et al.](https://arxiv.org/abs/2611.13465) consider repeated light emission and reabsorption in a cavity. These provide context for propagation and memory. Their systems do not establish the donor matter action or a cosmological origin.
