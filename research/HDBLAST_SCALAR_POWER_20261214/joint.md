# Changing the pulse and the shell together

**Lengthening the input fails if the response is held fixed.** [The energy proof](stretch.md) gives that result for stretches between 2 and 30 before the first echo, including values between the numerical examples. Here we change the response as well. We find six examples that cross the barrier, expand, and have over 94% of the incident squared norm below a trial angular frequency of $M_5$ at the fitted length.

## How to retain the ability to climb

Write $s$ for the dimensionless stretch. At fixed incoming squared norm set

$$
 j_s(t)=s^{-1/2}j(t/s),\qquad D_s=sD,\qquad
 b_s(\phi)=s^{-1/2} b(\phi/s),\qquad Z_s=1/s .
$$

$D$ is the field value of the crest, $b$ the port and $Z$ the channel impedance, originally one. The barrier height stays fixed. On the ascent $V_s(\phi)=V(\phi/s)$. After the crest use the same width of the join and the same $m=.02$ descent in the shifted coordinate $\phi-D_s$. Keep the dimensionless delay and reflection amplitude unchanged. The drag activates through the join as before.

Here is the reason for rescaling the receiver. Ignore expansion and delay returns during the first climb. If $\phi(t)$ solves the original equation then $\phi_s(t)=s\phi(t/s)$ has the same velocity at corresponding times and an acceleration divided by $s$. Each force scales by that same factor,

$$
 2b_s j_s,\quad b_s^2 u,\quad V_s'(\phi_s),\quad Z_s u .
$$

Even the returned amplitude $j_s-b_s u$ is the old amplitude divided by $\sqrt s$. Its integrated squared norm is unchanged over corresponding intervals. This is an exact transformation **only for the restricted ascent**. The full problem includes expansion, gravity, delayed reflections and a different continuation beyond the crest. It has to be solved again.

## What survives the complete calculation

[The implementation](retime.py) changes all four quantities. It integrates the drive on the new proper-time knots and recomputes the delayed history in conformal time. In [the matching solver](match.py) the channel energy uses $Z_s$ multiplying the net quadratic flux and the accumulated outgoing energy. The delayed **amplitude** recursion is unchanged. The two resolutions agree on the 12 [matching slices](retimed.csv) to within the specified tolerance. For the late part use the [same GR comparison](method.md) with the shifted crest. Calibrate $L$ afresh for each input at the later match, using minimal initial fluctuations and $x_i=5$.

| Stretch | Drag $g$ | Fitted $L$ in m | Energy below $M_5$ for input 0 | Input 1 | $n_s$ | $r_{\rm vac}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | .30 | $3.175\times10^{-30}$ | 94.35% | 94.96% | .97932 | .000212 |
| 6 | .10 | $1.686\times10^{-30}$ | 94.03% | 94.75% | .98214 | .001967 |
| 8 | .30 | $3.175\times10^{-30}$ | 99.55% | 98.67% | .97932 | .000212 |

The Fourier test uses $f(sM_5L)$ from the [frequency inventory](inventory.md). Fractions concern the prescribed drive, with the entire drive used in the evolution. We have not cut the high-frequency tail out of a trajectory. A strict band limit and exact causal onset cannot both hold for a nonzero pulse. The 90% comparison is a sensitivity test. These choices were selected after exploration, so no success rate or probability follows. In particular, the same rescaling did not always yield a sustained bounce in preliminary trials.

[The full results](joint.csv) show a useful degeneracy. At $g=.30$ the four- and eight-fold stretches change the implied curvature by about two orders of magnitude for input 0. Yet the fitted $L$, tilt and tensor ratio are nearly identical. A long phase of scalar evolution can lose sensitivity to the launch. A successful fit to local fluctuations alone cannot identify the pulse that started it.

## A different frequency problem remains

The temporal bandwidth of the incoming homogeneous pulse is distinct from the spatial wavelengths of the fluctuations. If the observed pivot mode had to exist as a freely specified fluctuation of this shell at the minimum, then

$$
 \frac{p_{\rm bounce}}{M_5}
 =\frac{k_* c}{H_0\sqrt K\,a_b\,\ell^{2/3}}
 \ge\frac{k_* c}{H_0\sqrt K\,a_{\rm contact}\,\ell^{2/3}} .
$$

The right-hand side exceeds $6\times10^{14}$ throughout the 48 original calibration rows. The [joint cases](joint.csv) have extremely small $K$ as well. Sending the pivot back to the bounce would extrapolate it far beyond this candidate bulk scale. The stochastic calculation initializes modes much later, at finite $x_i$, when $\kappa_i<1$ in all primary examples. It still needs a physical reason for the assumed state on each of those slices. This is a version of the trans-Planckian issue. The comparison does not impose a universal cutoff on a classical field.

A full proposal needs a higher-dimensional source solution that supplies the broadened pulse and a microscopic mechanism tying the barrier, port and impedance together. None of those changes follows from the original boundary data alone.
