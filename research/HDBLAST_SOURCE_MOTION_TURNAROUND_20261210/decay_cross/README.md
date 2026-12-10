# Finite-pulse decay and bounds on the expanding radiation era

Expanding radiation can persist much longer in the model if the vacuum-like component decays gradually. This check starts with the two finite emitted pulses, closes the prescribed emission, and follows $\dot V=-\Gamma V$ and $\dot r=\Gamma V-4Hr$, with $r$ the ordinary radiation density. The bulk gap mass $\mu$ stays constant. A second comparison uses the endpoint of each pulse with decay already active during absorption. Times run from the end of emission in all postpulse comparisons. The origin and decay of vacuum-like matter are constitutive assumptions. No temperatures or observed cosmic times are inferred. [Integrated records](results.json) · [Executable](check.py)

## Independent evolution

We reconstruct the receiver density algebraically at every step of a two-variable wall integration. Write $X=\ln a$, $D=H^2+a^{-2}-\mu/a^4$, $e=D/[1+\sqrt{1+D}]$ and $r=e-V_0\exp(-\Gamma t)$. The wall equations in proper time are $\dot X=H$ and $\dot H=a^{-2}-4(1+e)r-2\mu/a^4$. We integrate with the clock $\ln(1+t)$, and independently integrate the logarithm of the comoving radiation budget $C=a^4r$ using $\dot C=\Gamma V a^4$. The two evaluations of $\ln C$ agree throughout the sampled intervals. The matched emitting surface keeps moving in the calculation. Its rest energy stays constant, its speed stays inward and its horizon gap is evolved logarithmically along the ray arriving at the wall. The original-energy case approaches its horizon closely, with positive separation on the sampled cuts.

| Initial matter at the pulse tail | Intrinsic rates tested | Slow case | Middle rate | Fast case |
| --- | --- | --- | --- | --- |
| Short pulse, 80% deposited into the vacuum-like component | 0.05, 0.07, 0.10 | Bounces and expands through radiation dominance | Turns back before material radiation dominance | Contracts to the diagnostic cut |
| Original-energy calibrated source, central preparation | 0.012, 0.015, 0.020 | Bounces and expands through radiation dominance | Turns back before material radiation dominance | Contracts to the diagnostic cut |

For the short pulse with slow decay, the receiver bounces at time 1.62422, radiation first equals vacuum at 139.148, and the material is 99% radiation by 285.698. At 300 the radius is $1.89557\times10^7$. The fastest comparison ends at radius $0.8a_{\rm tail}$ for this preparation and $0.92a_{\rm tail}$ for the original-energy preparation. Conclusions about those fast runs stop at their registered cuts.

## A lower bound on expansion while radiation controls the Friedmann equation

Take an expanding late cut with radius $a_*$, total density $e_*=r_*+V_*$, $C_*=r_*a_*^4$, and $H_b=\sqrt{e_*(2+e_*)+\mu/a_*^4}$. While expansion continues, $e$ decreases since $\dot e=-4Hr$, and $C$ increases. This gives $H\le H_b$. If $4H_b<\Gamma$, then $V/r$ decreases since $(r/V)^{\cdot}=\Gamma+(\Gamma-4H)r/V$.

The Friedmann constraint gives $\dot a^2\ge(2C_*+\mu)/a^2-1$. A first maximum below $L=\sqrt{2C_*+\mu}$ is therefore impossible. Every radius below $L$ between the initial cut and $L$ is reached in finite proper time because the lower bound on the speed is positive over each closed subinterval. Up to $a_{\rm cert}=0.1\sqrt{2C_*}$,

$$
1-0.01\le\frac{H^2}{2r}\le
1+\frac{V_*}{r_*}+\frac{e_*}{2}\left(1+\frac{V_*}{r_*}\right)+\frac{\mu}{2C_*}.
$$

The negative correction is the spatial curvature term with magnitude $1/(2ra^2)\le a^2/(2C_*)$. The upper bound sums the vacuum-like, high-density quadratic and bulk-mass corrections. The storage fractions and decay rates set how long this condition holds. The theorem certifies a continuous interval in radius, including times beyond the integration endpoint.

| Finite-pulse slow run | Starting time | Minimum material radiation share | Guaranteed additional expansion while $H^2/(2r)$ is within 1% of one |
| --- | ---: | ---: | ---: |
| Short pulse | 300 | 99.41% | 8.6589 e-folds (factor above 5,760) |
| Original-energy preparation | 1,500 | 99.88% | 16.0323 e-folds (factor above 9.17 million) |

An e-fold is an increase of one in $\ln a$. Both numbers measure expansion *after the indicated late cut*. The wall can expand substantially before this while the vacuum-like component is important.

## Why a later maximum still occurs

The same closed geometry provides an upper bound on the eventual maximum radius. Since $Va^4\le V_*a_*^4\exp[-(\Gamma-4H_b)(t-t_*)]$ and $(ea^4)^{\cdot}=4HVa^4$, integration gives

$$
ea^4\le K=C_*+\frac{\Gamma}{\Gamma-4H_b}V_*a_*^4 .
$$

For $a\ge L$, the Friedmann constraint then gives $a^2\le 2K+\mu+K^2/L^4$. Set $U=\sqrt{2K+\mu+K^2/L^4}$. All accessible radii satisfy $a\le U$. At these late cuts $k=V_*/r_*<1$. The acceleration equation is $\ddot a/a=2V-2r+(V+r)(V-3r)-\mu/a^4$. During expansion this gives $\ddot a\le-2(1-k)C_*/U^3<0$. The strictly negative constant guarantees a first maximum in finite time, with radius in $[L,U]$. In the short-pulse case the time-500 cut places that radius between $1.0962479\times10^{12}$ and $1.0962488\times10^{12}$ (rounded outward). For the original-energy run the time-1,500 cut places it between $1.44470\times10^{19}$ and $1.44573\times10^{19}$. The formulas are analytic. Their displayed radius ranges use numerically calculated late-cut states.

The initially ordered shells stay distinct on this future expanding interval. The recoiling source keeps falling while the receiver moves outward. In a static gap, an infalling timelike source launched above its horizon stays exterior at every finite outgoing coordinate. The equation for $\ln(R-R_h)$ in the executable has a finite right hand side there. The receiver’s outgoing coordinate stays finite on each of the finite proper-time intervals above.

## Reproduce

Use the two freshly regenerated pulse records as inputs to the script. The optional third input triggers comparisons with the runs where intrinsic decay is active during reception.

```sh
python -I -B check.py --independent ../independent/results.json --calibrated ../calibrated/results.json --continuous ../continuous/results.json --output /tmp/decay-cross.json
```
