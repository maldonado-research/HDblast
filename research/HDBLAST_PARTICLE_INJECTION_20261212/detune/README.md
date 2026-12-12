# Can the source run a preset schedule?

First solve for the [design](../live/README.md) at $X=4.18,\ q=0.005$ separately for each pulse shape. Store its required carrier $k_0(s)$ as a function of **emission time**. Then repeat the experiment using that function without adjusting it to the new state of the receiver. Keep the same donor power, geometry equations and scheduled end of pair injection. After the scheduled end, all incident energy becomes radiation. This separates an error in energy per quantum from a change in total source power.

The new emitted energy in initial daughter mass units is $(1+\delta) k_0(s)/4.18$. In other words, the calibration of the unit $\epsilon$ changes. The dimensionless commands stay in the nominal band. With negative error the actual output runs slightly below the original lower energy edge just before cutoff. We apply the error uniformly without clipping. For the control there is no error. The design is separately prepared for each source shape and assumes exact timing.

![Computed central carrier schedule and the resulting field near the crest under three calibrations](../injection.png)

## Tests at fixed power

One part per million (ppm) is 0.0001%. Trials were selected after exploring the response, including a close pair of offsets with different outcomes. Each time is measured from the last arriving ray. The crest is at $\phi=0.0012$.

| Energy error | Center | Offset |
| ---: | --- | --- |
| −20 ppm | No pairs, field stays at zero | No pairs, field stays at zero |
| −10 ppm | Reaches crest at 0.011057 | Reaches crest at 0.011078 |
| 0 | Reaches crest at 0.011603 | Reaches crest at 0.011620 |
| +70 ppm | Reaches crest at 0.017365 | Reaches crest at 0.017299 |
| +80 ppm | Reverses at 0.00119167 in field value | Reverses at 0.00119242 in field value |

The design starts close to threshold. The first-ray fractional energy margin is $1-1/\sqrt{1+(4.7q/a_1)^2}$, about **12.5 ppm** for the nominal momentum. At −20 ppm the channel begins closed. No particles are present to drive the field and lower their mass. The numerical trajectory stays below pair threshold throughout the programmed interval. At +70 and +80 ppm almost the same energy goes into particles. The higher energy per particle changes their number and momentum distribution, affecting how much work they can do as the mass falls. Both changes matter near the crest.

The offset trials stop at the first crest or reversal. Reaching the crest is an intermediate result. The full turn was followed separately for the undisturbed design. The tested offsets do not define a universal width or the exact edge of an allowed interval. Larger positive offsets in exploratory runs produced changes of eligibility within the programmed interval. The code rejects those trials until the new threshold crossings are resolved.

## Following all particle cohorts

For each birth, use the **new** frequency ratio $g$ and the current mass $m=M/M_0$ to compute

$$
z=(1+\delta) k_0(s)/4.18,\qquad
q_{\rm birth}^2=(a/4.7)^2[(gz)^2-m^2].
$$

A negative right-hand side closes the channel. Otherwise give that group its actual $q_{\rm birth}$ for the rest of its history and inject $dJ=2Pg\,ds/(gz)$ in units of $M_0$ times comoving number. Each group decays in receiver time with the same rate $\lambda$. If $J_j$ denotes the remaining number in these units, its energy is $\mathcal E_j=\sqrt{m^2+(4.7q_j/a)^2}$. The sums entering the receiver equations are

$$
B=a^{-3}\sum_j J_j\mathcal E_j,\qquad
T=B-3p_B=a^{-3}\sum_j J_j m^2/\mathcal E_j .
$$

The force is $cT$ and the particle term in $3(e+p)$ is $4B-T$. The method uses fourth-order Runge–Kutta during the programmed interval. At each step the quadrature stores the four new momenta and their weights, with the decay integrating factor. No fixed momentum grid or replacement by a mean momentum is needed. We stop if the sampled birth condition changes sign within this interval. The remaining pulse and first ascent use DOP853 with the same stored groups. The left-hand potential and mass law are extended briefly in trial stages only to locate first contact with the crest.

An independent energy ledger integrates $\dot B=\eta F-H(4B-T)-\lambda B-cuT$. At 2,048 injection steps its disagreement with the particle sum is below $2\times10^{-15}$ in density. The largest change in event time between 1,024 and 2,048 steps is below $4.0\times10^{-7}$. The unshifted control reproduces the designed crest time within $5.1\times10^{-9}$. The stored signed momentum extrema use completed steps. Internal stages also have to agree on eligibility.

[Calculation](check.py) · [Trial records](results.json) · [Source and bandwidth assumptions](../literature.md)
