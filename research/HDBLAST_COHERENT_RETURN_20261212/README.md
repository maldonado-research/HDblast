# A wave that makes its source vibrate again

**In one borderline case, the shell expanded when it received less total energy. It sent back even less, leaving more available for the field to climb.** This tests a change in how the source handles returning radiation. The shell starts out contracting. A field on the shell must climb a potential barrier for the route to expansion studied here.

[Two-page introduction](brief.pdf) · [Earlier study](../HDBLAST_RETURN_FEEDBACK_20261212/) · [Earlier Zenodo edition](https://doi.org/10.5281/zenodo.25112620)

## One starting pulse, two replies

A source sits on each side of the shell. Each source has two ways to vibrate. We kept their starting amplitudes, the geometry and the interaction on the receiving shell fixed. Previously the returning wave added to the source's mass and pushed it inward. Now the wave can also drive the vibrations and be sent out again. The two signs below represent two ways the same incoming disturbance can drive a source. The freely emitted wave is the same until the first return arrives.

Here is one example with the interaction fading over the last fifth of the emission interval on the source's clock. Both trials use the earlier exploratory mixture $f=-1.134765625$. Energy totals run from first light to the final outgoing ray at the receiver, per unit solid angle in model units.

| Quantity | Tied endpoint ($\eta=+1$) | Velocity interaction ($\eta=-1$) |
| --- | ---: | ---: |
| Gross incident energy | 1.377283 | 1.376377 |
| Sent back into the gap | 0.047204 | 0.041717 |
| Incident minus sent back | 1.330079 | 1.334660 |
| Field energy density minus barrier at the end | −0.00001624 | +0.00002760 |
| First attempt | Stopped below the barrier | Cleared it, shell turned at 3.58812 |

The time to turn starts when the pulse ends. The second trial received **0.066% less** gross energy and sent back about **11.6% less**. The difference between incident and outgoing energy contributes to both the field and radiation, with a small additional contribution from work during contraction. The comparison rules out ranking these two trials by gross incident energy alone. The time profile also changes.

The labels name [two possible local interactions](mechanics.md) during uniform coupling. They reproduce the respective signs and conserve energy in a fixed frame. The velocity interaction has a precedent in [Lin's oscillator mirror](https://arxiv.org/html/1806.00816#S2.E1). For the usual time-even displacements the two choices behave differently under time reversal. The sign and its propagation in the five-dimensional model remain assumptions. The time-dependent switch is also an assumption. The local actions do not supply its physical mechanism.

## Other pulses and cutoff choices

With an abrupt end to emission, the results are as follows. Values are times after the pulse in dimensionless receiver units. A dash means the field reversed below the crest on its first attempt. We stopped those trials there.

| Source mixture | Passive absorption ($\eta=0$) | $\eta=+1$ | $\eta=-1$ |
| --- | ---: | ---: | ---: |
| Center, 0 | 3.65068 | 3.72493 | 3.78185 |
| Offset, 1 | 3.59956 | 3.79586 | 3.80337 |
| Lower edge, −1.134765625 | — | — | 3.61232 |
| Upper edge, 1.8154296875 | — | — | — |

Both edge cases were chosen in the [previous search](../HDBLAST_RETURN_FEEDBACK_20261212/scan/). This follow-up explores those same cases. They are not a statistical sample. The reference cases still turn under either sign. Only one edge case changes outcome.

The source clock runs from 0 to $s_f=0.008312716918287203$. For each edge case and both unit signs we also tapered the interaction over fractions $p=0.1,0.2,0.4$ of that interval. Use $d=\min(1,\max(0,(s_f-s)/(p s_f)))$ and $h=d^3(10-15d+6d^2)$. With zero taper take $h=1$ through the last cut. Set $h=0$ after cutoff. A smooth taper brings the final outgoing power to zero. The three tapers preserve all four edge classifications. The successful lower-edge example turns at 3.60124, 3.58812 and 3.55186 respectively. We have not established robustness to general phase shifts, arbitrary delays or a different launch.

## What changes in the energy limit

The [new derivation](general.md) follows the wave through repeated returns and accounts for energy still in flight. Let $W$ be cumulative incident energy, $W_L$ the cumulative energy sent back and $W_J$ the cumulative energy supplied to radiation on the receiving shell. Count through the first crest. Under the stated launch and matter assumptions, if the crest follows illumination and precedes or coincides with the first turn, then

$$
\frac{(1-0.83134\,\eta^2)W_L + W_J}{W}<0.03276 .
$$

The earlier limit follows at $\eta=0$. With the sharp cutoff, the lower-edge example at $\eta=-1$ turns with $(W_L+W_J)/W=4.158\%$ and a **weighted** value of $1.450\%$. Counting every departure as if it were lost forever would reject this trajectory. The coefficient is a conservative mathematical bound for this launch. It is not a measured probability. Here $\eta$ is an amplitude, and the intercepted fraction entering the coherent channel at a particular time is $h^2\eta^2$.

## Verification

* [Outgoing solver](check.py) extends the [moving-gap method](../HDBLAST_RETURN_FEEDBACK_20261212/coupled/). It evolves the driven oscillators and a freely emitting reference under the same gate. The integrated squared waveform difference and difference of the oscillator states obey an [exact energy identity](general.md). The solver also checks the rest energy, both local mass balances and the shell constraint. In the output, `absorbed` includes all power hitting a donor, even power immediately re-emitted. `admitted` is the integrated part sent into the coherent channel.
* [2,048 steps](2048.json) and [4,096 steps](4096.json) cover all 24 configurations. [8,192 steps](8192.json) repeat the 12 sharp-cutoff cases and the two lower-edge 20% taper trials. The largest change in turn time from the middle to the finest run on shared cases was 0.000011 or less. The lower mixture also uses the earlier [logarithmic continuation](../HDBLAST_RETURN_FEEDBACK_20261212/post/) at the two finer resolutions to check the events and the expanding histories.
* The [double-null solver](rays/) resolves six successive echo fronts, tests six key configurations on two meshes and checks a short-time inequality for the remaining climb. Its finer mesh and the 8,192-step calculation agree on the end-of-pulse scalar energy density to within $2.6\times10^{-10}$ on the six comparisons. This is a numerical consistency test within the project.
* The [constant check](weights.py) bounds the numerical coefficients using rational arithmetic. The simulated tail values used for event tests are numerical inputs. Agreement between implementations is not a rigorous enclosure of the underlying trajectories.

Use Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0 from this directory. The full run checks [the earlier inputs](inputs.sha256), computes fresh tables in a new directory and compares both methods. The shorter command tests the distributed tables only.

~~~sh
python -I -B verify.py --output-dir /tmp/hdblast-coherent
python -I -B verify.py --saved
~~~

**Next physical test.** Derive a switch and a propagation law for a specific material source. Include the energy required to open and close the interaction and test whether the phase survives a spread of frequencies. The present model has no microscopic thermalization calculation, prediction of a measured sky signal or determination of the origin of the Big Bang.
