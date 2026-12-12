# A closed switch can still send out a wave

A mechanical switch controls the source oscillators. When a stored wave returns, it can travel to the shell even after those oscillators disconnect. This [short-channel experiment](short.py) tests that distinction in the same evolving geometry.

## What changes

Take the lower mixture $f=-1.134765625$, switch budget $K_0=0.002$, dual interaction $\eta=+1$ and [internal wave channel](line.md). Start with the channel empty. Give it a perfectly reflecting end at $L=0.0015$, measured along an internal coordinate with speed one. The round trip is 0.003 in donor proper time. Both runs start in exactly the same state. Only the boundary condition at the far end changes.

We explored lengths 0.00075, 0.0015, 0.00225 and 0.0046 at 1,024 steps to $1.75 Z_f$. We selected the second length because one switch closed while the other was still moving inside the transition. We extended both runs from launch to $2 Z_f$ to resolve that motion. This is a follow-up chosen after inspection. It is separate from the [recorded predictions](protocol.md).

| End of channel | Reflection sign | Switch reversals | Exit at donor time | Outgoing power at $2 Z_f$ |
| --- | ---: | ---: | --- | ---: |
| Fixed displacement | −1 | 2 | Closed at 0.01101277 | 0.42403 |
| Free end | +1 | 5 | Open at 0.01580660 | 1.04709 |

The [table](echoes.json) uses 8,192 steps. Time is dimensionless. Power refers to the wave **departing the donor**, per unit solid angle. The free-end case crosses back to the open side after the earlier comparison time. The fixed-end case has already reached the closed side and continues to radiate. Neither case justifies setting the incoming power at the receiver to zero. We make no claim about a subsequent turn of this shell.

## A prediction at the level of the waveform

With $I$ and $T$ the incident and departing internal time derivatives, the end condition sets $I(s)=\sigma T(s-2L)$ with zero prehistory. The sign $\sigma$ belongs to the internal reflector. It differs from the choice of interaction $\eta$ with the external wave. For $C=h_Z D+\kappa_ZY$, use

$$
w=\frac{2U-h\dot D-\dot Z C-2\kappa I}{1+\kappa^2},\qquad
S=w-U,\qquad T=I+\kappa w,\qquad \dot Y=I+T .
$$

At closure $s_c$ the oscillator coupling vanishes, $h=0$ and $\kappa=1$. Thus $T=U$ and $S=-I$. Once a whole round trip has elapsed since closure, the source must send back an exact delayed copy of its input, up to sign,

$$
S(s)=-\sigma U(s-2L),\qquad P(s)=Q(s-2L),\qquad s>s_c+2L .
$$

This is a relation between amplitudes on the donor clock. Propagation to the shell changes both the clock and the received power. The causal calculation obtains $I$ from the history of $T$ by four-point polynomial interpolation at completed time steps. A separate cubic spline of the external input checks the delayed formula on the closed branch, starting five maximum grid steps beyond the first complete round trip. The largest magnitude of the signed amplitude discrepancy fell from about 0.0000126 on the coarsest mesh to 0.0000041 or less on the finest. The two mirror histories also agree exactly on the sampled quantities before the first possible echo, at $s_i+2L\simeq0.00854181$.

## Accounting for stored energy

At every time $s$ the energy of the initially empty unit line, per unit solid angle, is

$$
E_Y(s)=\int_{\max(0,s-2L)}^s T(x)^2\,dx,\qquad
\dot E_Y=T^2-I^2=2I\kappa w+\kappa^2w^2 .
$$

Each segment carries the appropriate outgoing or reflected power. In particular, after closure this store gains $Q(s)$ and loses $Q(s-2L)$ once the delayed formula applies. The energy in the line can decrease. This explains how a source can send out power without help from its disconnected oscillators.

The solver integrates the derivative above in the variable **heat**. Independently, cumulative Simpson quadrature of $T^2$ and cubic Hermite interpolation of its primitive give the sliding integral. The largest absolute difference over either history decreased from $1.15\times10^{-7}$ or less at 2,048 steps to below $7.2\times10^{-9}$ at 8,192. The difference between the last two meshes in either exit time was below $3\times10^{-8}$. The two echo histories use the outgoing solver only. The [double-null comparison](line_rays/) covers the case without internal returns. Finite-resolution agreement does not prove convergence of the full system.

To repeat all six histories, run the following here with a new output path.

~~~sh
python -I -B short.py --output /tmp/short-echoes.json
~~~

The channel, sign-preserving transport, reflective end, and absence of dispersion are assumptions. A physical emitter would have to justify them. A useful next comparison would include absorption or scattering in the return path and account for what happens to that energy and pressure.
