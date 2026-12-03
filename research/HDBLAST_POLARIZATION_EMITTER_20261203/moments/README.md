# How concentrated can the emitted field be?

Take an initially displaced oscillator with zero velocity, constant radius and impedance, zero returning field, and no external driving. Use the emitter's proper time starting at release. Its outgoing electric field obeys

$$
 f''+\gamma f'+\omega^2 f=0,\qquad f(0)=0,\quad f'(0)=s\ne0.
$$

Here $\gamma=g^2/2>0$ and $\omega>0$. Define the signed field area $A=\int_0^\infty f\,dt$, the fluence $Q=\int_0^\infty f^2\,dt$, the area-based duration $D=A^2/Q$, and $\sigma_E$ as the standard deviation of time with weight $f^2/Q$. The ratio $D/\sigma_E$ is invariant under time translation, dilation and nonzero amplitude scaling.

The Laplace transform of $f$ gives $A=s/\omega^2$. Writing the differential equations for $f^2,ff',(f')^2$ and eliminating the latter two gives

$$
 {\cal L}[f^2](z)=\frac{2s^2}{(z+\gamma)(z^2+2\gamma z+4\omega^2)}.
$$

Evaluation at zero gives $Q=s^2/(2\gamma\omega^2)$ and $D=2\gamma/\omega^2$. The second derivative of the logarithm of the transform at zero gives the variance,

$$
 \sigma_E^2=\frac1{\gamma^2}-\frac1{2\omega^2}+\frac{\gamma^2}{4\omega^4}
 =\left(\frac1\gamma-\frac{D}{8}\right)^2+\frac{3D^2}{64}.
$$

Consequently $D/\sigma_E\le8/\sqrt3=4.61880215\ldots$ at every damping strength. Critical damping $\gamma=2\omega$ attains equality. Seven direct time integrations of the analytic field, including underdamped waves of both signs, check the calculation. [Quadrature](run.py) · [Single-mode results](results.json)

The earlier prescribed source has $D=0.00193727684$, $\sigma_E=0.00037663244$ and $D/\sigma_E=5.14368026$. At its signed area and fluence, this isolated oscillator's narrowest possible RMS width is $0.00041943274$, **11.36% wider**. The comparison uses unweighted source-proper-time integrals. Energy crossing a moving tube instead carries a factor $r^3$. Returning fields or a varying radius also change the source dynamics. [Original pulse and normalization](../../HDBLAST_EQUAL_ENERGY_PREPARATION_20261202/emitter/) · [Live coupling](../live/)

## Two modes sharing one radiation channel

To test the scope of the bound, take two oscillator coordinates at unit radius with frequencies $(1,4)$, couplings $g=(x,3)$, and initial $(q_1,q_2,p_1,p_2)=(1,0,0,0)$. The outgoing field is $I=-g^T p/2$. Both oscillators feel that same field, so the damping matrix in their momentum equations is $gg^T/2$. The mechanical energy obeys $U'=-2I^2$ and cannot increase in this isolated system. An undamped free normal mode would have to remain orthogonal to the radiating current at all times. The two distinct frequencies and their nonzero couplings exclude such a mode.

At $x=7/4$ the exact $A=7/8$, $Q=1/4$, and $\sigma_E^2=1576387192403/4480842240000$ give a ratio of **5.16326571**. One way to compute the energy moments is to integrate quadratic forms in the linear state by solving successive Lyapunov equations. A separate integration in time checks the result. Varying $x$ between 1.70 and 1.75 brackets the benchmark ratio. At $x\simeq1.71131233$, scale all frequencies by $\lambda\simeq1511.70438$, couplings by $\sqrt\lambda$, and set the initial displacement to supply the target fluence. This reproduces the benchmark signed area $0.01091524$, fluence $0.0615$ and RMS width $0.00037663244$ on a frozen tube. The family and frequency ratio are exploratory choices. Three summary measurements cannot uniquely identify a source. [Independent numerical construction](two_mode.py) · [Matched quantities](two_mode.json)

This construction predicts a different mean time for the emitted energy after release, $0.00100750$ compared with the benchmark's $0.00274920$. The live run uses the same start time as the benchmark and includes returning radiation and moving geometry. Its three input parameters were calibrated to the isolated waveform before examining the live shell. The three moments can change once this source is coupled. [Live histories](../live/results.json)
