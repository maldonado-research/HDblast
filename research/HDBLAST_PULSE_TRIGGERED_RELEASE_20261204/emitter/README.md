# A finite oscillator that makes the trigger wave

We place an initially energized, spherical polarization mode close to the expanding shell. The earlier calibrated source has already discharged by radius 120. This test gives a fresh emitter a finite initial displacement and lets it radiate and feel the reflected wave. Its incident waveform follows from its motion. This is an angularly distributed source. A bulk event that could assemble such a source is a separate problem. [Earlier source inventory](../source/) · [Causal coverage of a localized emitter](../../HDBLAST_BULK_CAUSAL_REACH_20261204/coverage/)

## Oscillator and receiver in a shared clock

The model uses one of the polarization source equations from the preceding study, with a deliberately low frequency $\omega_s=4$ and coupling $g_s=2$ in receiver units. These are new test parameters. In the zero-flight approximation the oscillator and shell have the same radius $a$, clock and local electric field $X=I+O$. The two symmetric source copies each start with energy $E_s$ per unit solid angle. Normalize displacement and velocity to $x_s,u_s$ so that the instantaneous per-copy energy is $U_s=E_s(x_s^2+u_s^2)$. The benchmark starts at rest with $x_s=1,u_s=0$. For the [native electromagnetic receiver and pseudoscalar](../transition/), set
$$
I=-g_s\sqrt{E_s/(2a^3)}\,u_s,\quad
\dot x_s=\omega_s u_s-Hx_s/2,\quad
\dot u_s=-\omega_s x_s+Hu_s/2+g_s\sqrt{a^3/(2E_s)}X .
$$
A separate output on the far side of the emitter carries field $X$. Let $W_{\rm exp}=2E_s\int H(u_s^2-x_s^2)dt$ be the signed expansion work on the pair. Direct differentiation gives
$$
2U_s + 2\int a^3 X^2 dt + 2\int a^3(I^2-O^2)dt - W_{\rm exp}=2E_s.
$$
The third term is the net energy delivered to the receiver. It can later become negative if the rolling field sends energy back. Energy is counted per initial unit solid angle, in contrast to a proper energy density. We evaluate the ledger throughout the run, including through first activation. A separate calculation gives both directions a finite flight time and checks the energy still in transit. [Finite-flight results](delay.md)

| Inherited shell on eightfold grid | Energy per source copy | First saddle time | Radiation majority through the finite run |
|---|---:|---:|---|
| Center | 0.0006 | 0.547 | 1.123 e-folds |
| Center | 0.0003 | No crossing by time 12 | None |
| Positive half-angle | 0.0006 | 0.495 | 1.126 e-folds |
| Positive half-angle | 0.0003 | 0.738 | 1.091 e-folds |

The source energies and frequency were selected after an exploratory scan on the finest center state. We applied that pair to the other preparation with the same couplings. Both grid resolutions reproduce all four classifications. The pseudoscalar couples to $BX$, so the initially different magnetic fields of the two preparations can change the result. In the center benchmark radiation first reaches half the total wall energy at time 1.8274, when the radius reaches 289.17. By the first saddle crossing, the initial two-copy budget of 0.0012 has been distributed as follows. The source retains 0.000159; 0.000863 has left on the far side; 0.000126 has reached the wall as net electromagnetic energy. The oscillator lost 0.0000523 to expansion work. Following the subsequent descent of the scalar gives the much larger radiation inventory. A new constant friction coefficient specifies its transfer to the massless fluid. [Numerical records](results.json) · [Independent oscillator and gravitational integration](../independent/)

Reversing the initial displacement, or increasing only the oscillator frequency to 64, leaves the center below the barrier through time 12 at the same source energy. At higher energy 0.002 the field crosses, but the bulk mass reaches zero before radiation dominates. These are outcomes of particular modes and preparations. The gravitating stress of a realistic extended source, its excitation by a prior blast, a global angular solution, and the formation of a thermal bath have yet to be calculated. The finite-flight waveguide prescribes the propagation geometry while the receiving wall reacts dynamically. [Code](circuit.py) · [Signed comparisons](check.py)
