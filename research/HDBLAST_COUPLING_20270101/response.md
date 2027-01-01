# How quickly must the wall respond?

[Receiver study](README.md) · [Circulator](junction.md) · [Results](response.csv) · [Integration](wall.py) · [Independent check](crosscheck.py)

In the [stationary-source example](https://github.com/maldonado-research/HDblast/blob/23c7ddc689e03138950bdf55bbd9e502b4a18e25/research/HDBLAST_PULSE_SOURCE_20270101/source/README.md), a directed wave is assumed to push a scalar field instantaneously. The directional junction gives one local way to implement that force. Here a spring between its terminal and the field delays the response. It both stores energy and feeds it back. All times are measured in units of the AdS length divided by light speed.

## Source and clocks

Keep the tuned tension $B=1$. Start on the expanding branch with radius $R=2e^N$, $N=0$, $H=\dot N=1/2$ and equal outgoing Vaidya masses $m=8$ per face. The wall starts empty above tension. Dots refer to proper time on the wall. In each interior a stationary emitter at $e=1.8$ borders a pure AdS core. Use its previous outgoing luminosity, just below its surface dominant energy limit. For retarded time $w$ starting at zero, define

$$
 a=\sqrt{1+e^2},\quad b=\sqrt{a^2-m/e^2},\quad
 h=\max[0,\min(1,w/.02,(.8-w)/.02)] .
$$

$$
 \mathcal P=.96(2eb^2)(a-b)(4b-2a+1/a)\sin^2(\pi h/2),
 \quad x=1+\rho+H,\quad
 \dot w=\frac1{Rx},\quad \dot m=-\mathcal P\dot w,\quad
 l^2=\frac{\mathcal P}{2R^5 x^2}.
$$

Take the positive amplitude. Its square is the combined incident power per unit physical area. The mass history in $w$ is identical in every run. Receipt time and amplitude in wall time depend on the expansion. We retain zero return into the bulk. The null stress alone does not determine phase or prove that such a wave exists.

## One causal extension of the receiver

Put $s=\sqrt{\gamma}$, $\gamma=10$, $\Gamma=.05$. A fraction $\eta^2$ of the incident power reaches the prepared port with aligned amplitude $\eta l$ and $0\le\eta\le1$. The rest goes directly to a distinct absorbing channel. Assume all output power thermalizes locally as radiation and no bath wave comes back.

Let the massless terminal have displacement $\psi$ and velocity $u$. Attach a spring of stiffness $k$ to $\phi$ with $v=\dot\phi$. With negligible travel time on the lines the [directional force](junction.md) balances the spring,

$$
 F=k(\psi-\phi)=2s\eta l-\gamma u,\qquad \tau=\gamma/k,\qquad
 \tau\dot F=2s\eta l-\gamma v-F .
$$

Use $F(0)=0$ and take the algebraic limit at $\tau=0$. For $\tau>0$ the force is the causal convolution of $2s\eta l-\gamma v$ with $e^{-t/\tau}/\tau$ for $t\ge0$. In a stationary harmonic test with time dependence $e^{i\omega t}$, $F=c l-Zv$ with $c=2s\eta/(1+i\omega\tau)$ and $Z=\gamma/(1+i\omega\tau)$. Then $|c|^2=4\eta^2\operatorname{Re} Z$. For $\eta=1$ the interaction still saturates the passive bound on cycle-averaged work at every frequency.

With $U=.039\tanh^2(\phi/.03)$, take

$$
 \dot v=F-(3H+\Gamma)v-U_\phi,\qquad
 \dot r+4Hr=(\eta l-F/s)^2+(1-\eta^2)l^2+\Gamma v^2 .
$$

The square follows from $\eta l-su=F/s-\eta l$. Count the spring as a local potential with energy $M=F^2/(2k)=\tau F^2/(2\gamma)$ and pressure $-M$. This pressure is a modeling choice for a field potential per proper volume. It would change for a fixed population of mechanical springs. Start $\phi,v,r$ at zero.

$$
 \rho=v^2/2+U+r+M,\quad p=v^2/2-U+r/3-M,\qquad
 E=H^2+R^{-2}=2\rho+\rho^2+m/R^4.
$$

Since $\dot M=F(u-v)$, adding the field, spring and bath equations yields $\dot\rho+3H(\rho+p)=l^2$. Differentiating the constraint using $\dot m/R^4=-2xl^2$ gives

$$
 \dot H=R^{-2}-2m/R^4-(1+\rho)(3v^2+4r)-l^2 .
$$

Omitting $M$ while retaining the lag would break this accounting. These equations specify an effective homogeneous wall. The stationary action by itself does not establish this extension to an expanding geometry.

## The change in acceleration

Measure the largest connected increase in $N$ where $\ddot R/R=H^2+\dot H>0$. Each run ends at $H=.01$, after the last ray, with $m\simeq.9336465$. All numbers describe that window. A zero means no positive interval resolved. Sixty is a comparison value, with the [physical scales](scales.md) tested separately.

| $\tau$ | E-folds at $\eta=1$ |
|---:|---:|
| 0 | 63.700196 |
| .00343 | 62.662975 |
| .01 | 60.562259 |
| .0116913 | 60.000036 |
| .0116915 | 59.999969 |
| .05 | 45.473297 |
| .1 | 24.319656 |
| .2 | 0.540554 |
| .5 | 0 |
| 1 | 0.116123 |

The first pair straddling 60 locates a local crossing near $\tau=.0116914$. This resolution describes numerical repeatability at fixed inputs. The rebound at $\tau=1$ illustrates why a global monotonicity assumption would be unsafe.

The aligned amplitude also matters. At each row below the two sampled amplitudes straddle 60. The controls keep the total deposited energy law unchanged. They do not represent a reciprocal port radiating into the bulk.

| $\tau$ | Lower $\eta$ | E-folds | Higher $\eta$ | E-folds |
|---:|---:|---:|---:|---:|
| 0 | .9983 | 59.8490 | .9984 | 60.0703 |
| .005 | .9990 | 59.9145 | .9991 | 60.1374 |
| .01 | .9997 | 59.8871 | .9998 | 60.1115 |

## Numerical checks

[Experiment](experiment.py) integrates in wall time with LSODA, resolving joins at $w=.02,.78,.8$. It checks the Friedmann residual at accepted steps and repeats five examples with Radau. The independent DOP853 [implementation](crosscheck.py) uses $b$ as the emitter variable, $w$ as the first clock, $F/s$ as the force variable and the positive constraint root instead of evolving $H$. It integrates continuity separately and compares two resolutions and the stored table. Both sides of the local 60 crossing are reproduced. These checks use floating point, with event location by sign changes. They are not interval enclosures of the continuum solutions.
