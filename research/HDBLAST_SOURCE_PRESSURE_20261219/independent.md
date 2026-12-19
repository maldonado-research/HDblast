# Pressure switches checked on the receiver clock

[Overview](README.md) · [Independent calculation](independent.py) · [Spherical equations](../HDBLAST_LATE_RECEPTION_20261219/radial.md)

How does a limit on the **emitter's** pressure change affect an integral measured by the **receiver**? Here the wall clock is the integration variable. The emitter clock is a dynamical variable that differs between histories.

## A family of trial schedules

Let $u$ denote emitter proper time from launch, $t$ receiver proper age since first reception and $s$ the age at reception of the ray whose emission coincides with the first gravitational return at the source. All schedules share saturated emission until $s$. The pressure rate bound $|dp_e/du|\le P$ applies thereafter. The mean incident flux per area is integrated from $t_1=3.671418026706$ to $t_2=t_1+1$. The model units set the AdS length and speed of light to one.

Start by reducing $p_e$ at rate $-P$. If it hits the zero-emission pressure, hold that pressure until the chosen switch age $v$. At $v$, start raising $p_e$ at rate $P$ until the cap $p_e=\Sigma$ is reached, then stay at the cap. These rates refer to $u$. Parameterizing the switch by wall age is possible because the arrival map is strictly increasing. The source can be programmed in advance. No return message at $v$ is required.

## Independent evolution

Use $e=1.8$, $A=\sqrt{1+e^2}$, $C=2A-1/A$, $B=9/8$, source lapse $b$, and inverse receiver radius $z$. The junction gives
$$
 \mu=e^2(A^2-b^2),\qquad \Sigma=(A-b)/(2e),\qquad
 p_0=\Sigma(C/b-1)/3,\qquad \alpha=(p_e-p_0)/(\Sigma-p_0).
$$
Here $p_0$ is the emission floor. With expansion rate $H$ and deposited density $\mathscr R$, define $x=B+\mathscr R+H$. Independently evolve $x$ and comoving yield $Y$ with dots denoting wall-time derivatives,
$$
 \begin{aligned}
 H&=(x^2-1-z^2+\mu z^4)/(2x),&
 \dot z&=-Hz, & \dot x&=2(B^2-1)-2(x-B)^2-z^2,\\
 \dot u&=bz/x,&
 \dot b&=6b(p_e-p_0)\dot u,&
 \dot Y&=e^2b\dot b/x .
 \end{aligned}
$$
The ramp rates are $\dot p_e=\pm P\dot u$. On the saturated segment $\dot p_e=-\dot b/(2e)$. At the floor $\dot b=0$ and $\dot p_e=0$. The clock rate and pressure limits are recalculated at every integration step. The incident flux from the two faces is $Q=z^4\dot Y$.

Start with $\mu=8$, $Y=0$, $z=0.40539201703575862$ and $x=B+\sqrt{B^2-1-z^2+8z^4}$. During the common early evolution, integrate the inverse radius $w$ of the inward ray from $w(0)=z(0)$,
$$
 \dot w=\frac{z}{2x}(1+w^2-\mu w^4).
$$
The first event $w=1/e$ gives $s\simeq2.2377428738681$ and $u(s)\simeq0.50490940702548$. At the numerical nodes the solver checks the pressure range, the independent junction $x=B+Yz^4+\sqrt{(B+Yz^4)^2-1-z^2+\mu z^4}$, and the heat and work identity $zY=\int_0^t(z\dot Y-HzY)\,dt$.

## Locating a stationary switch

At a fixed switch age $v$ perturb the initial pressure on the rising segment by an infinitesimal amount. Let $D$ be the resulting derivative of mean flux $F$. Delaying the switch changes the initial state by the difference of the preceding and following velocity fields times the delay. Only the pressure component differs. Hence
$$
 F'(v)=-P\dot u(v)D\times
 \begin{cases}
 2,&\text{rising directly from a falling ramp},\\
 1,&\text{rising from a period at the floor}.
 \end{cases}
$$
At the transition between these cases the factors apply on the two sides. A zero of $D$ gives stationarity from both sides. To calculate $D$ the program adds $10^{-15}i$ to the starting pressure and divides the imaginary part of the integrated mean by $10^{-15}$. This implements the real variational equations by complex arithmetic. At the later contact with the upper cap the two velocity fields match in all components except pressure. The cap trajectory depends on $b$, so the pressure variation can be discarded then. Thus no timing correction is needed for the other components. Real finite differences of the switching age provide a separate derivative check.

## Results at the same wall ages

The flux and closing density ratios use uninterrupted saturated emission as reference. The opening fraction is the fraction of the instantaneous power cap on the ray received at $t_1$.

| $P$ | Switch age $v$ | Emitter age $u(v)$ | Opening fraction | Age at saturation | Mean flux ratio | Closing density ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 0.17837454… | 3.589727 | 0.644130 | 0.999298 | 3.672975 | 1.001280 | 0.997863 |
| 0.2 | 3.475103 | 0.635465 | 0.998227 | 3.675134 | 1.004293 | 0.992747 |
| 0.25 | 3.303509 | 0.621563 | 0.996333 | 3.678234 | 1.009937 | 0.982838 |
| 0.5 | 3.010632 | 0.594992 | 0.991073 | 3.682152 | 1.028615 | 0.946582 |
| 0.84575077… | 2.904705 | 0.584368 | 0.987811 | 3.681538 | 1.046341 | 0.905148 |
| 1 | 2.990285 | 0.592686 | 0.988855 | 3.679586 | 1.051826 | 0.890275 |
| 2 | 3.276303 | 0.617686 | 0.991726 | 3.674848 | 1.064603 | 0.848502 |
| 4 | 3.456516 | 0.631507 | 0.993177 | 3.672929 | 1.069725 | 0.826883 |

The first row uses the exact numerical slope of the saturated pressure at $s$, computed on the common history. The fifth uses the rate at which the switch coincides with first contact with the floor. To locate it, solve $D=0$ evaluated at that contact as $P$ varies. The resulting $P\simeq0.84575076796$ separates the tested schedules that turn upward before emission ceases from those that wait at zero emission for a finite interval. At $P=1$, for example, emission ceases on the ray arriving at age 2.781013 and resumes on the ray arriving at 2.990285.

Run `python3 -IB independent.py` with SciPy and assertions enabled. The DOP853 integrations use maximum steps of 0.125 and 0.0625. The reported entries changed by less than $10^{-10}$ on refinement. The stationary points beat both nearby samples in each test. These numerical checks alone do not prove global optimality, uniqueness of the transition or feasibility for a microscopic material.
