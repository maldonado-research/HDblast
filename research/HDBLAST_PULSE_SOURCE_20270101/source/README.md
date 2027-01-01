# Can a stationary source actually deliver the pulse?

Ricardo Maldonado · HDblast · 1 January 2027 UTC · AI-assisted theoretical study

[Code](emitter.py) · [Events](events.csv) · [Short-pulse study](https://github.com/maldonado-research/HDblast/blob/6e2ae10d129b5ef7643211898f64cec93037b15d/research/HDBLAST_IGNITION_20270101/model.md) · [Source junction](https://github.com/maldonado-research/HDblast/blob/6e2ae10d129b5ef7643211898f64cec93037b15d/research/HDBLAST_STATIC_EMITTER_20261218/source.md)

**The earlier stationary source cannot supply the short pulse.** A slower source with the same initial mass and radius can sustain 63.70 e-folds of acceleration in a different model of the receiving wall. The drive here is specified at the emitter before the receiver equations are solved. A local balance law determines how much of the energy goes into the moving field and how much goes into radiation.

## A delivery limit

Keep the initial outgoing light ray, a regular pure AdS core, and a static layer at $e=1.8$ in each of two identical interiors. The layer starts at mass parameter $m=8$. Let $w$ be retarded time in the outgoing Vaidya gap and $t$ proper time on the receiving wall, starting at radius 2. Put

$$
 a=\sqrt{1+e^2},\quad b=\sqrt{a^2-m/e^2},\quad
 L(m)=2eb^2(a-b)(4b-2a+1/a).
$$

The source junction linked above gives density $\Sigma=(a-b)/(2e)$, source clock $d\tau_e=b\,dw$ and pressure

$$
 p_e=\frac{\Sigma}{3}\left(\frac{2a-1/a}{b}-1\right)
 +\frac{\mathcal P}{12e^2b^3},\qquad
 \mathcal P=-dm/dw .
$$

For outward radiation, the surface dominant energy condition $|p_e|\le\Sigma$ is equivalent to $0\le\mathcal P\le L(m)$. Using $a-b=m/[e^2(a+b)]$ shows $L(m)/m\le79/15$ by maximizing at $b=a$. At the receiving wall $dw/dt=1/[R(1+\rho+H)]\le1/2$ during expansion with $\rho\ge0$ at critical tension. Hence

$$
 m(t)\ge 8\exp[-79t/30].
$$

At $t=0.05$ the source must still have **at least 7.0130** per face. The short-pulse example requires 0.54657. The mismatch also excludes its narrow 0.516336 alternative with 1.5561 remaining. This is a bound on these static layers with no earlier beam credited. A moving source or an initially populated gap changes the problem.

## A slower pulse and a passive receiver

Set $\mathcal P=0.96 L(m)\sin^2(\pi h/2)$ with $h=\max(0,\min(1,w/0.02,(0.8-w)/0.02))$. This is a finite pressure schedule, with smooth first derivatives of the luminosity at the joins. It leaves the emitter below its pressure ceiling and with positive mass. It does require a prescribed internal clock or controller to set pressure. No material equation of state or stability of the source is inferred.

Use $B=1$, $R=2e^N$, $H=\dot N$, $U=D\tanh^2(\phi/f)$, $\rho=v^2/2+U+r$, $p=v^2/2-U+r/3$ and $x=1+\rho+H$. Dots refer to $t$. Start with $N=\phi=v=r=0$ and $H=1/2$. Define the incident amplitude $l\ge0$ by the two-face power per area $l^2=2J=2P$,

$$
 l^2=\frac{\mathcal P}{2R^5 x^2},\quad
 \dot w=1/(Rx),\quad \dot m=-\mathcal P/(Rx),\quad
 H^2+R^{-2}=E=2\rho+\rho^2+m/R^4 .
$$

At the wall assume complete absorption, a phase choice for the drive and a constant coupling $\gamma$. Set

$$
 \dot\phi=v,\quad
 \dot v=2\sqrt{\gamma}\,l-(3H+\Gamma+\gamma)v-U_\phi,\qquad
 \dot r+4Hr=(l-\sqrt{\gamma}\,v)^2+\Gamma v^2 .
$$

The choice has a simple extremal interpretation. Suppose the force is linear in $l$ with coefficient $c$ and the coupled velocity drag is $\gamma v$. For that interaction alone the power left for the bath is $l^2-clv+\gamma v^2$. Nonnegativity for every velocity requires $c^2\le4\gamma$. The chosen law takes the largest positive coefficient and adds separate drag $\Gamma$. The square goes into the wall bath, with no second outgoing bulk beam. This is a phenomenological assumption about conversion. An incoherent radial dust stress by itself provides no scalar phase.

The cross terms cancel identically,

$$
 \dot\rho+3H(\rho+p)=l^2,\qquad
 \dot H=R^{-2}-2m/R^4-(1+\rho)(3v^2+4r)-l^2 .
$$

Consequently the receiver budget and the mass loss agree without having to divide power by velocity at rest or at a turning point.

## Results and controls

Use $D=0.039$, $f=0.03$, $\gamma=10$, $\Gamma=0.05$. The effective drag after the source turns off is 10.05. The pulse ends at emitter proper time 1.36226, after which the source can keep supporting its residual mass. In the table $N$ is measured from the initial light ray on the receiving wall.

| Event | Wall time | $N$ | Remaining mass per face | $2r/E$ |
|---|---:|---:|---:|---:|
| Acceleration begins | 1.67352 | 0.37525 | 2.66857 | 0.09287 |
| Last light arrives | 2.65284 | 0.50117 | 0.93365 | 0.19034 |
| First field turn | 3.23462 | 0.58562 | 0.93365 | 0.15417 |
| Acceleration ends | 229.71389 | 64.07545 | 0.93365 | 0.35523 |
| Radiation crosses 99% | 230.41627 | 64.23197 | 0.93365 | 0.99000 |
| Final sample | 300 | 65.88976 | 0.93365 | 0.999988 |

The incoming pulse lasts more than 53 times as long in receiver time as the short example. This solution uses a shallower potential, a different drive and much stronger damping. On the plateau $(\Gamma+\gamma)/(3H)\simeq11.9$. Cold perturbation estimates and the 59 e-fold continuation bound from the short-pulse example do not transfer to this case.

Holding the source fixed and raising $D$ to 0.040, 0.041 and 0.042 shortens the long acceleration interval to 33.70, 14.61 and 4.06 e-folds. At $D=0.044$ the expansion rate drops to 0.01 at $t\simeq2.518$ with negative acceleration. At the original $D=0.039$, shutting down emission gives that low rate at 1.920. Keeping emission but sending everything to radiation ($\gamma=0$) reaches it even earlier at 1.557. We stop these controls at the threshold. This comparison shows why depositing energy and storing it at negative pressure are different requirements.

## Is it just the amount of energy?

Keep the entire emitter history fixed, reduce the linear drive by a factor $0\le\eta\le1$, and keep the same total damping. Replace the power to the bath by

$$
 (l-\eta\sqrt{\gamma}\,v)^2 + [\Gamma+(1-\eta^2)\gamma]v^2 .
$$

The sum still gives $l^2$. Here $\eta$ measures the force coefficient relative to the passive maximum. It is not an energy fraction. With $D=0.039$ the same final mass per face gives

| $\eta$ | 1 | .999 | .998 | .99 | .98 | .95 |
|---|---:|---:|---:|---:|---:|---:|
| Accelerating e-folds | 63.70 | 61.41 | 59.19 | 43.58 | 28.77 | 5.62 |

A 0.2% change in the force coefficient takes this selected example below 60 e-folds. The emitted mass profile is identical in retarded time. The moving receiving wall changes the received power and the arrival clock. No universal efficiency threshold is implied. A microphysical model must test the phase, the damping and the partition of energy together.

## Verification and limitations

Run **python3 -IB emitter.py** with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. Use --write to regenerate the table. The main calculation uses the positive constraint root and DOP853 in $w$ during emission, then switches to $t$. The comparison evolves $H$ by the differential equation with RK45 throughout in $t$. Both split the pulse at its joins, and both track the two clocks. The refined comparison checks the event rows and the sampled absolute constraint residuals were below $2\times10^{-14}$. The extremely small numerical $\phi,v$ at 300 are below solver accuracy. Only negligible residual field energy is meaningful there. The column K is $(RH)^{-2}$ at the event and tau gives the source clock along the same ray. These are numerical checks, with no certified global error bound.

The calculation concerns a possible history of two shells that already exist. It shows how a prescribed energy-limited emitter can work within the specified equations. A microscopic conversion law, thermal distribution, stability analysis and fluctuation spectrum are still missing. The result cannot establish that a higher-dimensional event occurred.
