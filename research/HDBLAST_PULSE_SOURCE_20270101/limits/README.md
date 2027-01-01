# How long can radiation dominate a closed shell?

Ricardo Maldonado · HDblast · 1 January 2027 UTC · AI-assisted mathematical supplement

[Study](https://github.com/maldonado-research/HDblast/blob/6e2ae10d129b5ef7643211898f64cec93037b15d/research/HDBLAST_IGNITION_20270101/README.md) · [Energy ceiling](https://github.com/maldonado-research/HDblast/blob/6e2ae10d129b5ef7643211898f64cec93037b15d/research/HDBLAST_IGNITION_20270101/ceiling.md) · [Continuation assumptions](https://github.com/maldonado-research/HDblast/blob/6e2ae10d129b5ef7643211898f64cec93037b15d/research/HDBLAST_IGNITION_20270101/tail.md) · [Reproduce the numbers](intervals.py)

**Keeping radiation at 99% of the expansion budget for ten e-folds requires $B-1\lesssim1.22\times10^{-21}$ if radiation only dilutes or gains energy.** Here $B$ is the tension in units of its critical value. At exactly critical tension, the permanent term vanishes. In the reference example, spatial curvature eventually halts expansion about 62 e-folds after the recorded cutoff.

The two calculations below answer different questions. The first optimizes over ideal fluid histories. The second follows the specified scalar and radiation equations from the recorded state at time 500. Neither supplies a thermalization model or predicts our universe’s late history.

## 1. A sharp test for sustained radiation

Use $N=\log(R/2)$ on the expanding closed branch. Primes denote derivatives in $N$. The nonconstant budget is $E=u+2B\rho+\rho^2$, where $u=m/R^4\ge0$, $B>1$, and $\rho\ge0$ excludes the tension. The radius is $R$, $H=\dot R/R$ in wall proper time, $m$ is the bulk mass per face and $p$ is the pressure above tension. Set $\Lambda=B^2-1$. The Friedmann equation reads $H^2+R^{-2}=E+\Lambda$.

Let radiation have density $0\le r\le\rho$ and pressure $r/3$. Assume the rest of the wall matter obeys the null energy condition, so $\rho+p\ge4r/3$. Suppose the bulk normal pressure $P$ is nonnegative. Require at **every point** of the interval

$$
 2Br\ge b(E+\Lambda),\qquad b=0.99 .
$$

The table gives the largest $B-1$ consistent with the specified duration, assuming unlimited preparation. The middle column of results permits net energy transfer into radiation and forbids any net sink after dilution is removed. Unrestricted exchange permits both signs. The isolated column uses only pure radiation with no bulk mass or flux during the interval.

| Log growth | Isolated radiation | No net sink | Unrestricted exchange |
|---|---:|---:|---:|
| One doubling | $1.129768\times10^{-5}$ | $1.129768\times10^{-5}$ | $1.139818\times10^{-5}$ |
| 10 e-folds | $8.669226\times10^{-22}$ | $1.222376\times10^{-21}$ | $1.267560\times10^{-21}$ |
| 59 e-folds | $6.550310\times10^{-107}$ | $6.556977\times10^{-106}$ | $6.799348\times10^{-106}$ |

These are ideal limits, rounded to seven significant figures. The 59 e-fold row uses a 99% budget share throughout. The [critical-tension continuation](https://github.com/maldonado-research/HDblast/blob/6e2ae10d129b5ef7643211898f64cec93037b15d/research/HDBLAST_IGNITION_20270101/tail.md) requires a higher share.

### Reduce the problem to one decreasing variable

Write $y=\sqrt{B^2+E}-B\ge\rho$. From the junction budget,

$$
 2(B+y)y'=-4u-6(B+\rho)(\rho+p)-4P .
$$

Since $u=(y-\rho)(2B+y+\rho)\ge2(y-\rho)r$, we have $y'\le-4r$. This step allows either sign of the incident energy current. Set

$$
 z=\frac{y}{B},\quad \lambda=1-B^{-2},\quad a=\frac{1-b}{b},\quad
 h_0=\sqrt{a^2-\lambda},\quad z_\pm=a\pm h_0 .
$$

The share condition and $r\le y$ require real $h_0$ and $z_-\le z\le z_+$. The quantity $w=z-r/B$ obeys

$$
 0\le w\le g(z)=\frac b2[h_0^2-(z-a)^2],\qquad
 z'\le-4(z-w)<0 .
$$

Thus the longest interval uses the largest allowed $w$ as a function of $z$, with equality in the rate bound. With unrestricted exchange take $w=g(z)$ from $z_+$ to $z_-$. Integrating from any initial $z_i$ gives

$$
 I(z_i)=\int_{z_-}^{z_i}\frac{dz}{2b(2z+z^2+\lambda)}
 =\frac{B}{4b}\log\frac{L(z_i)}{L(z_-)},\qquad
 L(z)=\frac{1+z-B^{-1}}{1+z+B^{-1}} .
$$

The duration $I(z_+)$ reproduces the main ceiling. With isolated pure radiation, $w=0$ gives $\log(z_+/z_-)/4$.

### Forbid a net radiation sink

The [scalar model](https://github.com/maldonado-research/HDblast/blob/6e2ae10d129b5ef7643211898f64cec93037b15d/research/HDBLAST_IGNITION_20270101/model.md) has $r'+4r=\Gamma v^2/H\ge0$. Under this condition $w'=z'-r'/B\le0$. Starting at $z_s$, the best possible choice at any smaller $z$ is therefore

$$
 w(z)=\min_{z\le t\le z_s}g(t)=\min\{g(z_s),g(z)\}.
$$

The equality follows from concavity. This profile is feasible and nonincreasing in time. Starting below $a$ only shortens the interval since the profile there is already $g$. Write $z_s=a+h$, $z_t=a-h$ and $w_s=g(z_s)$, with $0\le h\le h_0$. First keep the residual density constant, then release it from $z_t$ onward. The duration is

$$
 D(h)=\frac14\log\frac{z_s-w_s}{z_t-w_s}+I(z_t).
$$

The two integrands coincide at $z_t$. Differentiating the upper limit and the constant level $w_s$ with respect to $h$ gives

$$
 4\frac{dD}{dh}=\frac{1}{z_s-w_s}-bh\left(\frac{1}{z_t-w_s}-\frac{1}{z_s-w_s}\right).
$$

Its sign is that of $a-h-bh_0^2/2-3bh^2/2$, strictly decreasing in $h$. With $c=a-bh_0^2/2$, the maximum occurs at

$$
 \boxed{h_* = \min\left\{h_0,\ \frac{2c}{1+\sqrt{1+6bc}}\right\}.}
$$

When $h_*=h_0$ the whole optimum uses isolated radiation. This occurs at the one-doubling threshold. At longer target durations a small residual density can help. Each maximum decreases strictly with $B$ while the interval exists. The allowed range of $z$ shrinks at both ends, and $g$ decreases pointwise on the remaining range. A smaller $B$ permits the same profile with extra time at the lower end by setting $w=0$ there. This justifies inversion for the table.

### What makes the bounds sharp?

During the interval take $m=P=J=0$, $\rho=Bz$, $r=B(z-w)$ and a vacuum-like component with density $Bw$ and pressure $-Bw$. Set $z'=-4(z-w)$. Then $r'+4r=-Bw'$. The unrestricted solution initially removes energy from radiation to build the vacuum component. The solution with no sink only releases energy. Both satisfy total conservation. These are prescribed fluid exchanges. A scalar with a specified potential and damping has far less freedom.

The required preparation is available in the ideal junction class. For all allowed tensions $1<B\le(1-a^2)^{-1/2}$, $Bz_+<0.021$. An early purely incoming pulse spending the initial mass of 8 per side at radius 2 with vacuum-like storage can approach $\rho=1/[4(B+\sqrt{B^2-3/4})]>0.16$, as shown in the [pulse limit](https://github.com/maldonado-research/HDblast/blob/6e2ae10d129b5ef7643211898f64cec93037b15d/research/HDBLAST_IGNITION_20270101/ceiling.md). A sufficiently narrow regular pulse therefore suffices. Hold this density until curvature is small, dilute to $Bz_s$ with a finite stage of stiff matter, $p=\rho$ and $\rho'=-6\rho$, then repartition the density at the start. Arbitrarily long storage allows $R^{-2}$ to be arbitrarily small compared with the strictly positive endpoint budget. Instantaneous changes of pressure and repartition are idealizations. For smooth transitions these values serve as limiting targets.

## 2. Curvature returns at critical tension

Now fix $B=1$ and keep the [homogeneous field equations](https://github.com/maldonado-research/HDblast/blob/6e2ae10d129b5ef7643211898f64cec93037b15d/research/HDBLAST_IGNITION_20270101/model.md) after $t_c=500$. Let $n=N-N_c$, $\tau=t-t_c$, $k=R^{-2}$, $S=v^2/2+U$, $U=0.1\tanh^2(\phi/0.05)$, $v=\dot\phi$, $\rho=r+S$ and $\Gamma=0.05$. Assume no more flux, no other matter and no change in these equations. Use the positive root of $H^2=E-k$ at the cut.

| Event | Lower bound for the whole cut region | Range from the recorded state |
|---|---:|---:|
| First $\lvert\Omega_K\rvert=0.01$ | $n>59.6595$ | $59.70974617<n<59.70974619$ |
| Expansion stops | $n>61.9670$ | $62.01730643<n<62.01730645$ |

The right column treats the [recorded cut](https://github.com/maldonado-research/HDblast/blob/6e2ae10d129b5ef7643211898f64cec93037b15d/research/HDBLAST_IGNITION_20270101/events.csv) as initial data. Its narrow ranges measure uncertainty in the continuation **given those data**. The two launch integrations differ in the final digits of that starting state. The ranges do not enclose the accumulated numerical error since launch.

### An independent decay estimate

Take the region $0\le S_c<10^{-13}$, $10^{-6}<r_c<1.01\times10^{-6}$, $0<\alpha=k_c/(2r_c)<1.5\times10^{-54}$ and $0\le u_c/(2r_c)<10^{-100}$. During expansion,

$$
 \dot S=-(3H+\Gamma)v^2,\qquad \dot\rho=-H(3v^2+4r),\qquad u=u_c e^{-4n}.
$$

Thus $H<0.0015$, $\rho<1.011\times10^{-6}$ and $|\phi/0.05|<0.001$. On this small interval $2U\ge79\phi^2$ and $\phi U_\phi\ge1.99U$. Indeed $1-x^2\le\mathrm{sech}^2x\le1$ bounds the integral defining $\tanh x$, and $x/\tanh x\ge1$. In particular $|\phi v|\le S/\sqrt{79}$.

Use $M=S+\beta\phi v$ with $\beta=0.025$. Then $0.997 S\le M\le1.003 S$ and

$$
 \dot M=-(3H+\Gamma-\beta)v^2-\beta\phi U_\phi-\beta(3H+\Gamma)\phi v
 \le-\left(0.04975-\frac{0.025\cdot0.0545}{\sqrt{79}}\right)S
 \le-0.049M .
$$

Writing $\eta=S_c/r_c$, we obtain

$$
 S e^{4n}/r_c\le1.007\eta e^{-0.043\tau},\qquad r\ge r_c e^{-4n}.
$$

These bounds hold at the turns of the oscillating field as well. They imply $2r/E>0.999999$ throughout expansion since $E/(2r)=(1+S/r)(1+\rho/2)+u/(2r)$.

### Track the energy after removing dilution

Define $C=\rho e^{4n}/r_c$. Its exact derivative is $\dot C=H e^{4n}(4S-3v^2)/r_c$. Using $-2S\le4S-3v^2\le4S$ and integrating the previous bound gives

$$
 1+0.929\eta\le C\le1+1.141\eta .
$$

Set

$$
 F=\frac{E e^{4n}}{2r_c}=C+\frac{r_c}{2}e^{-4n} C^2+\frac{u_c}{2r_c},\qquad
 x=\alpha e^{2n}=\frac{k e^{4n}}{2r_c}.
$$

Consequently $1\le F<2$ and $|\Omega_K|=x/(F-x)$. For $n\ge59$,

$$
 1+0.929\eta\le F\le1+1.141\eta+2\times10^{-100}.
$$

The 1% event satisfies $101x=F$, while turnaround has $x=F$. Substitution into $n=\log(x/\alpha)/2$ gives the table. The lower bounds follow first from $F\ge1$, so the late estimate applies at both events.

To see that both occur, $-E'/E\ge8r/E>3.999996$ makes $k/E$ strictly increasing. During expansion $x<F<2$ bounds $n$, so $r\ge r_c e^{-4n}$ has a strictly positive lower bound for each given cut. Moreover $\dot H=k-2u-(1+\rho)(3v^2+4r)\le E-4r<-1.99r$. The variables stay bounded with smooth equations. Hence $H$ reaches zero in finite proper time and crosses toward contraction. The 1% event is unique before that point.

### Proper time to turnaround

Although only about **2.308 e-folds** separate the 1% event from turnaround, over **99.5% of the proper time** from the cut to turnaround lies between them. The shell expands very slowly near its maximum radius.

For the estimate, set $\theta=\alpha\sqrt{2r_c}\,\tau$. On the expanding branch,

$$
 \frac{dx}{d\theta}=2\sqrt{F-x},\qquad
 \frac{d^2x}{d\theta^2}=2\left(\frac{dF}{dx}-1\right).
$$

Until $x_0=10^{-20}$, $F\ge1$ implies $\theta_0<10^{-20}$. At $x\ge x_0$ we have $n>38$ and $\tau\ge n/0.0015$. Differentiating $F$ gives

$$
 \left|\frac{dF}{dx}\right|
 \le \frac{4(1+\rho)\,1.007\eta e^{-0.043\tau}
        +2r_c e^{-4n} C^2}{2x}<10^{-50}.
$$

Thus $F$ changes by less than $2\times10^{-50}$ after $x_0$. Integrating the acceleration bound from any such point to zero velocity bounds the remaining $\theta$ between $\sqrt{F-x}/(1+10^{-50})$ and $\sqrt{F-x}/(1-10^{-50})$, evaluated at that point. At $x_0$ this puts $\theta_T$ within $10^{-19}$ of $\sqrt{F(x_0)}$. At 1% curvature the remaining time is correspondingly close to $\sqrt{100F/101}$. Therefore, writing subscripts $1$ and $T$ for the two events,

$$
 n_T-n_1\simeq\tfrac12\log 101=2.3075602584\ldots,\qquad
 \frac{\tau_1}{\tau_T}\simeq1-\sqrt{100/101}=0.0049628097\ldots .
$$

In this ideal continuation, the logarithm and square-root expressions approximate the two quantities with absolute errors below $10^{-18}$ before decimal rounding. That precision has no observational interpretation. For the recorded cut, $5.1945200\times10^{56}<\tau_T<5.1945202\times10^{56}$ in AdS time units. Changes to the matter content or field equations could alter the entire conclusion.

## Reproduction

In this supplement directory run

    python3 -IB intervals.py

An optional argument giving the path to the study’s events.csv checks the copied cut values. The standard-library program runs independently without that argument. It inverts the three duration functions using 150-digit decimal arithmetic, checks the isolated result against algebraic inversion, and compares the analytic optima to numerical quadrature and a scan of starting densities. It also checks the decay margins, curvature crossings and proper-time estimates. The [study license](https://github.com/maldonado-research/HDblast/blob/6e2ae10d129b5ef7643211898f64cec93037b15d/research/HDBLAST_IGNITION_20270101/LICENSE) covers this supplement.
