# Can a finite energy store pay for release?

[Study guide](README.md) · [Energy balance](energy.md) · [Proof checks and root solves](reservoir.py)

**Yes in the mean, in a deliberately narrow band.** Add a two-level system to the single parent. For every $0<g\le0.015$ there is exactly one gap in $[0.0125,0.0155]$ that gives zero mean work from the external pulse. The yield per unit exposure exceeds 0.21 throughout that interval. This example identifies the resource that changes the [small-yield bound](threshold.md). Releasing the pairs costs stored energy. An external clock still controls the pulse.

## What changes

Start in the excited level with one parent. Allow transitions only between that state and a ground level with one pair. The reverse amplitude is retained. The excited level carries energy $\omega$ above the ground level. It carries no momentum. Keep the squared sine pulse, duration $U$, parent energy $E$, momentum $Q$ and $\delta=E-Q$ of the [unitary model](energy.md). **Choose cutoff 0.04** so the assumed threshold spectrum extends over $0\le d\le0.02$, where $d=s-Q$ and $s$ is the pair energy. This is a different Hamiltonian from the cutoff-2 example.

In the frame rotating at $E+\omega$ just replace the pair detuning by $x=d-D$ with $D=\delta+\omega$. At release, mean external work is $W=P(\bar s-E-\omega)$, where $P$ is the conversion probability and $\bar s$ the conditional mean pair energy. For $W=0$, the store has lost $\omega P$ in expectation. The following values come from two numerical methods.

| $g$ | Gap for zero mean work | $P$ | $Y=P/(3Ug^2/8)$ |
|---:|---:|---:|---:|
| 0.005 | 0.01392153997 | 0.000260972 | 0.283867 |
| 0.015 | 0.01392154222 | 0.002347103 | 0.283668 |

The two roots in each row agree within $2\times10^{-12}$ between Gauss quadrature with adaptive integration and Fejér quadrature with split unitary evolution. These are convergence checks. The proof below establishes the bracket and uniqueness in it without computing either root numerically.

## Uniform bounds on the transition amplitude

Write $a=0.02$, $L=U/2=\int h$, $T(d)=\cos^4(\pi\max(0,d/a-1)/2)$ on $[0,2a]$ and $B=(2Q+d)/(E+Q)$. Thus $0.9998<B<1.041$ and $\|v\|^2=\int BT/(2\pi)<0.0815^2$. Put

$$
 A(d,\omega)=\frac1L\int_0^U h(t)p(t)e^{ix(t-U/2)}dt .
$$

Direct integration of the continuum equation gives $\|c(t)\|\le g\|v\|\int_0^t h$. Substitution in the parent equation gives $|p(t)-1|\le (g\|v\|L)^2/2<0.00181$. The normalized squared sine window has variance $U^2(1/12-1/(2\pi^2))$. Use $\cos z\ge1-z^2/2$ and $|x|\le0.0274$ to get

$$
 1\ge |A|\ge 1-0.00181-\tfrac12 x^2 U^2(1/12-1/(2\pi^2))>0.87 .
$$

So $\ell=0.75\cdot0.9998 < B|A|^2 < u=1.041$. The taper moments from elementary integration are

$$
 m_0=\int T\,dd=11a/8,\qquad m_1=\int d\,T(d)\,dd=a^2(17/16-1/\pi^2).
$$

Since $P=(gL)^2\int BT|A|^2dd/(2\pi)$, we have $Y\ge U\ell m_0/(3\pi)>0.21$.

## A single crossing within the bracket

The sign of $W$ is the sign of $S=\int (d-D)BT|A|^2dd$. Because $D<a$, the negative and positive parts of $(d-D)T$ have integrals in magnitude $N=D^2/2$ and $R=m_1-Dm_0+N$. At the low gap $S\ge\ell R-uN>0.000005$. At the high gap $S\le uR-\ell N<-0.000010$. The evolution depends smoothly on the gap since the generator is bounded and affine in it.

Differentiating the propagator with respect to $\omega$ inserts minus the pair projector in the Hamiltonian derivative. Unitarity gives $|\partial_\omega p(t)|\le\int_0^t \|c(r)\|dr\le g\|v\|U^2/4$, using symmetry of $h$. The explicit phase in $A$ adds at most the mean absolute centered time of the window. Thus

$$
 |\partial_\omega A|\le U(1/4-1/\pi^2)+g\|v\|U^2/4<18.
$$

It follows that $S'\le-\ell m_0+36u(m_1-Dm_0+D^2)<-0.012$. For the last term check both ends of the enlarged interval $[0.0126,0.015601]$ by convexity. This proves the claim within the bracket. [Rational checks](reservoir.py) use outward bounds for $U,Q$ and $\pi$.

## Why this still needs a driver

Measure the total energy at the two endpoints where the interaction vanishes. The initial state has sharp energy $E+\omega$. A surviving parent gives zero change and each conversion gives change $x$. At the root the conditional mean is zero, but the conditional variance obeys

$$
 \operatorname{Var}(x\mid\mathrm{pair})\ge
 \frac{\ell}{u m_0}\int_0^a (d-D)^2\,dd
 \ge\frac{\ell a^3}{12u m_0}>0.0000174 .
$$

The timed source would have to handle both signs of energy transfer. The initial excitation, the taper and the timing have been assumed. The [autonomous extension](autonomous.md) replaces the external control with a prepared clock, measures its disturbance and leaves the physical origin of both preparations open.
