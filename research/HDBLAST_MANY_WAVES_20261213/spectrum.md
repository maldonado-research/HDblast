# How short must the waves be to carry appreciable energy?

Use the [growth experiment](growth.md), retaining any subspace spanned by orthonormal positive curl eigenfields with integer indices from 3 to $N\le12$. Keep the squared seed norm fixed at $10^{-35}$, with zero initial electric field and the first-slope charged state. We use the same incident histories and cutoffs as that experiment. This note bounds the energy even **after** the first drive crossing, without assuming how the current behaves after that crossing.

For the complete band 3 through 5, all **47** real modes together with the charged field remain below **0.124%** of the integrated incident energy scale through proper time .002. In the complete 635-mode band 3 through 12, reaching 1% is excluded through conformal time 632,000. Later transfer could be smaller than either threshold. These are necessary conditions for the sector to hold substantial energy.

## What is being compared?

Let $I=\int_0^{.002}j_{\rm in}^2dt>.0130065$ in shell density units, the full incident input in the proper-time balance. We compare $|\widetilde r(\eta)|$ with this fixed reference, using the absolute modified density of all retained waves and charges. This compares an instantaneous density with an integrated input per unit volume, including input still to come at early times. The ratio is neither a cumulative efficiency nor a fraction thermalized. The [shell estimates](model.md) give
$$
 |\widetilde r|\le\max(2.002\times10^{-25}Q_+,2.2\times10^{-48}).
$$
Here $Q_+$ is the positive auxiliary energy in comoving units. Thus $Q_+<6.4\times10^{20}$ suffices for the 1% test. The smaller ceiling $4.5\times10^{12}$ preserves the sharper scalar estimates. The $460000$ ceiling also keeps the density below $1.33\times10^{-17}$ of scalar kinetic density whenever $s=\lambda t\ge300000$ in its range of validity.

All times in the table are **thousands of conformal units** from contact. A value of 906 covers the entire trajectory to proper time .002. The switch column says when the proof changes estimates. The other columns are guaranteed deadlines for staying below each ceiling.

| Maximum index $N$ | Switch | $460000$ | $4.5\times10^{12}$ | 1% test |
|---:|---:|---:|---:|---:|
| 3 | 379 | 821 | 906 | 906 |
| 4 | 346 | 728 | 861 | 906 |
| 5 | 322 | 664 | 783 | 906 |
| 6 | 305 | 616 | 725 | 851 |
| 7 | 290 | 579 | 679 | 796 |
| 8 | 279 | 548 | 642 | 752 |
| 9 | 269 | 523 | 612 | 715 |
| 10 | 260 | 501 | 585 | 683 |
| 11 | 253 | 483 | 563 | 656 |
| 12 | 246 | 466 | 543 | 632 |

The uniform full-duration ceilings on $Q_+$ for the first three rows are $3.5\times10^9$, $1.1\times10^{15}$ and $8\times10^{19}$. For the last row the ceilings through times 400, 410, 420, 430, 440, 450, 460, 465, 470 and 480 in the same thousands are respectively .4, 3.2, 26, 210, 1710, 14000, 114000, 326000, 930000 and 7600000. The [rational checker](spectrum.py) verifies each entry.

## 1. Before the switch

Write $c_*=5.65\times10^{-9}/12$, so $c_n\le n c_*$. Put $w=10^{-21}+\int_0^\eta |g||x|\,d\eta'$. Before the first drive crossing the growth proof gives $|y|\le1.08w$. Hence
$$
 |x|'\le1.08Nc_* w,\qquad w'=|g||x|.
$$
At 20000 start the upper comparison at $3.85\times10^{-18}$ and $851(3.85\times10^{-18})+10^{-21}$, using the initial bounds in the growth proof. On each bin of length 1000 use the largest of the four [upper scalar bounds](../HDBLAST_FIRST_PULSE_20261213/onset.py). The comparison increases in both coordinates. Its value of $w$ at the indicated switch is below $8\times10^{-8}$, excluding any earlier crossing. On every prefix through the switch $\sigma$,
$$
 \int_0^\eta g x\cdot y\,d\eta'\le .54 w(\sigma)^2 .
$$
This follows by integrating $1.08ww'$. The work bound also holds if we switch at the actual first crossing $\tau$ instead, with its own value of $w$.

## 2. After the switch

Let $S(t)=\max_{u\le t}Q_+(u)$ where times in the rest of this note are conformal. The integrated mass-work bound in [the shell model](model.md) holds throughout the interval, **independently** of $S$. Its upper right-hand side is
$$
 1.4\times10^{-11}\sqrt S+1.9\times10^{-6}S
 \le (1.4\times10^{-11})^2/(4\delta)+.0001 S,\qquad\delta=.000098.
$$
Take $X_\sigma\ge|x(\sigma)|$, $w_\sigma\ge w(\sigma)$, $C=2\times10^{-28}+(1.4\times10^{-11})^2/(4\delta)+.54 w_\sigma^2$. The initial energy is included in $C$. Taking the maximum of the exact energy identity over every prefix, using $\lvert g\rvert<1.87$ and $\lvert y\rvert\le\sqrt{2Q_+}/.979$, gives
$$
 .9999 S(t)\le C+\frac{1.87}{.979}\int_\sigma^t |x(u)|\sqrt{2S(u)}\,du .
$$
This also covers a maximum before $\sigma$. Let $Y$ be the square root of twice the right-hand side divided by .9999. Then $\sqrt{2S}\le Y$, $Y(\sigma)=\sqrt{2C/.9999}$ and $Y'\le b|x|$ for $b=1.87/(.979\cdot.9999)$. With $a=c_*/.979$ we have the positive comparison
$$
 X'=a N Y_{\rm up},\qquad Y_{\rm up}'=bX,\qquad X(\sigma)=X_\sigma,\quad Y_{\rm up}(\sigma)=Y(\sigma).
$$
It bounds $|x|$ and $Y$ respectively, by $|x|'\le aN Y$. The table follows from $Q_+\le Y_{\rm up}^2/2$. The proof requires no estimate on $g'$ after the switch. Both propagations use [positive matrix exponential bounds](../HDBLAST_FIRST_PULSE_20261213/window.md), with coordinates rounded up in units of $10^{-40}$.

## 3. A test on the spectrum that actually develops

A large index allowed by the basis can remain almost empty. Define an instantaneous index by
$$
 \nu(\eta)=\frac{\sqrt{\sum n^2 |y_n|^2}}{|y|},
$$
where the sum includes all degeneracies. Set $\nu=0$ at a zero of the field. This is an electric-energy weighted root mean square at each instant. The following test uses its ordinary **time average** from the first $W=10^{-7}$ crossing $\tau$ to any later endpoint in the domain.

| If the average index is at most | The 1% test holds through this many units after crossing |
|---:|---:|
| 3 | 748000 |
| 4 | 650000 |
| 5 | 583000 |
| 6 | 533000 |
| 7 | 494000 |
| 8 | 463000 |
| 9 | 437000 |
| 10 | 415000 |
| 11 | 396000 |
| 12 | 379000 |

For instance, a history crossing at or after 527000 cannot reach 1% before the model ends, even if harmonic 12 supplies the entire electric field thereafter. A crossing at or after 443000 would need a time-averaged index above 8 to reach 1% by the deadline. Late spectral content is a necessary test, without a guarantee of substantial transfer.

To prove the table, switch at $\sigma=\tau$ and use $X_\tau=7.91\times10^{-12}$ from the [crossing window](../HDBLAST_FIRST_PULSE_20261213/window.md) as extended in [the growth proof](growth.md), and $Y(\tau)<1.05\times10^{-7}$. Let $m$ be the candidate upper bound on the average index. Since $|x|'\le a\nu Y$, differentiating $V=(b/(a m))|x|^2+Y^2$ gives
$$
 V'\le 2b(1+\nu/m)|x|Y\le\sqrt{abm}(1+\nu/m)V .
$$
If the average is at most $m$ through an endpoint at elapsed time $d$, then
$$
 2S\le V\le \left[\frac b{am}X_\tau^2+(1.05\times10^{-7})^2\right]
 e^{2d\sqrt{abm}}.
$$
Because $S$ includes all earlier times, it suffices to impose the average condition at that endpoint alone. The checker bounds the exponential from above by $(1-z/2^{30})^{-2^{30}}$ for argument $z$ using upward rounding. This test can be applied to a future coupled simulation without importing a particle production law.
