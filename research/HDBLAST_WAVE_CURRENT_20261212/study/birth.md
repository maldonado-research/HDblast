# Could the passive current pay for the creation of light charged pairs?

**Under a specified local pair-production law, none of the 30 constant-current runs supplies enough power to pay even the rest energy of newly created pairs.** This test is a conditional consistency check on the imposed current. It gives neither a particle yield nor a temperature. A field that responds to the actual charges may never reach the tested strength.

## Assumptions

Use the [single-harmonic wave model](model.md) with $n=3$, $K=1000$, initial classical wave density $10^{-60}$ and constant $0<\nu\le400000$. Put the two quadratures in orthogonal spatial harmonics of **one Abelian field**. This preserves the modal equations and mean stress. It specifies which electric field couples to the particles. An arbitrary choice of color charges could give different results.

Take one Dirac species with trial charge magnitude $q=.303$ and mass $m=.000511$ GeV. The values are electron-like. No coupling of the original gauge sector to electrons has been established. Assume unscreened fields and the locally constant field approximation throughout the test, without suppression by previously produced particles or by coherent interference. The source is the mean number of pairs per physical four-volume. In terms of the nonnegative electric and magnetic invariants $\mathcal E,\mathcal B$ in the frame with parallel fields, use

$$
W=\frac{q^2\mathcal E\mathcal B}{4\pi^2}
\coth\!\left(\frac{\pi\mathcal B}{\mathcal E}\right)
\exp\!\left[-\frac{\pi m^2}{q\mathcal E}\right]
$$

with continuous limits. This is the constant-field mean number rate from [Sheng et al., PDF v2, Eqs. 59–60](https://arxiv.org/pdf/1812.01146v2), distinct from the vacuum decay probability. For the connection between the energy of a particle source and polarization current, see [Gorbar et al., Eq. 20](https://arxiv.org/pdf/1909.10332). This is a hypothesis about particle production in the inhomogeneous, time-dependent field. The comparison below does not establish its accuracy. In particular it requires sufficiently slow variation on the pair formation scales and available empty final states.

Use physical fields $\mathbf E,\mathbf B$, volume mean $\langle\cdot\rangle$ and $\mathcal F=\sqrt6 M_4/L$ with $M_4=2.435\times10^{18}$ GeV and $L=50\times10^{-6}/(1.973269804\times10^{-16})$ GeV$^{-1}$. Thus

$$
\langle|\mathbf E|^2\rangle=\mathcal F^2|Y|^2/a^4,\qquad
\langle|\mathbf B|^2\rangle=\mathcal F^2|X|^2/a^4.
$$

## A lower bound using only mean energies

Let $c=\pi m^2/q$, $f(z)=z\exp(-c/\sqrt z)$ for $z>0$, $f(0)=0$. This function is increasing and convex since
$f''(z)=\exp(-c/\sqrt z)[c/(4z^{3/2})+c^2/(4z^2)]$.
Using $x\coth x\ge1$, $\mathcal E^2-\mathcal B^2=|\mathbf E|^2-|\mathbf B|^2$ and Jensen's inequality gives

$$
\langle W\rangle\ \ge\ \frac{q^2}{4\pi^3}f(D),\qquad
D=\big(\langle|\mathbf E|^2\rangle-\langle|\mathbf B|^2\rangle\big)_+ .
$$

This inequality avoids replacing a nonlinear local rate by its value at the mean field.

## The first crossing

Suppose every new pair draws at least $2m$ from the instantaneous electric power, with no other source or compensating energy return. The model's electric loss rate per physical volume is $\nu\langle|\mathbf E|^2\rangle/(La)$. Paying for births alone therefore requires

$$
\nu\ \ge\ \frac{La q^2m}{2\pi^3}
\frac{D}{\langle|\mathbf E|^2\rangle}\exp(-c/\sqrt D).
$$

Follow a continuous solution with $4.69\le a\le4.71$ through its first crossing of $r_{\rm wave}=(|X|^2+|Y|^2)/(2a^4)=r_*=10^{-25}$ at $t\le.011$. The conformal duration $S=\int dt/a$ is below .002346. Prior to this crossing $|Y|\le4.71^2\sqrt{2r_*}$. Since $X'=3Y$ and $|X_i|=a_i^2\,10^{-30}$,

$$
\frac{|X|}{a^2\sqrt{2r_*}}\le
(4.71/4.69)^2(10^{-17}+3S)<.0071 .
$$

Thus $D> .99989(2\mathcal F^2r_*)$, $D/\langle|\mathbf E|^2\rangle>.99989$ and $c/\sqrt D<.2572$. The prefactor $Laq^2m/(2\pi^3)>899040$, so **$\nu>695000$ is necessary at this crossing**. This exceeds every value in the grid. It does not imply that choosing that larger constant solves the dynamics.

The passive account starts empty and obeys $Z'=\nu|Y|^2$. At and before this crossing,
$Z/a^4\le2\nu S(4.71/4.69)^4r_*<1.91\times10^{-22}$.
The inconsistency therefore appears far below either chosen energy target.

## Allowing energy stored earlier

Alternatively suppose the reservoir can pay later for particles created now, but the pairs survive, none escape and the reservoir must cover their rest energy at the test endpoint. No sign assumption on the instantaneous conduction current is needed. At final radius $a_f$, particle number conservation requires

$$
Z_f \ge \frac{2m a_f L}{\mathcal F^2}\int_0^S a^4\langle W\rangle\,d\eta .
$$

Indeed the physical volume scales as $a^3$ and physical time increments are $La\,d\eta$. Let an overbar denote a conformal time mean, $y=\overline{|Y|^2}$ and $d=(y-\overline{|X|^2})_+$. Bounding $a^2$ in the exponent by $4.71^2$ and using convexity again gives

$$
\nu=\frac{Z_f}{S y}\ge
\frac{L a_f q^2 m}{2\pi^3}\frac{d}{y}
\exp\!\left[-\frac{c\,4.71^2}{\mathcal F\sqrt d}\right].
$$

At any endpoint with $Z_f/a_f^4\ge10^{-20}$ in the same time and radius bounds, $y>5.15\times10^{-21}$. Cauchy–Schwarz applied to $X=X_i+3\int_0^\eta Y\,ds$ yields $\overline{|X|^2}\le2|X_i|^2+9S^2y$. Hence $d/y>.99995$ and the exponent magnitude is below .036. Even this accounting requires **$\nu>866000$**. Annihilation, loss, screening or a changing production law needs separate treatment.

## Check against the stored runs

The 15 rates from 160,000 to 400,000 at both pulses give **30 of 30** wave densities above $10^{-25}$ at the saved arrival stop, at both 4,096 and 8,192 steps. Ten stopped at a first reversal and twenty at the comparison cut. The minimum wave density exceeds $2.54\times10^{-20}$ and the minimum reservoir density exceeds $1.48\times10^{-18}$. Both rates repeated at 16,384 steps also clear both thresholds for both pulses. The numerical stops lie inside the time and radius bounds with contraction at sampled knots. The inequalities presume those bounds throughout the continuous solution. They do not certify continuum errors or predict where a self-consistent current first changes the history.

Run `python -I -B birth.py` beside [waves.py](waves.py). It checks the rounded inequalities with rational arithmetic and reads the stored arrival spectra, keeping the wave and reservoir separate.
