# Which modes first experience stimulated decay?

[Study guide](README.md) · [Calculation](onset.py) · [20 comparisons](onset.csv) · [Free emission](source.md)

**In the four closed examples of the time-local collision model, a low-momentum scalar mode reaches occupation one while less than $7\times10^{-13}$ of the nonhidden energy is visible.** At that instant the local Bose factor $1+f_H$ doubles. Yet the change in the angle-averaged collision term of any parent that crossed the source shell is below 0.0063 in units of its empty-state rate. Both statements include inverse reactions. Neither requires an equilibrium distribution.

There is a serious time-scale warning. Even measured from the imposed empty start, the first such mode has accumulated **less than one free oscillation**. Using an on-shell collision law at that time needs an independent check. This is a consequence of the specified equations and a reason to question their applicability to the earliest modes.

## 1. Collision law without a thermal bath

Take the [initial state and density conventions](bound.md). Use $v=\ln a$ from $a=1$. In this note $N,L,H$ label a heavy fermion, a lepton and a Higgs-like scalar respectively. Their state counts are $640,12,4$, pooling particles and antiparticles. Use equal populations per state within each group, an isotropic spin average, independent parent populations and only $N\leftrightarrow L+H$ between passages. This is a kinetic comparison. The [rank restriction](../HDBLAST_PORTAL_20261215/flavor.md) precludes interpreting the identical rates as the exact dynamics of a degenerate 160-species Yukawa model.

Write $p,E=\sqrt{p^2+\mu^2}$ for parent momentum and energy in units of field mass $m$, and $x,y$ for the corresponding massless scalar and lepton momenta. Set $q=H_{\rm Hub}/(gm)$, $g=5.1\times10^{-7}$, $\mu=0.01$, $q_i=20$, $\eta=\Gamma_N/(\mu m)$ and $\kappa=\sqrt{1-4\mu^2}$. At $p_*=\kappa/2$ take the [single-passage prescription](../HDBLAST_PORTAL_20261215/transport.md)

$$
 s=1-\exp[-\beta J/(\kappa^2 a^3q)],\qquad
 f_N^+=s+(1-2s)f_N^-,\qquad
 J'=-b a^3 s(1-2 f_N^-),\quad b=\kappa^3/\beta .
$$

Here $J=a^3\rho_\phi/\rho_0$, $\rho_0=3M_{\rm Pl}^2(gm)^2$ and $W=a^4\rho_{\rm hidden}/\rho_0$ is constant. All three particle populations start empty. Inverse reactions may fill later incoming shells. At fixed comoving momentum, away from the shell, use

$$
 \mathcal R=f_N(1-f_L)(1+f_H)-(1-f_N)f_L f_H
           = f_N(1-f_L)+f_H(f_N-f_L),
$$

$$
 f_N'=-\frac{\eta\mu^2}{g q E}\langle\mathcal R\rangle,\qquad
 f_H'=\frac{160\eta\mu^2}{g q x^2}
 \int_{\mu^2/(4x)}^\infty \mathcal R\,dy -D_H f_H .
$$

The $L$ equation exchanges $x,y$, replaces 160 by $640/12$ and uses $-D_L f_L$. Evaluate at $E=x+y$. The mean uses a uniform $x$ in $[(E-p)/2,(E+p)/2]$. Counting parent states gives $p^2dp=Ep\,dE$. Time dilation and the angular interval cancel $Ep$, leaving $dE=dy$ at fixed $x$. The condition $xy\ge\mu^2/4$ selects precisely this interval. Quantum statistics give the useful pointwise inequality

$$
 f_N-f_L\ \le\ \mathcal R/(1+f_H)\ \le\ f_N .
$$

The lower remainder is $(1-f_N)f_L/(1+f_H)$. Assume a regular solution with finite moments, $0\le f_N,f_L\le1$, $f_H\ge0$ and continuous daughter occupations with an attained first threshold. We bound such solutions up to that threshold. Existence through arbitrary times is a separate question.

For the closed test set $D_H=D_L=0$. To test removal, allow any nonnegative lepton loss and $0\le D_H\le c T_{\rm eff}/H_{\rm Hub}$, with lost energy transferred to massless spectators that never return. Here $T_{\rm eff}=(30\rho_{\rm vis}/(106.75\pi^2))^{1/4}$ merely expresses all visible energy including spectators in temperature units. The trial $c=0.001$ is a sensitivity test. Actual elastic scattering with return flux, screening, finite widths and coherent flavour evolution are outside these estimates.

## 2. Excluding an earlier crossing at every momentum

Fix a horizon $T$ in log expansion. For $0\le v\le T$, the maximum debit from the field and the nonnegative total pressure give

$$
 J\ge j= q_i^2-W-b(e^{3T}-1)/3>0,\qquad
 Q=\sqrt{j+W e^{-T}},\qquad Qe^{-3v/2}\le q(v)\le q_i e^{-3v/2}.
$$

The lower bound retains just the field and hidden energy. Define $C=\eta\mu^2/(gq_i)$ and $C_1=\eta\mu^2/(gQ)$. Each source particle costs $m/2$. The comoving parent count cannot exceed twice the net field debit by the [count identity](bound.md), which becomes an inequality under lepton losses. Using the 640 states gives

$$
 \int_0^\infty p^2 f_N\,dp\le p_*^3(1-e^{-3v})/3\le p_*^3 v .
$$

Consider any part of this parent distribution with moment at most $d p_*^3 v$. Its positive contribution to the growth of $\ln(1+f_H)$ is bounded above by integrating $f_N$ in place of $\mathcal R/(1+f_H)$. For $x=k e^{-v}$ and $r=0.26$ split by comoving momentum.

* If $k\le r\mu/2$, then $E\ge E_{\min}=x+\mu^2/(4x)$ and $p\ge p_{\min}=\mu^2/(4x)-x$. Use $dE=p\,dp/E$ and $1/(x^2p_{\min} E_{\min})\le16/[\mu^4(1-r^4)]$.
* Otherwise $1/x^2\le4e^{2T}/(r\mu)^2$. Filling the lowest momenta first maximizes $\int f_N\,dp$ at fixed second moment and unit cap, so $\int f_N\,dE\le(3d p_*^3 v)^{1/3}$.

Thus through any time up to $T$ an upper bound is

$$
 A(T,d)=160 C_1 e^{3T/2}\max\left\{
 \frac{16d p_*^3 T^2}{2\mu^4(1-r^4)},
 \frac{4e^{2T}}{(r\mu)^2}(3d p_*^3 T)^{1/3}\frac{3T}{4}
 \right\}.
$$

For threshold $B$, put $\lambda=\ln(1+B)$. If $A(U,1)<\lambda$, with $Q$ computed for $U$, the first attainment must be later than $U$. No monotonicity of the actual occupations is needed.

## 3. Forcing a crossing by a deadline

Suppose $f_H\le B$ everywhere through $T$. On the shells already crossed, $p_*e^{-v}\le p\le p_*$,

$$
 f_N\ge F=1-\exp[-\beta j e^{-3T/2}/(\kappa^2 q_i)]
               -2(1+B)C_1 e^{5T/2} T .
$$

Indeed $|\mathcal R|\le 1+B$, the parent energy along such a trajectory is at least $e^{-T}/2$, and the jump has slope of magnitude at most one in the incoming occupation. The errors from collisions before and after crossing add over a total interval no longer than $T$.

Use $c_\pm=(1\pm\kappa)/4$. Pick $T<t<2T$, $k=c_- e^t<c_+$ and $y_0=c_+ e^{-t}>\mu/2$. At time $v$, all crossed shells with birth time $z\in[\max(0,2v-t),v]$ allow this scalar. Indeed their comoving upper edge is at least $c_+ e^z$ and their lower edge at most $c_- e^{2v-z}$. The corresponding lepton satisfies $y\ge\mu^2/(4x)\ge y_0$. With $R_*=\sqrt{1+4\mu^2(e^{2T}-1)}$, the energy Jacobian $dE/dz=p^2/E\ge\kappa^2 e^{z-v}/(2R_*)$ therefore gives

$$
 \int_{E_{\min}}^\infty f_N\,dE
 \ge \frac{\kappa^2 F}{2R_*}(1-e^{-\min(v,t-v)}).
$$

For any $y\ge y_0$, earlier physical momenta on that trajectory are at least $y$. Use $\mathcal R\le(1+B)f_N$, $p_{\min}\ge y[1-(\mu/(2y_0))^2]$ and $E_{\min}\ge y$ in the lepton equation. This bounds the time derivative from above by a constant times $v/y^4$. Integrating first over time and then momentum yields

$$
 \int_{y_0}^\infty f_L\,dy\le J_L v^2,\qquad
 J_L=\frac{(640/12) C_1(1+B)p_*^3 e^{3T/2}}{6[1-(\mu/(2y_0))^2]y_0^3}.
$$

Putting these bounds together gives a lower bound on integrated logarithmic gain before the explicit sink,

$$
 G=\frac{160 C}{k^2}\int_0^T e^{7v/2}
 \left[\frac{\kappa^2 F}{2R_*}(1-e^{-\min(v,t-v)})-J_L v^2\right]dv .
$$

The bracket is concave, starts at zero and is checked positive at $T$. This sign permits use of the upper bound on $q$ in a lower bound on gain.

Write $w=\rho_{\rm vis}/\rho_0$. The gross forward energy source bounds $w'+4w$ by $2b C_1 e^{3T/2}(1+B)v$ since the time dilation cancels the energy per decay. Thus $w\le b C_1 e^{3T/2}(1+B)v^2$. Set

$$
 t_c=\left(\frac{90}{106.75\pi^2}\frac{160\beta}{24\pi^2}\right)^{1/4},\qquad
 D=\frac{2 t_c}{3gQ}[b C_1(1+B)]^{1/4} T^{3/2} e^{15T/8}.
$$

Then $\int_0^T T_{\rm eff}/H_{\rm Hub}\,dv\le D$. Consequently **$G-cBD/(1+B)>\lambda$ contradicts survival below threshold through $T$**. The fraction of nonhidden energy visible at first attainment is at most $b C_1(1+B)e^{9T/2}T^2/j$, using only the field in the denominator.

## 4. Locating the first mode and measuring its phase

A test momentum that proves an upper time limit need not be first. To localize **any** first mode, note that the crossed shells alone account for at least the fraction $F$ of the parent moment upper bound $p_*^3(1-e^{-3v})/3$. Hence all other shells together contribute at most $\Delta=A(T,1-F)$ to logarithmic gain before first attainment. The table checks $\Delta<\lambda$ in all 20 cases.

Crossed shells can only contribute when $k e^{-v}\ge c_-$. Their total energy interval has width at most $\kappa^2 v/2$, since $p^2/E$ increases up to $\kappa^2/2$ on these shells. Thus $k>c_-$ and, for $z=\min(T,\ln(k/c_-))$,

$$
 \lambda-\Delta\le 40 C_1\kappa^2 z^2 e^{7z/2}/k^2 .
$$

Using $k\ge c_- e^z$ for one direction and $z\le T$ for the other gives

$$
 k_{\min}=c_-\exp\left[c_-\sqrt{\frac{(\lambda-\Delta)e^{-3T/2}}{40 C_1\kappa^2}}\right]
 \le k\le
 \sqrt{\frac{40C_1\kappa^2 T^2 e^{7T/2}}{\lambda-\Delta}}=k_{\max}.
$$

For a massless mode its free phase since the start is $\Phi=\int_0^{v_{\rm hit}} k e^{-v}/(gq)\,dv$. The time and momentum brackets imply

$$
 \frac{2k_{\min}}{gq_i}(e^{U/2}-1)\le\Phi\le
 \frac{2k_{\max}}{gQ}(e^{T/2}-1).
$$

| $\eta$ | First $f_H=1$ in $\ln a$, closed | $10^5 k$ at first attainment | Upper phase (rad) | First $f_H=100$, closed |
|---:|---:|---:|---:|---:|
| $10^{-10}$ | 0.1828–0.255 | 5.948–9.477 | 2.528 | 0.4006–0.760 |
| $10^{-8}$ | 0.02065–0.0215 | 5.105–5.310 | 0.113 | 0.05205–0.0574 |
| $10^{-6}$ | 0.002094–0.00211 | 5.011–5.039 | 0.01043 | 0.00539–0.00548 |
| $10^{-4}$ | 0.0002097–0.000211 | 5.001–5.042 | 0.001043 | 0.000541–0.000545 |

The momentum and phase columns refer to **unit** occupation. The lower emission edge $c_-m$ is only about $4.90 H_i$. A second rapid scale comes from the [parent crossing](../HDBLAST_PORTAL_20261215/transport.md). With detuning slope $H_i\kappa^2m/2$, an inverse square root of the slope corresponds to $\Delta v\sim\sqrt{2gq_i}/\kappa\simeq0.00452$. Both faster unit deadlines are shorter. This is a characteristic scale, without a strict duration bound. Neither phase nor detuning alone determines a collision memory time. A calculation with finite production duration, unequal-time correlations and medium dispersion could move or erase these thresholds. The estimates identify which modes and time scales need that test.

## 5. How much can this change a parent rate?

Until first attainment, split the gross forward count integral into crossed parents with $1/E\le2e^T$ and the rest with $1/E\le1/\mu$. Let $\epsilon=1-F$. Ignoring dilution gives the following upper bound per parent state on the moment of emitted particles of each kind,

$$
 P=(1+B)C_1 e^{3T/2}p_*^3(2e^T+\epsilon/\mu)T^2/2 .
$$

Indeed the moment bound in section 2 supplies $p_*^3v$ and the part outside crossed shells is at most $\epsilon p_*^3v$. Inverse reactions and loss terms reduce net counts. Thus $\int x^2 f_H\,dx\le160P$ and $\int y^2 f_L\,dy\le(640/12)P$. Filling the lowest momenta first at caps $B,1$ bounds the angular means for every crossed parent, whose interval width is at least $p_*e^{-T}$,

$$
 M_H=(480 P B^2)^{1/3} e^T/p_*,\qquad
 M_L=(160 P)^{1/3}e^T/p_* .
$$

Since $-f_L-\epsilon f_H\le\mathcal R-f_N\le f_H$ on these shells,

$$
 |\langle\mathcal R\rangle-f_N|\le\max(M_H,M_L+\epsilon M_H).
$$

For $B=1$ the four closed upper bounds are 0.006291, 0.003659, 0.003487 and 0.003475, rounded upward. They concern the dimensionless rate at a given parent occupation. They do not bound accumulated heating at later times. A large local factor can matter little to an angular integral.

## 6. Can a finite observation interval resolve the decay energy?

A separate consistency test uses the full energy mismatch. Take a parent after its shell crossing and the comoving scalar mode that first reaches $B$ in the kinetic model. Hold both momentum directions fixed. With physical momenta in units of $m$ its free mismatch and phase satisfy

$$
 \delta(v)=E-|\mathbf p-\mathbf x|-x,\qquad
 \theta'(v)=\delta(v)/(gq).
$$

All rows have $k_{\max}<p_*$, hence $x<p$. The triangle inequality and the lower bound on the crossed parent momentum give

$$
 -2x\le\delta(v)\le E-p=\frac{\mu^2}{E+p}\le2 c_- e^v .
$$

For any two times between birth and first attainment the phase difference therefore has magnitude at most

$$
 S_\theta=\max\left(2\Phi_{\max},\frac{4c_-}{5gQ}(e^{5T/2}-1)\right).
$$

This applies to **every angle**, including those off the energy shell. For any real nonnegative integrable weight $w$ of nonzero integral on that interval and $S_\theta<\pi$, rotating the phase to the center of its range and projecting onto the real axis gives

$$
 \frac{|\int w(v)e^{i\theta(v)}\,dv|^2}{(\int w(v)\,dv)^2}\ge\cos^2(S_\theta/2).
$$

In the three faster closed examples at $B=1$ the lower bounds are 0.98739, 0.99989 and 0.9999989, respectively, rounded down. Oscillatory cancellation in this simple finite-duration integral can barely distinguish emission directions by the predicted first crossing. For the slowest example the bound is uninformative. The table uses zero when $S_\theta\ge\pi$.

This diagnostic tests phase averaging at fixed momenta. Its ratio is neither a decay probability nor a correction factor for the Boltzmann rate. It omits initial correlations, complex spinor weights, rescattering, additional phases and medium effects. The next calculation should start before the imposed switch, resolve the parent production interval and compare a finite-time transition probability with the on-shell result as the interval grows.

## Reproduction and scope

Run **python3 -I -B onset.py** with SciPy and mpmath. Add **--write** to rebuild [onset.csv](onset.csv). The [seed table](../HDBLAST_SEQUENCE_20261215/late.csv) supplies the decimal inputs. All witnesses are fixed before evaluation. The program uses 45-decimal mpmath interval arithmetic on the inequalities and an elementary antiderivative split at $t/2$, checked against a separate SciPy quadrature. It tests signs before rounding to CSV. These checks address arithmetic in a specified model. They cannot quantify uncertainty in the initial state or collision law.

The rows give $\eta,B,c,U,T,t,k_{\rm trial}$, then early margin $\lambda-A(U,1)$, $G$, $cBD/(1+B)$, late margin $G-cBD/(1+B)-\lambda$, $F$, $J_LT^2$, $D$, the visible fraction bound, $\Delta$, both momentum limits, both phase limits, the mean rate correction bound, the mismatch phase span and the finite-duration coherence lower bound. The closed tests use $B=1,10,100$. The removal cases use $B=1,10$. Even with that removal the unit deadlines are 0.260, 0.0216, 0.00212 and 0.000212. Larger rates or repopulation require separate estimates.
