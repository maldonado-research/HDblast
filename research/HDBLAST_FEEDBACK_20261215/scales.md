# Can the soft modes resolve the assumed emission law?

**More than 98.1% of the net increase in the normalized inverse-momentum source comes from Higgs momenta with less than 0.059 radians of available free phase.** In the same band, the classical rate of first collisions exceeds eight times the particle energy in natural units. This is a test of scale separation in the prescribed model. A calculation with finite production times is needed to determine the actual change in the source.

## 1. Locating the increase

Keep the [moving source](../HDBLAST_KINETICS_20261215/spectrum.md) and the [single evaluation of the quantum factors](../HDBLAST_KINETICS_20261215/statistics.md) on its classical history at $t=\ln a=0.001$. Let $y$ be the Higgs momentum at emission in units of the oscillating field mass $m$, $k=e^t y$ its comoving value, $L=(1-\sqrt{0.9996})/4$, $R=1/2-L$, and $W=R-L$. In the forward assignment the probability density of $y$ on $[L,R]$ is $w_H=2(R-y)/W^2$. Write $D=1/y+1/(1/2-y)$, $G=(1-\ell)(1+h)$ for the forward factor with lepton and Higgs occupations $\ell,h$, and angle brackets for averaging with $w_H$. The earlier estimate gives $R_0=\langle G\rangle>1$ and

$$
 \Delta=\frac{\langle D(G/R_0-1)\rangle}{\langle D\rangle}>0.656,
 \qquad \langle D\rangle=2\log(R/L)/W .
$$

This statistic holds the total pair rate fixed. Let $\Delta_{\le Y}$ denote the same integral restricted to $y\le Y$, with the original denominators. Since $G/R_0-1\le h$, $w_HD\le1/(W^2 y)$ and $h\le40\beta C t^2/(Wy^2)$, the contribution from the complement satisfies

$$
 \Delta-\Delta_{\le Y}
 \le\frac{10\beta C t^2}{W^2Y^2\log(R/L)} .
$$

Here $C=0.000663201231$ and $\beta=1.4773856488888$. This bound also applies to the integral of the positive part on the complement. The fraction below refers to the **net excess**. Signed contributions need not each be positive.

## 2. Phase available from the start

Take $H/m=20g e^{-3n/2}$ at e-fold $n$ with $g=5.1\times10^{-7}$. A freely propagating massless mode has $E_k/m=ke^{-n}$. With proper time $\tau$ and $\hbar=1$ the phase available since the prescribed empty start is

$$
 \Phi(k,t)=\int_0^t E_k\,\frac{d\tau}{dn}\,dn
 =\frac{2k}{20g}(e^{t/2}-1)
 \le\frac{kt}{20g(1-t/2)} .
$$

Later creation gives less phase. This integral tests the time available to resolve an energy of order $E_k$. Even when $E_k/H>1$, a short observation interval can fail that test.

There is a sharper angular check for a simple finite production window. Propagate a parent of mass $0.01m$ freely backwards from physical momentum $m\sqrt{0.9996}/2$ at observation. Its momentum magnitude $P$ was at least this large earlier. Its energy excess over momentum satisfies $0<E_P-P\le2Lm\le2 E_k$ for every tested mode. The second daughter is massless. By the triangle inequality, at **every** emission angle

$$
 E_P-P-2E_k\ \le\
 \delta\omega=E_P-|\mathbf P-\mathbf p_k|-E_k
 \ \le\ E_P-P,\qquad |\delta\omega|\le 2 E_k .
$$

On any subinterval since the start, the phase $\theta=\int\delta\omega\,d\tau$ spans at most $2\Phi$. For a real nonnegative amplitude envelope $b$ of nonzero integral, project onto the midpoint of that phase arc. When $\Phi<\pi/2$,

$$
 \left|\frac{\int b(\tau)e^{i\theta(\tau)}d\tau}
                  {\int b(\tau)d\tau}\right|^2
 \ge\cos^2\Phi\ge 1-\Phi^2 .
$$

For $Y=0.000600072$ this exceeds 0.9965 at every angle. The oscillating phase alone therefore produces almost no angular suppression relative to zero mismatch in that window. An energy-conserving angular delta cannot be justified by this phase averaging. Spin factors, complex amplitudes, earlier preparation, a medium and additional decoherence could affect the result. The inequality does not calculate a decay probability.

## 3. An independent check from the same classical collision law

Let $\mathcal R(t)=\int d\nu/k$ for the unprocessed comoving population, and $Z$ be the optical depth variable of the moving source. It obeys $Z'=160\beta e^{t/2}\mathcal R/(20\pi g)$ at cross-section coefficient $16\pi$. A particle has probability rate $\Gamma_{\rm hit}=HZ'/k$ of undergoing its first collision per unit proper time. Hence

$$
 \frac{\Gamma_{\rm hit}}{E_k}=\frac{160\beta}{\pi k^2}\mathcal R .
$$

A lower bound on $\mathcal R$ follows from the survival calculation. Omitting losses gives $Z(t)\le A t^3$ with $A=4(7460000)C(9.2104)/(3\cdot0.49989)$ as in the [occupancy test](../HDBLAST_KINETICS_20261215/pauli.md). Keep only particles born at e-fold $u$ with physical momentum in mass units $p\in[p_0,p_1]=[0.000125,0.49]$. Their survival is at least $1-At^3/p$ because their comoving momentum is $e^u p$. Using the birth rate $8Cu e^{-u}$ and uniform density $1/W$,

$$
 \mathcal R(t)\ge\int_0^t\frac{8Cu e^{-2u}}{W}
 \int_{p_0}^{p_1}\frac{1-At^3/p}{p}\,dp\,du
 >8Ct^2(1-2t)\left(8.27-\frac{At^3}{p_0}\right).
$$

Here $\log(p_1/p_0)>8.27$, $W<1/2$, and $0<t\le0.001$. The rate bound does not extrapolate a differential equation for the modified source. All quantities are evaluated on the original classical history.

| Physical upper momentum $Y$ | Lower bound on $\Delta_{\le Y}/\Delta$ | Upper bound on phase | Lower bound on $\Gamma_{\rm hit}/E_k$ |
|---:|---:|---:|---:|
| 0.000600072 | 98.19% | 0.059 | 8.05 |
| 0.00170 | 99.775% | 0.167 | 1.003 |
| 0.01018 | 99.9937% | 1 | 0.0279 |

For the first row there is no interval that is both long compared with an inverse soft energy and short compared with the inverse of the local encounter rate. The rate describes a **first collision tag**. Identifying it with a propagator width would require a microscopic calculation. In particular the results do not imply that all local kinetic models fail, or that a mode is forbidden before it acquires a specified phase. Conformally massless free propagation itself need not fail at small phase.

## 4. A conditional mass threshold

At the observation time, keep the parent energy and momentum fixed and allow a hypothetical scalar dispersion $E_H/m=\sqrt{y^2+b^2}$, where $b$ is its effective mass divided by $m$. For a second daughter with energy at least its momentum magnitude, exact two-body energy and momentum conservation require
$$
 \sqrt{y^2+b^2}-y\le2L,\qquad b^2\le4L(y+L).
$$
Consequently $b\ge0.000361$ would remove the entire first momentum band as an on-shell channel at those parent kinematics. This is a threshold for a particular dispersion. The plasma mass remains undetermined. The original weights and occupation histories cannot be retained as a prediction after the dispersion changes.

Run **python3 -I -B scales.py** for rational checks using the stated input bounds from the original single evaluation. The script also checks the phase and encounter rate for the earlier comoving bands used in the occupancy test. No phase cutoff is used in this note.
