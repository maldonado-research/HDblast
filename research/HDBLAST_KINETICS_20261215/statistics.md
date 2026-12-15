# Can quantum statistics change a source without adding much energy?

[Study guide](README.md) · [Occupation test](pauli.md) · [Rational bounds](statistics_bound.py) · [Direct integration](statistics_check.py)

A count or energy measurement could miss a large change in the low-momentum particles that control a collision integral. Here is a test at one time, $t=\log a=0.001$. Hold the classical distribution fixed and evaluate the forward emission rate once with the final-state quantum factors. The pair supply changes by **less than 0.628%**. After normalizing back to the same pair supply, the injection of the inverse momentum moment still increases by **more than 65.6%**.

| Quantity relative to the classical source | Bound | Numerical estimate |
|---|---:|---:|
| Pair rate and energy injection | 1.00252 to 1.00628 | 1.00363749 |
| Injection of the inverse momentum moment | above 1.667 | 1.80905786 |
| Same moment with pair rate held fixed | above 1.656 | 1.80250128 |

These are source ratios. They do not give a change in the accumulated collision rate, a temperature or an expansion limit. This GitHub supplement follows [the archived calculation](https://zenodo.org/records/25236515).

## 1. Which statistical factors?

Use the directional law $\alpha=1$ from [the occupation calculation](pauli.md). Use the unprocessed particles alone, with equal populations within the 12 lepton states and within the four Higgs states. Assume factorized receiving occupations and a species-independent classical optical history. The two emitted energies remain correlated. No claim is made that a physical parent produces this directional law, that the previously processed particles can be ignored in nature or that the background is a solution after these factors are included.

Let $y$ denote the Higgs momentum in physical mass units at birth. The lepton gets $1/2-y$. On $[L,R]$ their physical momentum densities are $w_H(y)=2(R-y)/W^2$ and $w_L(y)=2(y-L)/W^2$, respectively, $W=R-L$. In a pair average use $w_H(y)dy$, sampling just once per pair. Put
$$
 h=f_H(t,e^t y),\qquad \ell=f_L(t,e^t(1/2-y)),\qquad
 G=(1-\ell)(1+h),\qquad D(y)=1/y+1/(1/2-y).
$$
The forward factor $G$ is that of a fermion decaying into a fermion and a boson. See [Hahn-Woernle, Plümacher and Wong, Eq. 9](https://arxiv.org/html/0907.0205v2#S3.E9) for the forward and inverse terms in leptogenesis. Equal mean populations alone do not imply factorization. For correlated occupations the mean product also contains a term equal to minus their covariance.

Define $R_0=\langle G\rangle$, $R_1=\langle DG\rangle/\langle D\rangle$. Every pair carries energy $1/2$, so $R_0$ measures the change in both emitted count and energy. Symmetry gives $\langle D\rangle=2\log(R/L)/W$. The conversion to comoving inverse momentum introduces a common factor $e^{-t}$ that cancels. For the [classical first-collision law](spectrum.md) the optical slope depends on $\int d\nu/k$. We are changing the **injection** into this moment. If we divide the forward weights by $R_0$, the new pairs carry exactly the original energy and the ratio of moment injections becomes $R_1/R_0$.

## 2. An independent lower bound from a short interval

Retain the constants and optical variable of [the moving source](spectrum.md). The scalar occupation at $k=e^ty$ is
$$
 h=\frac{10\beta}{k^2}\int_0^t 4Cu e^{-2u}
 w_H(k e^{-u})\,\exp[-(Z(t)-Z(u))/k]\,du ,
$$
where the density vanishes outside its birth support. Use the same formula for the lepton with $10\beta$ replaced by $40\beta/12$ and $w_L$ at the companion momentum.

Dropping all attenuation gives $\ell\le\delta<0.000262$ by the forward bound in [the occupation test](pauli.md) at the present $t$. Also $h\le40\beta Ct^2/(Wy^2)$, so
$$
 \langle h\rangle\le \frac{80\beta Ct^2}{W^2 L}<0.00628 .
$$
The last inequality is on the mean. Individual soft modes can have much larger occupancy.

Set $L_1=0.000050006>L$ and restrict the Higgs momentum to $[L_1,12L_1]$. Every such mode is on the common support throughout its history. Divide into 704 cells of width $L_1/64$. On one cell $[l,r]$ put
$$
 w_-=8(1/2-L_1-r/(1-t)),\qquad
 Q=10\cdot1.477\cdot2Ct^2w_-(1-2t)^2
 \sum_{j=0}^{11}\frac{(-b/l)^j}{j!},\qquad b=3At^3/5 .
$$
Both $w_H(y)$ and $w_H(k e^{-u})$ exceed $w_-$. The same [Jensen bound](pauli.md) with $Z(t)-Z(u)\le A(t^3-u^3)$ gives $h\ge Q/y^2$. One factor $1-2t$ accounts for the birth scale and one for the conversion to comoving momentum. The polynomial underestimates $e^{-b/l}$.

Use $D\ge1/y$ and integrate each cell exactly. The nonnegative remainder outside this band can be omitted for these lower bounds,
$$
 \langle h\rangle\ge\sum w_- Q (l^{-1}-r^{-1}),\qquad
 \langle Dh\rangle\ge\sum w_- Q (l^{-2}-r^{-2})/2.
$$
Substitute into $G\ge(1-\delta)(1+h)$ to obtain the first two lower bounds. Dividing the second by the upper bound on $R_0$ yields the third. This argument does not integrate a fitted numerical spectrum.

## 3. Including the reverse term at the same momenta

As a separate check take a fermionic parent occupation $0<P\le1$ and equal transition weights for each channel and its reverse. Hold the classical forward weight fixed as the denominator. Including inverse decay replaces the forward factor by
$$
 G_P=(1-\ell)(1+h)-\frac{1-P}{P}\ell h
     =1-\ell+h(1-\ell/P).
$$
This tests the matched parent modes and angles in the example. It does not sum inverse production into other parent momenta. The occupation of the parent is an additional assumption. The given energy history alone does not fix it.

If $P\ge0.01$ in every tested mode, the last coefficient is at least $1-\delta/0.01$. The same sums imply $1.0024<R_0<1.00628$, $R_1>1.649$ and $R_1/R_0>1.639$ for this net comparison. The value 0.01 is illustrative. For smaller $P$ the reverse term can matter much more. This check does not implement a full detailed-balance evolution.

For constant $P$ a weighted ratio equals one at $P=\langle\ell h\rangle/\langle h-\ell\rangle$, using the corresponding normalized measure. Numerical quadrature places this sign change of the correction near $4.49\times10^{-8}$ for pair injection and $2.11\times10^{-8}$ for inverse momentum injection. The actual parent population remains undetermined.

As a check on the reverse factor, substitute Fermi–Dirac occupations for the parent and lepton and a Bose–Einstein occupation for the Higgs at the same temperature and zero chemical potentials. Energy conservation gives $P(1-\ell)(1+h)=(1-P)\ell h$ for every allowed pair. The code checks this identity on 15 thermal examples, separately from the nonthermal injection test.

## 4. Checks and next step

Run `python3 -I -B statistics_bound.py` and `python3 -I -B statistics_check.py` in this directory. The first uses rational bounds. The second reconstructs the optical history using the birth-time solver, integrates over earlier births and then integrates over the two correlated daughter momenta. The integration uses the logarithm of the smaller momentum and splits at the moving birth boundary. Increasing the optical mesh from 512 to 1,024 intervals and the quadrature from 72 to 96 nodes changed the displayed forward ratios by less than $4\times10^{-10}$ in the reported run. These convergence checks are numerical evidence.

A self-consistent evolution would need to let the modified source change the occupancies, evolve processed particles, include allowed inverse channels, and couple back to the parent. In particular, final-state factors in the emission reaction say little about the statistical factors in later scattering without specifying the outgoing states.
