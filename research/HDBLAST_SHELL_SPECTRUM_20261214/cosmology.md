# Could the first expansion reach a hot universe?

**The tested histories fail an expansion requirement before any wave amplitude is fitted.** We separate three questions. Does the shell keep expanding after a turn? How large would it have to be at a specified radiation temperature? At what frequencies could its angular modes appear today if expansion were sustained by another mechanism?

## 1. The physical ruler

Let $a$ be the dimensionless shell radius in units of the anti-de Sitter length $L$, $R=aL$ its physical radius and $H=\dot a/a$ the dimensionless proper Hubble rate. Time in the shell equations is proper time in units $L/c$. Then $v=aH=R H_{\rm phys}/c$ is dimensionless. It measures the change of the curvature radius and can exceed one without any superluminal material motion.

**Embedding assumption.** Identify the round three-sphere with a complete closed Friedmann spatial section. Use the same comoving labels to the present. In particular $K=|\Omega_{K0}|>0$ with $\Omega_{K0}=-K$. The present radius and dimensionless expansion obey

$$
 R_0=\frac{c}{H_0\sqrt K},\qquad v_0=K^{-1/2}.
$$

Use $H_0=70$ km/s/Mpc and $K=.01,.001,.0001$ as benchmarks. These are sensitivity tests. [Planck 2018 with BAO](https://arxiv.org/html/1807.06209#S7.SS3) reported $\Omega_K=0.001\pm0.002$ in a curvature extension. [ACT DR6, section VII.1](https://arxiv.org/html/2503.14454v1#S7.SS1) reports $0.0019\pm0.0015$ in one combined analysis. These estimates depend on the background and data combination. Neither favors the closed benchmark $-.01$. We include that value because it gives a relatively small radius and a relatively high frequency for each fixed degree. The exactly flat case is outside the finite-radius identification.

At $K=.01$ the radius is 42.827494 Gpc and $v_0=10$. The [continuation test](afterturn.md) bounds the maximum positive $v$ below .0034 on the specified histories and excludes a subsequent turn while its assumptions remain valid. Even the present expansion rate alone is incompatible with following one of those solutions unchanged.

## 2. A growth inequality with an explicit mass term

On the expanding branch from a smooth minimum $a_b$ use the [post-input shell equations](../HDBLAST_ECHO_GEOMETRY_20261213/gr.md#1-shell-data-and-exact-constraint) with no further incident flux. Let $e\ge0$ be the matter density in tension units, $p$ the corresponding pressure, $\mathcal W=3(e+p)\ge0$, $P_r\ge0$ the departing power and $M\ge M_b\ge0$ the bulk mass parameter. The mass is nondecreasing when $1+e-H>0$. Define $F=H^2+a^{-2}$. Then

$$
 F=e(2+e)+M/a^4,\qquad
 \dot F=-2H\left[(1+e)\mathcal W+P_r+2M/a^4\right].
$$

Integrating from $H_b=0$ and retaining the smallest allowed mass gives

$$
 F(a)\le a_b^{-2}-M_b(a_b^{-4}-a^{-4}).
$$

In terms of $y=(a/a_b)^2$, $\mu=M_b/a_b^2$ and $N=\ln(a/a_b)$,

$$
 \boxed{1+v^2\le (1-\mu)y+\mu/y\le y=e^{2N}.}
$$

A regular minimum with positive acceleration requires $\mu<1/2$ by the acceleration equation. A constant vacuum component with zero outgoing power attains the first inequality. The result requires the energy and flux signs throughout the expansion being compared. New injection, a change of gravitational law or discontinuous expansion can change it.

## 3. Thermal inventory of the whole sphere

Use natural units $\hbar=c=k_B=1$ for energy and entropy. Matching ordinary low-density gravity fixes the tension $\sigma=6\bar M_4^2/L^2$ where $\bar M_4=2.435\times10^{18}$ GeV. Suppose a bath has energy density $\rho_h=\pi^2 g_\rho T_h^4/30\le \sigma e_h$. Assume conserved comoving thermal entropy in the same spatial volume after that epoch. Then

$$
 R_h=R_0\frac{T_{\gamma0}}{T_h}
 \left(\frac{g_{s0}}{g_{sh}}\right)^{1/3},\qquad
 Y=\frac{\rho_h R_h^2}{3\bar M_4^2},\qquad
 1+v_h^2\ge Y .
$$

The final inequality follows from nonnegative $e^2$ and mass terms in the constraint. The same lower bound follows from ordinary closed Friedmann evolution with nonnegative additional densities. This extends the earlier [one-Hubble-volume inventory](https://github.com/maldonado-research/HDblast/blob/0fa5a9465c2712f2779ffbd2ecfb2ce15d49eda2/research/HDBLAST_DIRECTIONAL_BIRTH_20261121/cosmology/BUDGET.md) to a specified present curvature radius and to growth between a minimum and a hot slice.

For $Y>1$ we need $N\ge\frac12\ln Y$. With known $\mu<1/2$, the larger root gives

$$
 y\ge \frac{Y+\sqrt{Y^2-4\mu(1-\mu)}}{2(1-\mu)} .
$$

For a bath made from the shell, $\dot e=-H\mathcal W-P_r\le0$ on expansion, so $\rho_h\le 6\bar M_4^2 e_b/L^2$. This implies

$$
 \boxed{L\le\frac{\sqrt{6 e_b}\bar M_4}{\sqrt{\rho_h}},\qquad
 y\ge\frac{Y}{2e_b a_b^2}
 =Y\frac{1+e_b/2}{1-\mu}.}
$$

This last inequality excludes using dark bulk mass as ordinary radiation. Converting an entire constant component into the specified bath saturates it.

Use [Fixsen's](https://arxiv.org/abs/0911.1955) $T_{\gamma0}=2.72548$ K, $g_{s0}=43/11$ in the ideal decoupled-neutrino approximation and $g_{sh}=g_\rho=10.75$ at 5 and 10 MeV, 106.75 at 1 TeV. The [calculation](cosmology.py) uses $k_B=8.617333262\times10^{-14}$ GeV/K, $\hbar c=1.973269804\times10^{-16}$ GeV m and $1$ Mpc $=3.0856775814913673\times10^{22}$ m.

| Temperature | Required $v_h$ at least, approximate | General minimum $N$ | Minimum $N$ with mass | Minimum $N$ with shell energy |
|---|---:|---:|---:|---:|
| 5 MeV | $2.50\times10^9$ | 21.641 | 21.942 | 21.945 |
| 10 MeV | $5.01\times10^9$ | 22.334 | 22.635 | 22.638 |
| 1 TeV | $7.34\times10^{14}$ | 34.229 | 34.531 | 34.534 |

Values are rounded for $K=.01$. The last two columns use the illustrative minimum below. [All nine benchmarks](thermal.csv) use the same $H_0$. Making $K$ ten times smaller adds $\frac12\ln 10$ to the general minimum. The 10 MeV example requires a radius increase by at least a factor of five billion.

These temperatures are conditional checkpoints. [Barbieri and collaborators](https://arxiv.org/abs/2501.01369) find a 5.96 MeV reheating bound at 95% confidence in their setup. [Akita and collaborators](https://arxiv.org/abs/2610.36062) examine a different neutrino and electron decay scenario allowing lower temperatures. No universal reheating temperature is inferred here. If later entropy increases by a factor $\Delta$, the inferred $R_h$ falls by $\Delta^{1/3}$ and the general minimum by $\frac13\ln\Delta$ at fixed other inputs. Late entropy production would itself need a physical model.

## 4. A changed pressure law that reaches a hot slice

Replace the entire matter evolution at a minimum by an effective component with $p=-e_b$, no outgoing flux and constant $M=M_b$. This deliberately favorable control switches off the earlier delayed force. Assume continuity of $a,H,e,M$ at the switch. The pressure and acceleration may change by a finite step. The first-order energy law and the junction constraint are then preserved on both sides. How to generate that stress from the incident pulse is unsolved.

Take $a_b=4.564736$ and $M_b=9.429262$, rounded near the numerical minimum of history 0 at reflection amplitude $-.3$. Set $\lambda=(1-\mu)/a_b^2$ and $e_b=\sqrt{1+\lambda}-1$ to enforce the exact constraint. Let $\tau$ measure time since this new minimum. Direct integration of $\dot a^2=\lambda a^2-1+M_b/a^2$ yields

$$
 \boxed{\left(\frac{a(\tau)}{a_b}\right)^2
 =1+\frac{1-2\mu}{1-\mu}\sinh^2(\sqrt{\lambda}\,\tau).}
$$

Differentiation verifies the acceleration equation even at the minimum by continuity. This is an exact homogeneous solution of the modified effective system. By Section 2 it also gives the fastest growth to a given radius among expanding solutions with the same minimum data and the stated signs. Integrate $da/\dot a$ using the speed upper bound. A delay at zero velocity can only increase that time.

Now impose instantaneous conversion to radiation with $\rho_h=\sigma e_b$ and $g_\rho=g_{sh}=106.75$. Choose the duration using the target radius from entropy conservation. At $K=.01$ the [two illustrative length scales](plateau.csv) give

| $L$ | $T_h$ | Growth $N$ | Proper duration in model units |
|---|---:|---:|---:|
| 1 micrometer | 4.76 TeV | 36.095 | 232.36 |
| 1 nanometer | 150.63 TeV | 39.549 | 253.67 |

The exit time is chosen to meet the target. Neither the duration, the microphysical conversion nor the value of $L$ has been predicted. A rapid conversion with $e$ continuous keeps $H$ continuous. After the switch, radiation with $p=e/3$ and $P_r=0$ obeys $e\propto a^{-4}$ in a constant-degree interval. A full history would need changing thermal degrees, matter and dark energy, consistency with local gravity tests, a stable exit and a perturbation calculation. A background that momentarily reaches the desired density does not establish those properties.

## 5. Where a preserved mode would appear

Suppose the comoving spatial labels survive and gravity ultimately reduces to the free four-dimensional massless tensor equation on the same round sections. A transverse traceless harmonic has rough spatial eigenvalue $n^2-3$ on the unit sphere, and the tensor equation adds 2 to that gradient coefficient. See [Pitrou and Pereira](https://arxiv.org/abs/1909.13687), [D'Agostino and collaborators](https://arxiv.org/abs/2305.14238) and the [angular conventions](../HDBLAST_ANGULAR_RESOLUTION_20261214/angular.md). Hence

$$
 k_n=\frac{\sqrt{n^2-1}}{R_0},\qquad
 f_{\rm grad}(n)=\frac{c k_n}{2\pi}=
 \frac{H_0\sqrt K}{2\pi}\sqrt{n^2-1}.
$$

This is a spatial gradient scale expressed in cycles per second. It approximates a present oscillation frequency for a freely propagating, well subhorizon mode. Low degrees near or outside the Hubble scale have no such simple oscillatory interpretation. The integer $n$ is a spatial label on the three-sphere. A two-dimensional sky multipole would require a line-of-sight calculation.

For the chosen [finite band](modes.md) at $K=.01$, the two 99% degrees 1716 and 1227 correspond to $6.196\times10^{-17}$ and $4.430\times10^{-17}$ Hz respectively. These label the calculated shell spectrum. A subsequent transfer can change how the power is distributed. For a fixed label, varying the reheating temperature alone cannot change this frequency while keeping $K,H_0$ fixed. The smaller curvature cases push the same labels to lower frequencies. [Scale table](scales.csv) · [Interactive ruler](https://maldonado-research.github.io/HDblast/shell-spectrum/)

The first degree reaching $f$ is $\lceil\sqrt{1+(2\pi f/H_0)^2/K}\rceil$. At $K=.01$, 1 nHz requires $n\ge27{,}696{,}977{,}204$. A 3.74 nHz example requires $n\ge103{,}586{,}694{,}743$. A millihertz requires $n\ge27{,}696{,}977{,}203{,}885{,}715$. The [thresholds](thresholds.csv) use high precision to check adjacent integers for the nominal constants. Physical parameter uncertainties far exceed a single degree. The [NANOGrav background](https://arxiv.org/abs/2306.16213) supplies frequency context only.

## 6. A conditional bound on power today

Extrapolating the waveform near the peak would miss the compact source's high-degree tail. Instead [bound the displacement and velocity separately](tails.md) on the retarded five-dimensional segment. To test an optimistic continuation assume the following.

* At the last computed clock .096, keep each $H_n$ and its derivative in the dimensionless conformal time $\eta$, with the same metric convention.
* Thereafter use the free four-dimensional tensor equation, with no new excitation, mixing, bulk exchange, damping beyond cosmological expansion or modified dispersion. Write $\mathcal H=R'/R$.
* Bound the total contraction $C_-=\int\max(0,-\mathcal H)d\eta$ on the hypothetical path to today.

Then each mode obeys

$$
 H_n''+2\mathcal H H_n'+(n^2-1)H_n=0,\qquad
 E_n=|H_n'|^2+(n^2-1)|H_n|^2,\qquad
 E_n'=-4\mathcal H |H_n'|^2.
$$

Thus $E_{n,0}\le e^{4C_-}E_{n,\rm match}$ even through horizon exit and re-entry. Treating every mode as a high-frequency radiation component throughout this expansion would fail when $v$ exceeds $\sqrt{n^2-1}$. For any continuous evolution from $v=0$ to the 10 MeV target, the entire computed band must pass that scale.

For present well subhorizon modes, take the canonical quadratic energy proxy $\bar M_4^2\langle |h'|^2+h(-\widehat\nabla^2+2)h\rangle/(8R_0^2)$ with $h=2H$. Dividing by $3\bar M_4^2H_0^2$ gives the following upper bound on a sum over modes and degeneracies, with $V_3=2\pi^2$,

$$
 \Omega_{\rm proxy}(\ge f)\le
 \frac{K e^{4C_-}}{6V_3}\sum_{n\ge N} E_{n,\rm match},
 \qquad N\le n_{\min}(f).
$$

[transfer.csv](transfer.csv) uses $H_0=70$ km/s/Mpc, $K\le.01$ and conservatively starts the sums at $27\times10^9$ and $27\times10^{15}$. For a sharper pulse of unit integrated squared stress and $e^{-C_-}\ge.97$, the ceilings are $5.5457\times10^{-29}$ above 1 nHz and $5.5457\times10^{-53}$ above 1 mHz. These are cumulative bounds in the stated response normalization. The zero-contraction rows are formal limits. The simulated shell is still contracting at the last wave clock. The 3% allowance is a separate assumption about the hypothetical continuation.

For independent isotropic launches, sum the bounds with their squared-stress weights in expectation. The overall physical budget is unknown. No bound on a coherent population follows by summing individual powers without treating the cross terms. Bulk mode excitation can significantly change transfer, as in [braneworld tensor calculations](https://arxiv.org/abs/hep-th/0601105). A new thermal source could add a new component, as studied in a [2026 preprint on noninstantaneous thermalization](https://arxiv.org/abs/2609.01480). A realistic hot evolution also requires a [temperature-dependent equation of state](https://arxiv.org/abs/1803.01038). We have neither inferred a present spectrum from data nor excluded a different source or propagation model.
