# Connecting the early bound to the final radiation

[Study guide](README.md) · [Matching table](match.csv) · [Heating times](clock.csv) · [Calculation](equilibrium.py)

## 1. Conditional result for inherited particles

Start from the 40 strong-drag histories with the [early assumptions](trace.md) through zero 65, including the specified gapped production envelope. Assume the kinetic stress law of that note continues to hold until the switch, without requiring the Gaussian bound beyond crossing 64. Let the solution expand regularly without an additional source. In its notation $y=H/m$, with $m$ the oscillating field mass. Write $\Delta_i=B_\nu w/(a_i^4 r_i)$ at a field zero. In these 40 cases the early calculation gives

$$
 \Delta_{65}\le d_+<0.067450,\qquad
 y_{65}\ge \sqrt{w(1+B_\nu/d_+)}/a_+^2>0.00199.
$$

This exceeds $100g$ with $g=5.1\times10^{-7}$. The upper virial bound from zero 65 needs only nonnegative pressure and restoring stress for the gas and yields $r\le r_{65}(a_{65}/a)^3/(1-3y_{65}/2)$. The isolated positive radiation forces continued expansion to unbounded $a$ for a global solution. Thus $y\to0$ and the solution reaches any of the proposed switches $y_i=g q_i$ with $q_i=20,50,100$. At the switch the monotonicity proof uses the **current** value of $y$ in its upper estimate of the corrected energy. In particular,

$$
 \Delta_i\le(1+y_i+y_i^2)d_+<0.067454.
$$

We now impose a change to the [late equations](theorem.md). Keep the total energy, the physical momentum occupations and the two radiation densities. For example, assign each parent its energy $\sqrt{p^2+M_\psi^2}$ and put any excess from the field-dependent mass into the pressureless scalar. Both resulting densities are nonnegative. This is a choice of averaging rule. It need not preserve continuous pressure or give the right quantum state. No first-principles derivation of this transition is assumed.

For regular solutions of the independent unstable species equations, $Y=a^4(\rho_\phi+\rho_\psi+\rho_v)$ cannot decrease. The [late energy proof](theorem.md) gives $V_\infty=Y_\infty$, where $V=a^4\rho_v$. Therefore

$$
 \boxed{\Delta_{\rm final}=B_\nu W/Y_\infty\le B_\nu W/Y_i<0.067454.}
$$

This conclusion replaces an assumed final visible percentage by explicit decay hypotheses. It works for the [matrix extension](mixing.md) **if** the state at the switch satisfies the same budget, the spectrum splits in the specified way and the matrix evolution applies. The early calculation assumes independent kinetics. It does not derive that state for a coherent multiplet. Exact degeneracy in the three-channel model can invalidate depletion. The [120 rows](match.csv) use three switch choices for each of the same 40 histories. The ceiling is a conservative limit under the stipulated equations and ideal entropy convention, without a measured likelihood.

## 2. Why the faster decay examples give similar heating times

In a separate set of [empty initial gas simulations](transport.md), let $v=V/Y$. The [timing table](clock.csv) uses linear interpolation across the last rise past $v=0.5$ and $v=0.99$ on every integration step. The chart shows a coarser sample. In the thermal test the fine integration gives

| $\eta=\Gamma_\psi/M$ | $n_{50}$ | $n_{99}$ | $T_{50}/M$ | $T_{99}/M$ |
|---:|---:|---:|---:|---:|
| $10^{-10}$ | 9.704 | 10.669 | 0.0484 | 0.0230 |
| $10^{-8}$ | 7.753 | 8.788 | 0.2031 | 0.0888 |
| $10^{-6}$ | 7.619 | 8.678 | 0.2117 | 0.0901 |
| $10^{-4}$ | 7.614 | 8.673 | 0.2117 | 0.0901 |

Here $M=0.01m$ and $n=\ln(a/a_i)$ measures expansion since production was switched on. A useful reference follows independently of the rates. Suppose the field is depleted and the visible fluid and all 640 particle states are in equilibrium at common temperature $T$ and zero chemical potential. Set $z=M/T$, $x=p/T$, $e=\sqrt{x^2+z^2}$ and $b=\pi^2g_*/30$. Then

$$
 R(z)=\frac{640}{2\pi^2}\int_0^\infty\frac{x^2 e}{e^{e}+1}dx,\quad
 P(z)=\frac{640}{6\pi^2}\int_0^\infty\frac{x^4}{e(e^{e}+1)}dx,\quad
 v=\frac b{b+R(z)} .
$$

$R$ and $P$ here are gas energy density and pressure in units of $T^4$. For a hot relativistic mixture the visible fraction tends to $106.75/(106.75+560)=0.1601$. In complete equilibrium, lowering the temperature relative to the parent mass removes the heavy states. The roots for 50% and 99% give $T/M=0.212705$ and $0.090508$. The entropy density in units of $M^3$ is $\sigma(z)=[4b/3+R(z)+P(z)]/z^3$. Conservation of total nonhidden comoving entropy in this reversible limit gives

$$
 n_{99}-n_{50}=\frac13\ln\frac{\sigma(z_{50})}{\sigma(z_{99})}=1.05951 .
$$

The two faster widths give intervals between 1.0592 and 1.0593 e-folds with either reversible kernel. The weakest coupling gives roughly 0.965 e-folds with much colder transition temperatures. The result at fast rates is consistent with equilibration. It does not show that visible particles could first build such a bath.

There is also an entropy sign check for the assumed collision law. For one phase-space element let $s(f)=-f\ln f-(1-f)\ln(1-f)$. At fixed energy and volume, add the compensating bath entropy $-E\,df/T$ to $ds$. For $\lambda\ge0$ in the relaxation equation the net rate is

$$
 \lambda(f_{\rm eq}-f)\left[\ln\frac{1-f}{f}-
 \ln\frac{1-f_{\rm eq}}{f_{\rm eq}}\right]\ge0 .
$$

This tests the reversible collision term alone. It excludes the imposed averaging step and quantum production. For the 12 cases, the change from 64 to 128 steps per e-fold moves either threshold time by less than 0.0054 e-folds and the duration by less than 0.00062. The small difference between the faster durations and the equilibrium reference should not be interpreted as a resolved physical deviation.

## 3. How this changes a frequency mapped from the initial pulse

Let a signal have a fixed physical frequency at the first zero and propagate freely thereafter. Compare two histories with that same first-zero state, the same visible degrees of freedom at conversion, the same later visible entropy history and the same present visible temperature. The reference converts all nonhidden energy at the first zero. Take $a_1=1$ and call the first-zero nonhidden density $r_1$. The late history produces final comoving visible energy $Y_\infty$ in these same units. Since $aT\propto Y_\infty^{1/4}$ at conversion, the extra logarithmic expansion to today and the frequency ratio are

$$
 \delta N=\tfrac14\ln(Y_\infty/r_1)
          =\tfrac14\ln(\Delta_1/\Delta_{\rm final}),\qquad
 \frac{f_{\rm today}}{f_{\rm prompt}}=e^{-\delta N}.
$$

This identity assumes fixed hidden comoving energy and complete final transfer. In the 12 reference calculations $\delta N=2.23$–$3.02$ and the frequency ratio is about **0.049–0.107**. The script also computes the ratio using the scale factor at the start of production, avoiding the hidden-energy quotient. This correction is relative to an immediate conversion at the first zero. It should not be multiplied into an earlier forecast that already includes its own expansion history.

The mass choice $m\simeq1.2431\times10^{12}$ GeV is inherited from the earlier length calibration. With it, the faster reversible cases reach 50% visible share near $2.63\times10^9$ GeV and 99% near $1.12\times10^9$ GeV. These temperatures are far above a TeV-scale transition. A proposal that identifies a TeV bulk transition with the same heating epoch would need different scales or additional evolution. No observed gravitational-wave feature is identified here. A consistent prediction must also redo the reference wavelength crossing, the perturbation calculation and the original scale calibration.
