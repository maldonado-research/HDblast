# How the decay products exchange energy

[Study guide](README.md) · [Solver](kinetics.cpp) · [Driver](transport.py) · [Independent checks](check.md) · [Numerical runs](runs.csv)

## 1. Two approximations with different uses

The mass scale follows the [prior field calibration](../HDBLAST_CROSSING_20261215/kinetic.md). Take the interaction $ih\Phi\bar\psi\gamma_5\psi$ and the [lepton and Higgs coupling](flavor.md). Use $N=160$ Dirac species, $N h^2/(8\pi)=g=5.1\times10^{-7}$, field mass $m$, common reference mass $M=\mu m$ with $\mu=0.01$, and $\Gamma_0=gm$. Use $\Gamma_\psi=\eta M$ for an isolated parent at rest. With one lepton doublet per parent this means $|Y_{\alpha j}|=\sqrt{16\pi\eta}$.

The simulations use independent populations with the same kinetic mass and width. These equations can describe a comparison with independently decaying particles or an approximation for a sufficiently resolved spectrum. They fail for the exactly degenerate three-channel model. The [matrix calculation](mixing.md) tests the late limit with split phases, without claiming its heating history is the one in the chart.

Start at $q=H/\Gamma_0=20$ with the [empty gas reference background](../HDBLAST_SEQUENCE_20261215/late.md), row 0-16384, stretch 1, prior drag 0.30, initial charge parameter 1/3, model sweep in [late.csv](../HDBLAST_SEQUENCE_20261215/late.csv). Keep only its hidden fraction and mass parameter. The visible bath also starts empty. This is a deliberately reset initial condition. An independent [matching bound](match.md) allows a gas already present and uses all 40 initial states.

Divide physical densities by $3M_{\rm Pl}^2\Gamma_0^2$ and use the comoving variables of [the energy estimate](theorem.md). Write $a=1$ initially, $n=\ln a$, $S,D,V,W$ for field, gas, visible and hidden energy densities multiplied by $a^4$, $Y=S+D+V$. Then

$$
 q=\frac{\sqrt{Y+W}}{a^2},\quad
 \beta=\frac{24\pi^2}{N}\left(\frac{gM_{\rm Pl}}m\right)^2,\qquad
 \frac{T}{m}=\left[\frac{90}{\pi^2 g_*}\frac{N\beta}{24\pi^2}\right]^{1/4}
 \frac{V^{1/4}}a.
$$

Use $g_*=106.75$, $W=q_i^2 d_i$ for hidden fraction $d_i$, and $S_i=q_i^2(1-d_i)$. Between transfers $S'=S$, while comoving visible and hidden energies stay constant. The gas momenta redshift, with their rest energy retained. In these variables $Y'=S+a^4(\rho_\psi-3p_\psi)\ge0$. All densities in this identity use the same normalization.

## 2. Production through a narrow resonance

Let $\kappa=\sqrt{1-4\mu^2}$. New modes pass through $p_*=\kappa m/2$ with energy $m/2$. For a pseudoscalar coupling the oscillatory Hamiltonian term anticommutes with both the momentum term and the Dirac mass. Thus its off-diagonal magnitude in the free energy basis remains $h\Phi_{\rm amp}$ before the rotating-wave factor of 1/2. The detuning slope at resonance is $H p_*^2/(m/2)=H\kappa^2m/2$. The [massless passage argument](../HDBLAST_SEQUENCE_20261215/late.md) then gives

$$
 \Omega=\frac S{Y+W},\qquad \tau=\frac{\beta q\Omega}{\kappa^2},\qquad
 s=1-e^{-\tau},\qquad f^+=f^-+(1-2f^-)s.
$$

This is a local coherent passage for a diagonal incoming state with equal particle and antiparticle occupations. It neglects scattering during formation. The energy per new shell per $dn$ is $a^4\kappa^3/\beta$ in comoving units from $4N p_*^3(m/2)/(2\pi^2)$. Debit $Q=a^4\kappa^3(1-2f^-)s/\beta$ from $S$ and credit it to $D$. In the dilute empty limit $Q/S\to\kappa/q$, consistent with a pseudoscalar vacuum width $\Gamma_0\kappa$. The pressureless field average, the single resonance and the change to a constant gas mass remain hypotheses. At the main start $h\Phi_{\rm amp}/m\simeq0.01385$. This is small relative to the emission energy, yet comparable to the bare mass. Soft modes and rapid changes of the envelope warrant a time-dependent calculation.

## 3. Transfer from each momentum mode

Along a comoving momentum, use the Boltzmann relaxation law

$$
 \frac{df}{dn}=\frac{\eta M^2}{HE}K(f_{\rm eq}-f),\qquad
 E=\sqrt{M^2+p^2},\qquad f_{\rm eq}=(e^{E/T}+1)^{-1}.
$$

For the vacuum control set $K=1$ and $f_{\rm eq}=0$. For the two reversible cases the decay term contains $f(1-f_F)(1+f_B)$, while the inverse term contains $(1-f)f_F f_B$. Their difference gives the displayed relaxation form since $E_L+E_H=E$ and chemical potentials vanish. This includes Pauli exclusion for the lepton and Bose enhancement for the scalar. We take isotropic decay in the parent rest frame and average spin, omitting helicity-dependent transport.

For the quantum case let the daughter masses vanish. For the thermal test use $m_L=.2T$, $m_H=.4T$ only in the kinematics. Define $r_i=m_i/M$,
$\lambda=[1-(r_L+r_H)^2][1-(r_L-r_H)^2]$. For $r_L+r_H<1$,

$$
 K=\sqrt{\lambda}(1+r_L^2-r_H^2)\langle 1-f_F(E_L)+f_B(E_H)\rangle ,
 \qquad E_{L,H}=\tfrac12[E(1\pm(r_L^2-r_H^2))\pm p\sqrt{\lambda}\cos\theta].
$$

Each energy is uniform over an interval of width $b=p\sqrt\lambda$. For lower limits $l_L,l_H$, the angular means of the two distributions are

$$
 \frac{T}{b}\ln\frac{1+e^{-l_L/T}}{1+e^{-(l_L+b)/T}},\qquad
 \frac{T}{b}\ln\frac{1-e^{-(l_H+b)/T}}{1-e^{-l_H/T}}.
$$

Take their continuous limits at zero width. At $T=0$ both occupation factors vanish. In the thermal case set $K=0$ when the channel is closed. **This makes $T/M=5/3$ a ceiling** for a bath starting cold, since expansion cools the bath and the collision source vanishes there. The ceiling is built into this test. A realistic hot plasma has additional channels. No thermal mass is included in the bulk stress or field potential. The bath is assumed to equilibrate instantly after each exchange. These are choices for sensitivity tests, without a microscopic calculation of the visible thermalization rate.

## 4. What the numerical method preserves

Each logarithmic cell is centered at $k=\ln(ap/p_*)=(j+1/2)h_n$, with step $h_n=1/J$. The comoving weight multiplying $f_j$ in $D$ is

$$
 w_j=2\frac{\kappa^3}{\beta} h_n\,e^{3k+n}\frac{E_j}{m}.
$$

At each step expand freely to the midpoint, apply half a collision interval, inject the crossing cell, apply the second half and expand to the endpoint. The particle energy at each free expansion follows from the redshifting momentum. This places creation at the midpoint of the interval. The earlier particles experience both halves. The incoming occupancy in these runs is below 1/2. Holding $q,a,f^-$ fixed across the injection, integrate the frozen scalar depletion exactly by updating

$$
 \tau_{\rm out}=\ln[1+(e^{\tau_{\rm in}}-1)e^{-h_n\kappa(1-2 f^-)/q}].
$$

The scalar loses $S(1-\tau_{\rm out}/\tau_{\rm in})$. The same energy divided by $w_j$ is added to that cell's occupation. The solver checks for overfilling and only clips roundoff. No second vacuum width acts on the field.

For a half collision, freeze $H$ and solve for a common **outgoing** visible energy $V'$ using

$$
 f'_j=f_j+(f_{{\rm eq},j}(V')-f_j)
 [1-e^{-h_n\eta M^2 K_j(V')/(2HE_j)}],\qquad
 V'=V-\sum_j w_j(f'_j-f_j).
$$

The primes in this step denote the outgoing values. The bracket $[0,V+D]$ follows from the direction of the transfer at a cold boundary and nonnegative outgoing occupation. In the thermal model one can also stop at the closing temperature if reached from below. Near that boundary the solver uses the square root of the gap as coordinate. The method conserves transferred energy by applying the same changes to the bath and gas and it bounds every occupation between zero and one. It uses a first-order implicit temperature approximation. A bracket gives existence for the frozen problem. The numerical runs test convergence without a uniqueness theorem for every possible thermal prescription.

Set the exponentially small target occupation to zero for $E/T\ge55$. This is a numerical truncation. The continuum [tail analysis](theorem.md) retains inverse reactions at all momenta. The routine advances to $n=14$ and checks that the relative remaining comoving growth bound evaluated on its cut state is below $10^{-10}$. This tail test does not bound the error in the computed state.

## 5. What the tables measure

* [history.csv](history.csv) samples 12 runs at $J=128$ every 1/8 e-fold through $n=12$. The fractions sum to one, **temp** is $T/M$ and **excess** is $B_\nu W/Y$, a full-conversion diagnostic at that time.
* [runs.csv](runs.csv) contains 96 runs including step refinements, momentum limits, starts at $H/\Gamma_0=50,100$, and common masses shifted by ±0.5%. These last two masses test individual endpoints of a 1% spread. They do not model a coherent multiplet. **n50** and **n99** interpolate the last upward crossings in the coarse samples. Use [clock.csv](clock.csv) for finer times. **peak** is the largest $T/M$ immediately after the second collision half-step, **visible4**, **visible8**, **visible12** are fractions, and **comoving** is $Y$ at 14. **net_refill** sums only positive net changes of gas energy per cell during collision steps, divided by final $Y$. **incoming** is the maximum tracked incoming occupation while the field is active. **q_end** and **temp_end** refer to the last step.
* [grids.csv](grids.csv) compares the chart samples. Doubling $J$ from 64 to 128 changed the visible share by at most 0.00331 in absolute units and the final excess by less than 0.34% relative. Widening $k$ from $[-7,16]$ to $[-10,19]$ at 64 steps per e-fold changed the sampled shares by less than $10^{-11}$. These differences describe the tests performed. They give no guarantee of continuum accuracy.
* [check.md](check.md) compares a second solver for the entire one-way problem and independent angular integrals of the reversible rates. A complete independent solution of the coupled reversible problem remains outstanding.
