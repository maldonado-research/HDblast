# Can inverse decays keep a massive gas alive?

**For the kinetic equations here, every unstable species eventually gives up its share of the comoving energy, even if the bath can recreate it.** Highly relativistic particles need special care because time dilation can delay their decay. We allow an unbounded initial momentum distribution, provided that its energy is finite. We also allow the field to recover energy from occupied states during its remaining oscillations.

This is an asymptotic result for a prescribed model. A stable combination of species, a conserved asymmetry requiring massive relics, or a different late equation of state can change the answer. The bound below also estimates how much the final radiation can differ from a calculation stopped at a finite time.

## 1. Hypotheses and energy accounting

Take a global regular expanding solution of the spatially flat Friedmann equations. Use physical densities in natural units. Reset the scale factor to $a=1$ at a chosen time called the cut. Denote cut values by a subscript $c$, use $n=\ln a$ and let primes denote $d/dn$. The components obey the assumptions below.

* A pressureless averaged scalar of mass $m$ has nominal width $\Gamma_0=g m$ with $g=5.1\times10^{-7}$ in the examples.
* An isotropic gas has $d_\psi=4N$ states for $N$ Dirac species, each of fixed mass $M=\mu m>0$ and rest width $\Gamma_\psi=\eta M>0$. Use the same occupation $0\le f\le1$ for particles and antiparticles, with the spin average described below.
* Visible radiation is an equilibrium bath at zero chemical potentials with $\rho_v=(\pi^2/30)g_* T^4$, $p_v=\rho_v/3$ and constant $g_*>0$. The inert hidden component has $a^4\rho_h=W$ constant. Thermal daughter masses below affect the rates only. We assume an ideal radiation equation of state for the bath throughout.

Take nonnegative densities with finite positive initial nonhidden energy. Define

$$
 S=a^4\rho_\phi,\qquad D=a^4\rho_\psi,\qquad V=a^4\rho_v,
 \qquad Y=S+D+V,\qquad A=a^4(\rho_\psi-3p_\psi).
$$

Use $S$ for the scalar energy here. With comoving momentum $k=ap$, $E=\sqrt{p^2+M^2}$, $\epsilon=aE$ and $d\nu=d_\psi\,k^2dk/(2\pi^2)$,

$$
 D=\int \epsilon f\,d\nu,\qquad A=\int \epsilon (M/E)^2 f\,d\nu.
$$

Between production events the only change to $f$ along fixed $k$ is the decay and inverse decay collision

$$
 f'=\lambda(f_{\rm eq}-f),\qquad
 \lambda=\frac{\Gamma_\psi}{H}\frac{M}{E}K,\qquad
 f_{\rm eq}=\frac1{e^{E/T}+1}.
$$

At zero temperature take $f_{\rm eq}=0$. The rate multiplier $K$ is nonnegative. Let $Q$ be the signed comoving energy per unit $n$ from the field to the gas, and set

$$
 L=\int \epsilon\lambda f\,d\nu,\qquad G=\int \epsilon\lambda f_{\rm eq}\,d\nu .
$$

Here $G$ counts inverse production for an empty gas at the current bath temperature. The correction for occupied parent states is included in $L$. Energy conservation and $\epsilon'=\epsilon(M/E)^2$ give

$$
 S'=S-Q,\qquad D'=A+Q-L+G,\qquad V'=L-G,\qquad Y'=S+A.
$$

The total pressure is between zero and a third of total density, so $H_c a^{-2}\le H\le H_c a^{-3/2}$. Also $0\le Y'\le Y$. Consequently

$$
 T\le T_* a^{-3/4},\qquad T_*=\left(\frac{30Y_c}{\pi^2 g_*}\right)^{1/4}.
$$

Using $Y_c+W$ in place of $Y_c$ in $T_*$ is conservative. The Hubble rate tends to zero and the same is true of this upper temperature evaluated at successive cuts. We can therefore pick a sufficiently late cut for all the conditions below. No assumption that $T$ decreases instant by instant is necessary.

## 2. How much energy can return through inverse reactions?

Set $z=T_*/M$. We need a lower rate bound $K\ge K_{\min}>0$ and an integrated gain bound $\int_0^\infty G\,dn\le G_*$. In the mass prescriptions below write $f_F(x)=1/(e^{x/T}+1)$ and $f_B(x)=1/(e^{x/T}-1)$. The statistical factor is the angular average of $1-f_F(E_L)+f_B(E_H)$ with daughter energies in the bath frame. The ratio of the inverse term $f_F(E_L) f_B(E_H)$ to that factor before angular averaging is $f_{\rm eq}$ because $E_L+E_H=E$.

**Thermal masses.** For $m_H=0.4T$, $m_L=0.2T$, the adopted spin-averaged rate multiplies the statistical factor by

$$
 F(t)=\sqrt{(1-0.36t^2)(1-0.04t^2)}\,(1-0.12t^2),
 \qquad t=T/M,
$$

when $t<5/3$, and is zero above threshold. For $z<5/3$, $F$ is decreasing on the sampled interval. Since $f_F\le1/2$ and $E_H\ge0.4T$, we may take

$$
 K_{\min}=F(z)/2,\qquad K\le C=1/(1-e^{-0.4}).
$$

**Massless daughters.** Here $K_{\min}=1/2$. The lowest boson energy is $(E-p)/2=M^2/[2(E+p)]$. Using $f_B(x)\le T/x$ gives $K\le1+4T(M+p)/M^2$.

**Common gain estimate.** Choose any $0<s<1$, $\xi=\sqrt{1-s^2}$ and $u=s/z$. Since $E\ge sM+\xi p$,

$$
 G=\frac{d_\psi\,\Gamma_\psi M a^4}{2\pi^2 H}\int_0^\infty p^2 K f_{\rm eq}\,dp
 \le \frac{d_\psi\,\Gamma_\psi M}{2\pi^2 H_c}\,2(T_*/\xi)^3 C\,
 a^{15/4} e^{-u a^{3/4}}.
$$

For the massless case use $C=1+4z+12 z^2/\xi$ after integration. This follows from the ratio of the third to second momentum moments of $e^{-\xi p/T}$, which is $3T/\xi$. Substituting $v=a^{3/4}$ gives the finite bound

$$
 \boxed{G_*=\frac{d_\psi\,\Gamma_\psi M}{2\pi^2 H_c}\,2(T_*/\xi)^3 C\,
 \frac43 e^{-u}\left(\frac1u+\frac4{u^2}+\frac{12}{u^3}
              +\frac{24}{u^4}+\frac{24}{u^5}\right).}
$$

In densities normalized by $3M_{\rm Pl}^2m^2$ with reduced Planck mass $M_{\rm Pl}$, divide this physical $G_*$ by the same normalization. One may choose $s=1/\sqrt2$, or $s=1-3z/2$ for small $z$. The latter keeps most of the exponential suppression at very low temperatures.

## 3. Residual field production

Let $J_S$ be any upper bound on $\int_0^\infty S\,dn$. Here are three choices for separate physical assumptions.

1. **Production finished.** For $S=Q=0$ take $J_S=0$.
2. **Positive effective rate.** If $Q\ge(\Gamma_0/2H)S$, take $c_s=\Gamma_0/(2H_c)>1$. Then $S'\le-(c_s-1)S$ gives $J_S=S_c/(c_s-1)$.
3. **Signed sweep.** Suppose $0<\mu<1/2$. In the [single passage framework](../HDBLAST_SEQUENCE_20261215/late.md), use $\kappa=\sqrt{1-4\mu^2}$, $p_*=\kappa m/2$ and physical shell energy density per unit $n$ equal to $b_*=d_\psi\,p_*^3(m/2)/(2\pi^2)$. For the diagonal incoming state take

$$
 Q=a^4 b_* (1-2f_{\rm in})(1-e^{-\tau}),\qquad
 \tau=\frac{\kappa\Gamma_0\rho_\phi}{H b_*}.
$$

Here $f_{\rm in}$ is the occupation immediately before crossing at $k=ap_*$. This optical depth is $\beta q\Omega/\kappa^2$ in the sweep notation, with $q=H/\Gamma_0$, $\Omega=\rho_\phi/\rho_{\rm tot}$ and $\beta=3 M_{\rm Pl}^2\Gamma_0^2\kappa^3/b_*$. Take the cut late enough for $\beta q_c/\kappa^2\le1$. Then $1-e^{-\tau}\ge\tau/2$, so

$$
 Q\ge c_s S-2a^4 b_* f_{\rm in},\qquad c_s=\frac{\kappa\Gamma_0}{2H_c}>1.
$$

Every incoming comoving momentum crosses once. Before its crossing, $f$ is bounded by its cut value plus its integrated nonnegative gain $\lambda f_{\rm eq}$. The change of variables $k=ap_*$ yields

$$
 \int_0^\infty a^4 b_* f_{\rm in}\,dn
 =\frac{1}{\kappa}\int_{p_*}^\infty k f_{\rm in}(k)\,d\nu
 \le\frac{D_c+G_*}{\kappa},
$$

since $k\le \epsilon$ and the gain prior to passage is at most the total gain. Thus inverse reactions may refill a shell, but the full incoming energy is bounded. Integrating the scalar inequality gives

$$
 \boxed{J_S=\frac{S_c+2(D_c+G_*)/\kappa}{c_s-1}.}
$$

For this signed law the negative part $Q_-$ has finite integral by the same incoming bound. In all cases the positive part satisfies $\int_0^n Q_+\,dn\le S_c+J_S+\int_0^n Q_-\,dn$. Thus $\int |S'|\,dn<\infty$ and $\int S\,dn<\infty$, so $S\to0$. In the positive-rate case we require injection into gas modes by a nonnegative source with this same energy budget.

## 4. Why time dilation cannot preserve the gas

Set $c_\psi=\Gamma_\psi K_{\min}/H_c>1$. The factor $M/E$ in the loss rate is at least $(M/E)^2$ in the trace, so $L\ge c_\psi A$. Adding the field and gas equations, then integrating and using nonnegativity, gives

$$
 (S+D)'\le S-(c_\psi-1) A+G,\qquad
 \int_0^\infty A\,dn\le\frac{S_c+D_c+J_S+G_*}{c_\psi-1}.
$$

The field and gas energies therefore have a joint limit, since the positive part of their summed derivative has finite integral and the sum is nonnegative. As $S\to0$, $D$ has a limit too. Integrability of $A$ by itself would not settle the fate of particles with $p\gg M$.

For a fixed comoving cutoff $K_0$ let $C_{>}(n)=\int_{k>K_0} k f\,d\nu$. Its supremum is bounded by the initial tail plus all positive inputs on this same set, weighted by $\epsilon\ge k$. The bound tends to zero as $K_0\to\infty$. Indeed the initial energy is finite, all inverse gains integrate to at most $G_*$ and all positive field inputs have finite total energy by section 3. There is no momentum redistribution between modes apart from the specified sources. Meanwhile $\epsilon-k\le\epsilon(M/E)^2$, and on the finite interval $k\le K_0$ one has $\epsilon\le[1+K_0^2/(a^2M^2)]\epsilon(M/E)^2$. Thus

$$
 0\le D(n)\le C_{>}(n)+\left(1+\frac{K_0^2}{a^2M^2}\right) A(n).
$$

Take a sequence $n\to\infty$ with $A(n)\to0$, which exists by integrability, then take $K_0\to\infty$. The already existing limit of $D$ must vanish. This proof requires no common upper limit on the initial particle momenta and no assumption of a minimum lab-frame decay rate.

## 5. What can be reported at a finite cut?

Since $Y'=S+A$, all the preceding estimates combine to give

$$
 \boxed{0\le Y_\infty-Y_c\le J_Y
 =J_S+\frac{S_c+D_c+J_S+G_*}{c_\psi-1},
 \qquad \lim_{n\to\infty}a^4\rho_v=Y_\infty .}
$$

The gas can add to the final comoving radiation because its rest energy redshifts more slowly than light. For a formal extrapolation using 106.75 visible degrees of freedom at thermalization, the ideal entropy convention $B_\nu=(4/7)(10.75)(10.75/106.75)^{1/3}$ gives

$$
 \frac{B_\nu W}{Y_c+J_Y}\le\Delta_{\rm final}\le\frac{B_\nu W}{Y_c}.
$$

The change in **visible** comoving energy obeys the identity $V_\infty-V_c=S_c+D_c+(Y_\infty-Y_c)$. At the cut itself, the visible fraction is $1-(S_c+D_c)/Y_c$. These formulas distinguish future conversion from the amount already present. The interval accounts for the continuation of the adopted equations. Application to an actual cosmological epoch requires checking the bath content and entropy history then. It does not include discretization error or errors in the physical model.

The asymptotic conclusion also applies to a finite set of distinct unstable masses if the loss bound holds with the smallest $\Gamma_i K_{\min,i}/H_c$, the inverse gains are summed and the source hypotheses are checked again. Thermal masses with other temperature laws need a positive lower rate at low temperature and an integrable gain. Long-lived dark combinations, interactions mixing momenta, a changing count of bath degrees of freedom and a bath far from equilibrium require separate checks. In particular, assuming an equilibrium reservoir leaves its actual thermalization time unresolved.
