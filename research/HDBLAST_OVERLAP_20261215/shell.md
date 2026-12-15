# Does resolving daughter energies change the surviving population?

[Study guide](README.md) · [Matrix evolution](shell.py) · [90 comparisons](shell.csv) · [Time dilation](../HDBLAST_MIXING_BOUND_20261215/rotation.md)

**For one initially full momentum shell, the largest changes arise when the chosen averaging time exceeds a collective decay time.** Limiting the averaging time to one tenth of a collective lifetime keeps the example below close to the fully coherent result. A trace-norm estimate controls that comparison throughout expansion, independently of the time discretization.

The following numbers are fractions of 160 available states at scale factor 100, starting at 1 with full fractional mass spread $\Delta=10^{-3}$ and isolated width parameter $\eta=10^{-4}$. The vacuum column gives survival with no return flux. The warm calculation adds a prescribed, changing radiation bath. Its occupation is the sum of the response to filling the initial shell and the occupation built from an empty shell by inverse reactions.

| Overlap prescription | Vacuum survival | Warm response | Warm inverse | Warm occupation | Peak warm $\Gamma_b\tau_c$ |
|---|---:|---:|---:|---:|---:|
| Fully coherent | 0.56784 | 0.70373 | 0.04246 | 0.74620 | 0 |
| Capped | 0.56778 | 0.70369 | 0.04247 | 0.74616 | 0.1 |
| $H\tau_c=0.01$ | 0.08478 | 0.11558 | 0.11872 | 0.23430 | 61.70–61.78 |
| $H\tau_c=0.1$ | 0.00419 | 0.00578 | 0.11742 | 0.12320 | 617.0–617.8 |
| Independent widths | $<10^{-15}$ | $<10^{-15}$ | 0.09794 | 0.09794 | — |

The peak is over both block sizes and the whole preceding history. $\Gamma_b$ sums all the instantaneous widths in a block. When $\Gamma_b\tau_c>1$, substantial collective damping can occur during the putative averaging interval. The fixed-window rows then test the assumed local equation outside a small-damping regime. Their strong loss cannot establish that a physical bath achieves such resolution. Conversely, at $\Delta=10^{-2}$ the same warm coherent evolution ends with an initial response below $10^{-6}$ and total occupation about 0.100. Mass splitting alone can make the response small. The remaining occupation illustrates why counting survivors without accounting for inverse reactions can be misleading.

## 1. The shell and its prescribed environment

Use $n=\ln a$, $H/m=\mathcal H=20g\,a^{-3/2}$ with $g=5.1\times10^{-7}$, $\mu=0.01$ and $p=P_0/a$ in units of the field mass $m$, $P_0=\sqrt{1/4-\mu^2}$. Start after production with $F=I$ in each block of size $b=54,53,53$. There is no later injection at this momentum. Put

$$
 x_j=\frac{j}{b-1}-\frac12,\qquad r_j=1+\Delta x_j,\qquad
 h_j=\sqrt{p^2+\mu^2 r_j^2},\qquad E=\sqrt{p^2+\mu^2}.
$$

The warm bath has comoving temperature $\Theta=aT/m=(1-a^{-2})/2$. Its physical temperature first rises and then falls. With $\mathcal E=aE$, the [massless daughter angular averages](../HDBLAST_PORTAL_20261215/transport.md) at the common kinetic mass give

$$
 f=\frac1{1+\exp(\mathcal E/\Theta)},\qquad
 K=1+\frac{\Theta}{P_0}\ln
 \frac{1-\exp[-(\mathcal E+P_0)/\Theta]}
      {1-\exp[-(\mathcal E-P_0)/\Theta]}.
$$

Use $K=1,f=0$ at zero temperature, including the vacuum control. The rate factor follows by combining the angular averages of the Bose gain and Fermi suppression. Both $K$ and $f$ are common across the block. Use the split masses for phases and time dilation. This deliberately omits species-dependent thermal shifts and threshold corrections.

Define the dimensionless phase and relaxation rates per unit $n$,

$$
 D_{jj}=\frac{h_j-E}{\mathcal H},\qquad
 \gamma_j=\frac{K\eta\mu^2 r_j^2}{\mathcal H h_j},\qquad
 G_b=\sum_j\gamma_j=\frac{\Gamma_b}{H}.
$$

Let $\chi=H\tau_c$. Adopt a rectangular average of **frozen** relative phases centered on zero with full physical duration $\tau_c$. With $\operatorname{sinc}(z)=\sin(z)/z$ and value 1 at zero,

$$
 L_{ij}=\sqrt{\gamma_i\gamma_j}\operatorname{sinc}
 \left[\frac{\chi}{2}(D_{ii}-D_{jj})\right],\qquad
 F'=-i[D,F]-\tfrac12\{L,F\}+fL.
$$

The coherent case sets $\chi=0$. The cap sets $\chi=\min(0.01,0.1/G_b)$ separately in each block. The independent control sets $L=\operatorname{diag}(\gamma_j)$ directly. No dynamical bath calculation selects these overlaps. Expansion and temperature stay the same when comparing prescriptions. There is no evolution of the stress, field depletion, other momenta or radiation feedback. None of these fractions is a visible energy fraction.

## 2. A uniform bound for any capped history

Suppose $\chi G_b\le\varepsilon$ at all times and compare with the coherent solution on the same background. Write $L_0$ for the coherent matrix and $Z=L-L_0$. The sinc average is a Gram matrix of phased coupling vectors, so $L$ is positive semidefinite. Subtracting a rank-one matrix leaves at most one negative eigenvalue. Since $\operatorname{tr}Z=0$, the trace norm satisfies $\|Z\|_1\le2\|Z\|_{\rm F}$, where the right norm is Frobenius.

Put $r_\pm=1\pm\Delta/2$ and assume $0\le\Delta<2$. The derivative of $h$ with respect to $r$ is $\mu^2 r/h$, increasing with $r$. Bound the derivative at $r_+$ and use $G_b\ge K\eta\mu^2 b r_-^2/(\mathcal H h_+)$. Thus

$$
 \chi |D_{ii}-D_{jj}|\le
 \frac{\varepsilon\Delta r_+}{K\eta b r_-^2}|x_i-x_j|,\qquad
 \frac{\gamma_j}{G_b}\le\frac{(r_+/r_-)^2}{b}.
$$

The second inequality uses monotonicity of $r^2/h$. The bound $0\le1-\operatorname{sinc}(z/2)\le z^2/24$ follows by averaging $1-\cos$. Apply it entrywise and sum squares using

$$
 m_{4,b}=\frac1{b^2}\sum_{ij}(x_i-x_j)^4
 =\frac{(b+1)(2b^2-3)}{30(b-1)^3}.
$$

This gives

$$
 \|Z\|_1\le\frac{\varepsilon^2}{12}\frac{G_b}{K^2} C_b,\qquad
 C_b=\left(\frac{\Delta r_+}{\eta b r_-^2}\right)^2
      \left(\frac{r_+}{r_-}\right)^2\sqrt{m_{4,b}}.
$$

To compare actual states, the equation for $F-F_0$ uses the partially coherent propagator with source $-\{Z,F_0-fI\}/2$. Its trace norm is at most $\|Z\|_1$ because $0\preceq F_0\preceq I$ and $0\le f\le1$. The homogeneous amplitude propagator is contractive by positivity of $L$. Variation of constants therefore bounds the state difference by the integrated trace norm of $Z$. The argument applies also to the empty-shell solution and to the initial response, taking $f=0$ in the latter equation while retaining $K$.

Since $K\ge1$, $h_j\ge\mu r_j$ and $\sum r_j=b$, we have $G_b/K^2\le\eta\mu b/\mathcal H$. Integrating gives, for each of the three reported fractions $X$,

$$
 \boxed{
 |X(a)-X_0(a)|\le
 \frac{\varepsilon^2}{12}
 \frac{54C_{54}+106C_{53}}{160}
 \frac{\eta\mu}{30g}(a^{3/2}-1).
 }
$$

At $\varepsilon=0.1$ and $\eta=10^{-4}$, this limits departures through $a=100$ to **0.000516** for $\Delta=10^{-3}$ and **0.00000514** for $\Delta=10^{-4}$. The estimate is independent of the selected temperature curve, provided both evolutions use the same coefficients with the stated inequalities. It need not remain small at late times. It gives no control over trajectories whose backgrounds respond differently to the changed occupation.

## 3. Positivity and numerical checks

The equation for $I-F$ has $1-f$ as its scalar source factor. Variation of constants for both matrices preserves $0\preceq F\preceq I$. At a frozen midpoint over a step $\ell$, put $U=\exp[(-iD-L/2)\ell]$. The exact update

$$
 F_{\rm next}=UFU^\dagger+f(I-UU^\dagger)
$$

preserves the same inequalities. Evolve the homogeneous part from $I$ and the inhomogeneous part from zero separately. Their sum gives the occupation. In a bath the homogeneous part measures sensitivity to the initial condition. It is not a tagged-particle probability, since filling the shell also changes the available phase space for inverse reactions.

Run in this directory with NumPy 2.3.5 and SciPy 1.17.0.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B shell.py
~~~

Append `--write` to rebuild the CSV. The rows compare two widths, three spreads and a vacuum control at $a=10,30,100$. Each interval in $n$ uses 128 midpoint steps with nodes spaced by $\sin^2(\pi j/256)$ as fractions of the interval. Halving the number of steps changed the three fractions by less than $8.3\times10^{-5}$ in absolute terms. Each paired capped-minus-coherent change varied by less than $2\times10^{-6}$. Tiny entries should be read as negligible on this scale. These convergence tests do not certify roundoff or discretization error.

The code checks occupation eigenvalues at every step without clipping. It tests the determinant lower bound on the homogeneous trace, the analytic zero-spread vacuum response, direct angular averages, independent diagonal ODEs and a four-species ODE using direct quadrature over the phase interval. The last comparison changed the occupation fraction by less than $10^{-5}$.

The peak columns bracket the maximum of $\chi G_b$ through each listed scale using 512 logarithmic cells per interval. Right endpoints give a lower estimate. For an upper estimate use the right endpoint for the increasing vacuum width per e-fold and $\Theta$, and the left endpoint for $\mathcal E$ inside $K$. Indeed $K-1$ averages $2/[\exp((\mathcal E+P_0 z)/\Theta)-1]$ over uniform $-1\le z\le1$. The capped product is monotone in $G_b$. These brackets use ordinary floating-point arithmetic. Blank cells mark inapplicable bounds or windows.
